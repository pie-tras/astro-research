"""Bounded offline Gaia DR4 fixed-VIM calibration. Not a discovery detector."""
import argparse
import json
import time
from pathlib import Path

import numpy as np

NS_YEAR = 365.25 * 86400e9
TREF = 7.5 * NS_YEAR
MAX_BYTES = 1_000_000_000
MAX_SOURCES = 40


def scalar(row, name):
    v = row[name]
    if v is None or np.ma.is_masked(v):
        raise ValueError(f'masked {name}')
    return v


def array(row, name):
    a = np.ma.asarray(row[name], dtype=float).filled(np.nan)
    if a.shape != (10,):
        raise ValueError(f'{name}: expected ten CCDs, got {a.shape}')
    return a


def by_transit(rows, source):
    out = {}
    for r in rows:
        if int(scalar(r, 'source_id')) != source:
            raise ValueError('wrong source_id in input')
        key = int(scalar(r, 'transit_id'))
        if key in out:
            raise ValueError(f'duplicate transit {key}')
        out[key] = r
    return out


def prepare(ast, phot, source, ref_flux, flags=None, event_ids=()):
    """One weighted row per transit; do not count CCDs as independent.

    AL design order: east, north, parallax, east/north PM, constant colour,
    third scan harmonic, event colour proxy, east/north fixed VIM. Raw CCD
    weights use published centroid errors (not single-star excess noise);
    conservative visit sigma does not
    improve as sqrt(N_CCD). This is not the NSS internal weighting recipe.

    ref_flux None uses the mean G flux of the visits kept. That is what the
    published solutions use; their ref_flux_g column is the median flux.
    """
    if ref_flux is not None and (not np.isfinite(ref_flux) or ref_flux <= 0):
        raise ValueError('positive reference G flux required')
    a, p = by_transit(ast, source), by_transit(phot, source)
    f = by_transit([r for r in flags if 'solution_type' not in r or r['solution_type'] in ('VIMF', b'VIMF')], source) if flags is not None else None
    events = set(map(int, event_ids))
    rows, ys, errors, ids, fluxes, flux_errors = [], [], [], [], [], []
    skipped = {'no_photometry': 0, 'nss_not_used': 0, 'bad_photometry': 0,
               'no_position': 0, 'no_good_ccd': 0}
    tangent = None
    for tid, r in a.items():
        if tid not in p:
            skipped['no_photometry'] += 1
            continue
        # g_used is false in every VIMF row seen so far, so it cannot select visits.
        if f is not None and (tid not in f or not bool(scalar(f[tid], 'al_used'))):
            skipped['nss_not_used'] += 1
            continue
        ph = p[tid]
        try:
            flux, fe = float(scalar(ph, 'g_flux')), float(scalar(ph, 'g_flux_error'))
        except ValueError:
            skipped['bad_photometry'] += 1
            continue
        if (not np.isfinite([flux, fe]).all() or min(flux, fe) <= 0
                or int(scalar(ph, 'g_n_obs')) <= 0):
            skipped['bad_photometry'] += 1
            continue
        if 'rejected_by_photometry' in ph.keys() and bool(scalar(ph, 'rejected_by_photometry')):
            skipped['bad_photometry'] += 1
            continue
        # Visits without any position have an empty barycentric correction.
        corr = np.ma.asarray(r['obs_time_bary_corr'], dtype=float).filled(np.nan)
        if not np.isfinite(corr):
            skipped['no_position'] += 1
            continue
        # DR4 native LPC (mas), scan PA east of north, ns TCB since J2010.
        point = np.array([scalar(r, 'ra0'), scalar(r, 'dec0')], dtype=float)
        if not np.isfinite(point).all():
            raise ValueError('invalid tangent point')
        if tangent is not None and not np.allclose(point, tangent, rtol=0, atol=1e-6):
            raise ValueError('mixed tangent points; transform before fitting')
        tangent = point
        w, se = array(r, 'centroid_pos_al'), array(r, 'centroid_pos_error_al')
        angle = np.deg2rad(array(r, 'scan_pos_angle'))
        t = (array(r, 'obs_time_tcb') + float(corr) - TREF) / NS_YEAR
        ck = -array(r, 'colour_factor_al')  # correction to assumed colour
        pf = float(scalar(r, 'parallax_factor_al'))
        extra = float(scalar(r, 'agis_source_excess_noise'))
        if not np.isfinite(extra) or extra < 0:
            raise ValueError('invalid AGIS excess noise')
        sig = se  # excess noise may contain the VIM signal itself
        east, north = np.sin(angle), np.cos(angle)
        # The last three columns are scaled below, once the reference flux is known.
        X = np.column_stack([east, north, np.full(10, pf), t*east, t*north,
                             ck, np.cos(3*angle), np.sin(3*angle), ck, east, north])
        used = array(f[tid], 'al_ccd_used') if f is not None else array(r, 'used_by_agis_al')
        good = ((used == 1) & np.isfinite(X).all(axis=1)
                & np.isfinite(w) & np.isfinite(sig) & (se > 0) & (abs(w) < 1e6))
        good[0] = False  # omit SM (known uncertainty issue)
        if not good.any():
            skipped['no_good_ccd'] += 1
            continue
        weight = 1 / sig[good]**2
        weight /= weight.sum()
        rows.append(weight @ X[good]); ys.append(weight @ w[good])
        errors.append(np.sqrt(weight @ sig[good]**2))
        ids.append(tid); fluxes.append(flux); flux_errors.append(fe)
    if not rows:
        raise ValueError(f'no usable matched transits: {skipped}')
    X, flux, fe = np.array(rows), np.array(fluxes), np.array(flux_errors)
    ref = flux.mean() if ref_flux is None else ref_flux
    # Event indicator is a fitted colour proxy, not measured delta nu_eff.
    affected = (np.array([tid in events for tid in ids]) if events
                else abs(flux-ref) > np.maximum(3*fe, .02*ref))
    X[:, 8] *= affected
    X[:, 9:] *= (ref/flux - 1.0)[:, None]  # published D = reference photocentre - variable position
    return X, np.array(ys), np.array(errors), np.array(ids, dtype=np.int64), flux, affected, skipped


def fit(X, y, sigma):
    A, b = X / sigma[:, None], y / sigma
    n, k = A.shape
    scale = np.linalg.norm(A, axis=0)
    if n <= k or np.any(scale == 0):
        raise ValueError('insufficient degrees of freedom or zero column')
    U, s, Vt = np.linalg.svd(A / scale, full_matrices=False)
    if s[-1] / s[0] < 1e-8:
        raise ValueError('rank deficient or ill-conditioned design')
    beta = (Vt.T @ ((U.T @ b) / s)) / scale
    rss = float(np.sum((b - A @ beta)**2))
    cov = ((Vt.T / s**2) @ Vt) / np.outer(scale, scale) * rss / (n-k)
    return beta, cov, rss, n-k, float(s[0]/s[-1])


def compare(X, y, sigma, nuisance):
    cols = list(range(5)) + (list(range(5, 9)) if nuisance else [])
    # If all visits are labelled events the constant/event colour columns
    # coincide: report unidentifiable, never silently discard chromaticity.
    null = fit(X[:, cols], y, sigma)
    alt = fit(X[:, cols + [9, 10]], y, sigma)
    beta, cov, rss, df, cond = alt
    gain = max(0., null[2]-rss)
    # Nominal F(2, df) survival; no calibrated Gaia significance claimed.
    p = (1+gain/rss)**(-df/2) if rss > 0 else None
    return {'D_mas': beta[-2:].tolist(), 'D_cov_mas2': cov[-2:, -2:].tolist(),
            'null_rss': null[2], 'rss': rss, 'df': df, 'condition': cond,
            'nominal_p': p, 'parameters': beta.tolist()}


def evaluate(X, y, sig, ids, flux, affected, skipped):
    out = {'n_visits': len(y), 'affected_visits': int(affected.sum()),
           'transit_ids': [str(i) for i in ids], 'skipped': skipped, 'models': {}}
    for name, cols in [('five', list(range(5))), ('colour', list(range(6))),
                       ('harmonic_colour', list(range(9)))]:
        try:
            b, cov, rss, df, cond = fit(X[:, cols], y, sig)
            out['models'][name] = {'parameters': b.tolist(), 'rss': rss, 'df': df,
                                   'condition': cond}
        except ValueError as exc:
            out['models'][name] = {'abstain': str(exc)}
    # Reconstruct second-harmonic flux terms from east/north projections.
    e, n = X[:, 0], X[:, 1]
    F = np.column_stack([np.ones(len(y)), n*n-e*e, 2*e*n])
    b = np.linalg.lstsq(F, flux, rcond=None)[0]
    tot = np.sum((flux-np.mean(flux))**2)
    out['flux_scan_r2'] = float(1-np.sum((flux-F@b)**2)/tot) if tot > 0 else None
    if affected.sum() < 3:
        out['abstain'] = 'fewer than three affected visits'
        return out
    # Explicit geometry check independent of the full fit condition number.
    if np.linalg.svd(X[affected, :2], compute_uv=False)[-1] < .2:
        out['abstain'] = 'insufficient affected scan directions'
        return out
    for name, nuisance in [('fixed_vim', False), ('joint_vim', True)]:
        try:
            out['models'][name] = compare(X, y, sig, nuisance)
        except ValueError as exc:
            out['models'][name] = {'abstain': str(exc)}
    # Hold out broad scan-angle sectors, not random individual CCDs.
    # These are stability checks, not independent confirmation.
    sectors = np.floor((np.arctan2(e, n) % (2*np.pi)) / (np.pi/2)).astype(int)
    holdouts = []
    for sector in range(4):
        test = sectors == sector
        train = ~test
        record = {'sector': sector, 'n_test': int(test.sum())}
        try:
            if not test.any() or affected[train].sum() < 3:
                raise ValueError('insufficient holdout coverage')
            null = fit(X[train, :9], y[train], sig[train])
            alt = fit(X[train], y[train], sig[train])
            record['D_mas'] = alt[0][-2:].tolist()
            record['heldout_rss_gain'] = float(np.sum(((y[test]-X[test,:9]@null[0])/sig[test])**2)
                                              - np.sum(((y[test]-X[test]@alt[0])/sig[test])**2))
        except ValueError as exc:
            record['abstain'] = str(exc)
        holdouts.append(record)
    out['scan_holdouts'] = holdouts
    return out


def read_table(path):
    if path.suffix == '.json':  # explicit normalized native-column fixture
        return json.loads(path.read_text())
    from astropy.table import Table  # optional: only needed for downloaded native files
    t = Table.read(path)
    # DataLink files keep values shared by all rows in the header.
    shared = {name: kind(t.meta[key]) for name, key, kind in
              (('source_id', 'SOURCEID', int), ('ra0', 'RA0', float), ('dec0', 'DEC0', float))
              if name not in t.colnames and key in t.meta}
    return [{**shared, **{name: row[name] for name in t.colnames}} for row in t]


def run(manifest, output):
    items = json.loads(manifest.read_text())
    if not isinstance(items, list) or not 1 <= len(items) <= MAX_SOURCES:
        raise ValueError('manifest must have 1–40 targets')
    if len({int(i['source_id']) for i in items}) != len(items):
        raise ValueError('duplicate source in manifest')
    paths = {manifest.parent / i[k] for i in items for k in ('astrometry', 'photometry', 'flags') if i.get(k)}
    if sum(p.stat().st_size for p in paths if p.is_file()) > MAX_BYTES:
        raise ValueError('input exceeds 1 GB cap')
    results = []
    start = time.process_time()
    for i in items:
        result = {'source_id': str(i['source_id']), 'role': i['role'],
                  'verification': i['verification'], 'reference': i.get('reference'),
                  'spurious_signal': i.get('spurious_signal', 'unchecked')}
        try:
            if time.process_time() - start >= 600:
                raise ValueError('CPU budget exhausted before target')
            if i['role'] not in ('published_vimf', 'isolated_chromatic'):
                raise ValueError('V1a calibration roles only')
            if not i['verification']:
                raise ValueError('named verification required')
            if i['role'] == 'published_vimf' and (not i.get('flags') or not i.get('reference')):
                raise ValueError('published calibration requires NSS flags and reference')
            a, p = (read_table(manifest.parent/i[k]) for k in ('astrometry','photometry'))
            f = read_table(manifest.parent/i['flags']) if i.get('flags') else None
            result.update(evaluate(*prepare(a, p, int(i['source_id']), float(i['ref_flux_g']) if i.get('ref_flux_g') is not None else None, f,
                                           i.get('event_transit_ids', []))))
            for name in ('fixed_vim', 'joint_vim'):
                model = result['models'].get(name, {})
                if 'D_mas' in model and i.get('reference'):
                    model['difference_from_nss_mas'] = (np.array(model['D_mas']) - i['reference']['D_mas']).tolist()
        except Exception as exc:
            result['error'] = f'{type(exc).__name__}: {exc}'
        results.append(result)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps({'status': 'calibration_diagnostics_only', 'results': results}, indent=2, allow_nan=False)+'\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('manifest', type=Path)
    ap.add_argument('output', type=Path)
    args = ap.parse_args()
    run(args.manifest, args.output)


if __name__ == '__main__':
    main()
