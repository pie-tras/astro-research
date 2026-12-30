"""Bounded VAST DR1 catalogue reproduction; no network, discovery, or full-image fits.

Requires numpy, pandas, pyarrow. Supply the three released tables, supplement
Table 2 as table2.csv, and (optionally) casda-tap.xml and casda-gain-tap.xml.
All fluxes in mJy.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

PREFIX = "VAST_Extragal_DR1_"
TOL = 1e-6

def sep(ra, dec, ra0, dec0):
    a, b, a0, b0 = map(np.deg2rad, (ra, dec, ra0, dec0))
    h = np.sin((b-b0)/2)**2 + np.cos(b)*np.cos(b0)*np.sin((a-a0)/2)**2
    return np.rad2deg(2*np.arcsin(np.sqrt(np.clip(h, 0, 1))))

def metrics(x, e):
    x, e = np.asarray(x, float), np.asarray(e, float)
    if (x.ndim != 1 or e.ndim != 1 or x.shape != e.shape or len(x) < 2
            or not np.all(np.isfinite(x) & np.isfinite(e) & (e > 0))):
        raise ValueError("Invalid flux/error or too few epochs")
    mean = x.mean()
    if mean == 0:
        raise ValueError("Undefined modulation index")
    w = 1/e**2
    return float(np.std(x, ddof=1)/mean), float(np.sum(w*(x-np.average(x, weights=w))**2)/(len(x)-1))

def reference(x, e):
    xs, es = list(map(float, x)), list(map(float, e))
    n = len(xs)
    if n < 2 or len(es) != n or not all(math.isfinite(z) for z in xs) or not all(
            math.isfinite(s) and s > 0 for s in es):
        raise ValueError("Invalid flux/error or too few epochs")
    mu = math.fsum(xs)/n
    if mu == 0:
        raise ValueError("Undefined modulation index")
    weights = [1/(s*s) for s in es]
    wm = math.fsum(w*z for w,z in zip(weights,xs))/math.fsum(weights)
    return (math.sqrt(math.fsum((z-mu)**2 for z in xs)/(n-1))/mu,
            math.fsum(((z-wm)/s)**2 for z,s in zip(xs,es))/(n-1))

def agrees(a, b):
    return bool(math.isclose(a, b, rel_tol=TOL, abs_tol=1e-10))

def coverage(images, ra, dec):
    distance = sep(images.centre_ra, images.centre_dec, ra, dec)
    # No WCS masks: inscribed/circumscribed radii of nominal square fields.
    inner = distance <= np.minimum(images.physical_bmaj, images.physical_bmin)/2
    outer = distance <= np.hypot(images.physical_bmaj, images.physical_bmin)/2
    return dict(inner_epochs=int(inner.sum()), outer_epochs=int(outer.sum()),
                nearest_centre_deg=float(distance.min()),
                median_image_rms_mjy=float(images.loc[inner,"rms_median"].median()) if inner.any() else None)

def file_info(path):
    with path.open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    return dict(bytes=path.stat().st_size, sha256=sha)

def parse_tap(path):
    rootxml = ET.parse(path).getroot()
    status = [i.attrib.get("value") for i in rootxml.findall(".//{*}INFO")
              if i.attrib.get("name") == "QUERY_STATUS"]
    if status != ["OK"]:
        raise ValueError(f"Non-complete TAP response: {status}")
    table = rootxml.find(".//{*}TABLE")
    names = [f.attrib["name"] for f in table.findall("{*}FIELD")]
    rows = pd.DataFrame([[td.text for td in tr] for tr in table.findall(".//{*}TR")], columns=names)
    rows["sbid"] = rows.obs_id.str.extract(r"(\d+)$").astype(int)
    return status, rows

def run(root):
    files = [root/(PREFIX+n) for n in ("source_df.parquet", "measurement_df.parquet", "image_df.csv")]
    source = pd.read_parquet(files[0]).set_index("source", verify_integrity=True)
    pf = pq.ParquetFile(files[1])
    images = pd.read_csv(files[2]).set_index("image_id", verify_integrity=True)
    images["field"] = images.name.str.extract(r"(VAST_\d+[+-]\d+)\.SB", expand=False)
    if images.field.isna().any():
        raise ValueError("Unrecognized field name")
    pub = pd.read_csv(root/"table2.csv")
    # Pick first ten by ascending source ID per published class, plus replace
    # the last star with the prespecified LP 591-256 archive test if needed.
    chosen = pd.concat([pub[pub.Classification.eq(c)].sort_values("source_id").head(10)
                        for c in ("star", "pulsar", "agn")])
    lp = pub[pub.source_id.eq(13766065)]
    if len(lp)==1 and int(lp.iloc[0].source_id) not in set(chosen.source_id):
        chosen = pd.concat([chosen.drop(chosen[chosen.Classification.eq("star")].index[-1]), lp])
    if not chosen.source_id.is_unique or len(chosen) != 30:
        raise ValueError("Unexpected supplement sample")
    selected = {}
    for row in chosen.itertuples():
        sid = int(row.source_id)
        if sid not in source.index:
            raise ValueError(f"Published ID missing: {sid}")
        cat = source.loc[sid]
        offset = float(sep(cat.wavg_ra, cat.wavg_dec,row.ra_deg,row.dec_deg)*3600)
        if offset > 3:
            raise ValueError(f"Published position mismatch: {sid}, {offset} arcsec")
        selected[sid] = dict(label=row.Classification, name=row.name, offset_arcsec=offset,
                             paper_eta=float(row.eta), paper_v=float(row.V), paper_n=int(row.N_T),
                             paper_forced=int(row.N_f))
    positive_ids = tuple(selected)
    # Detection-selected, pre-defined stable controls, not blind negative labels.
    pool = source.loc[(source.n_measurements>=8)&(source.n_siblings==0)&(source.n_relations==0)
        &source.avg_compactness.between(.8,1.2)&(source.avg_flux_peak>0)&
        (source.v_peak.between(0,.15))&(source.eta_peak<=2)].drop(index=pub.source_id,errors="ignore")
    pool = pool.sort_index()
    # One match for the first 7 star, 7 pulsar and 6 AGN IDs in chosen order; deterministic
    # score combines separation, log flux ratio and relative epoch-count difference.
    matches = []
    control_targets = [sid for c,n in (("star",7),("pulsar",7),("agn",6))
                       for sid in [i for i,x in selected.items() if x["label"]==c][:n]]
    for sid in control_targets:
        p = source.loc[sid]
        d = sep(pool.wavg_ra,pool.wavg_dec,p.wavg_ra,p.wavg_dec)
        lr = np.log(pool.avg_flux_peak/p.avg_flux_peak).abs()
        eligible = (d<=3)&(lr<=np.log(3))&(abs(pool.n_measurements-p.n_measurements)<=5)
        score = d/3+lr+abs(pool.n_measurements-p.n_measurements)/5
        if not eligible.any():
            matches.append(dict(target=sid,control=None))
            continue
        ctrl = int(score[eligible].idxmin())
        selected[ctrl] = dict(label="catalogue-stable control",matched_target=sid,
                              separation_deg=float(d.loc[ctrl]), flux_ratio=float(pool.loc[ctrl,"avg_flux_peak"]/p.avg_flux_peak))
        matches.append(dict(target=sid,control=ctrl))
        pool = pool.drop(ctrl)
    # Stable bright compact calibrators, independent of selected sample; no
    # eta/V cuts here. For each positive choose nearest eight, within 2.5 deg.
    cal = source.loc[(source.n_measurements>=8)&(source.n_forced==0)&(source.min_snr>=20)
        &source.avg_compactness.between(.8,1.2)&(source.n_siblings==0)&(source.n_relations==0)
        &(source.n_neighbour_dist>=1/60)].drop(index=list(set(selected)|set(pub.source_id)),errors="ignore").sort_index()
    cal_ids=set()
    for sid in positive_ids:
        p=source.loc[sid]; d=sep(cal.wavg_ra,cal.wavg_dec,p.wavg_ra,p.wavg_dec)
        cal_ids.update(map(int,d[d<=2.5].nsmallest(8).index))
    cols=["source","image_id","flux_peak","flux_peak_err","flux_int","flux_int_err","forced","has_siblings","flag_c4","local_rms"]
    ids = set(selected)|cal_ids
    chunks=[]
    for batch in pf.iter_batches(columns=cols,batch_size=131072):
        frame=batch.to_pandas()
        chunks.append(frame[frame.source.isin(ids)])
    meas=pd.concat(chunks,ignore_index=True)
    if not meas.image_id.isin(images.index).all():
        raise ValueError("Unknown image ID")
    if meas.duplicated(["source","image_id"]).any():
        raise ValueError("Duplicate source/image")
    outcomes=[]
    for sid,label in selected.items():
        m=meas[meas.source.eq(sid)]
        p=source.loc[sid]
        row=dict(source=sid,**label,n=len(m),forced=int(m.forced.sum()),negative_peak=int((m.flux_peak<0).sum()),
                 sibling_rows=int(m.has_siblings.sum()),flag_c4_rows=int(m.flag_c4.sum()),
                 count_agree=bool(len(m)==p.n_measurements and m.forced.sum()==p.n_forced))
        for kind in ("peak","int"):
            x,e=m["flux_"+kind],m["flux_"+kind+"_err"]
            v,eta=metrics(x,e); rv,re=reference(x,e)
            for key,val,ref in (("v",v,rv),("eta",eta,re)):
                n=key+"_"+kind
                row[n]=val; row[n+"_release"]=float(p[n])
                row[n+"_agreement"]=agrees(val,p[n]); row[n+"_independent"]=agrees(val,ref)
        row["variable_cut"]=bool(row["v_peak"]>.47 and row["eta_peak"]>17.6)
        if "paper_eta" in row:
            row["paper_rounding_agree"]=bool(abs(row["eta_peak"]-row["paper_eta"])<=.00501 and abs(row["v_peak"]-row["paper_v"])<=.00501)
            row["paper_counts_agree"]=bool(row["paper_n"]==row["n"] and row["paper_forced"]==row["forced"])
        outcomes.append(row)
    # Paired peak/integrated ratios for the same sources/epochs. Keep the
    # original field-specific leave-one-out normalization for each flux type.
    cm = meas[meas.source.isin(cal_ids)].join(images[["field"]], on="image_id")
    ratios = []
    for (_, field), g in cm.groupby(["source", "field"]):
        g = g[g.flux_peak.gt(0) & np.isfinite(g.flux_peak)
              & g.flux_int.gt(0) & np.isfinite(g.flux_int)]
        if len(g) < 5:
            continue
        peak, integ = g.flux_peak.to_numpy(), g.flux_int.to_numpy()
        for j, image in enumerate(g.image_id):
            pr = float(peak[j]/np.median(np.delete(peak, j)))
            ir = float(integ[j]/np.median(np.delete(integ, j)))
            ratios.append((int(image), pr, ir, pr/ir))
    rr = pd.DataFrame(ratios, columns=["image_id", "peak_ratio", "integrated_ratio", "peak_over_integrated_ratio"])
    gain = rr.groupby("image_id").agg(n=("peak_ratio", "count"),
        peak_ratio=("peak_ratio", "median"), integrated_ratio=("integrated_ratio", "median"),
        peak_over_integrated_ratio=("peak_over_integrated_ratio", "median")).query("n>=5")
    science_images = set(meas[meas.source.isin(selected)].image_id)
    gain = gain[gain.index.isin(science_images)]
    gabs = abs(gain.peak_ratio-1)
    iabs = abs(gain.integrated_ratio-1)
    # Nominal restoring area (proportional to FWHM major*minor), relative to
    # median over all released images within the field, not a measured source PSF.
    beam_area = images.beam_bmaj * images.beam_bmin
    field_area = beam_area.groupby(images.field).transform("median")
    gain_rows = [dict(image_id=int(i), n=int(r.n), ratio=float(r.peak_ratio),
        peak_ratio=float(r.peak_ratio), integrated_ratio=float(r.integrated_ratio),
        peak_over_integrated_ratio=float(r.peak_over_integrated_ratio))
        for i, r in gain.iterrows()]
    # The seven original peak-tail images are fixed by the +/-5% diagnostic.
    # Report matching raw Stokes I quality as metadata only (not corrected-image QA).
    gain_tap = root/"casda-gain-tap.xml"
    gain_status, gain_meta = parse_tap(gain_tap) if gain_tap.exists() else (None, None)
    tail = []
    for i, r in gain[gabs > .05].iterrows():
        image = images.loc[i]
        sbid = int(image.SBID)
        quality, filenames = None, []
        if gain_meta is not None:
            match = gain_meta[(gain_meta.sbid == sbid) & gain_meta.pol_states.eq("/I/")
                              & gain_meta.dataproduct_subtype.eq("cont.restored.t0")
                              & gain_meta.obs_collection.eq("VAST")]
            match = match[match.filename.str.contains(f".{image.field}.SB{sbid}.", regex=False, na=False)]
            quality = sorted(set(match.quality_level.dropna())) or None
            filenames = sorted(set(match.filename.dropna()))
        tail.append(dict(image_id=int(i), sbid=sbid, field=image.field, n=int(r.n),
            peak_ratio=float(r.peak_ratio), integrated_ratio=float(r.integrated_ratio),
            peak_over_integrated_ratio=float(r.peak_over_integrated_ratio),
            beam_bmaj_arcsec=float(image.beam_bmaj*3600), beam_bmin_arcsec=float(image.beam_bmin*3600),
            beam_bpa_deg=float(image.beam_bpa), nominal_beam_area_over_field_median=float(beam_area.loc[i]/field_area.loc[i]),
            casda_raw_i_quality=quality, casda_raw_i_filenames=filenames))
    points={"XMM-LSS":(35.5,-4.5),"LMC centre":(80.894,-69.756),
            "Galactic centre":(266.4051,-28.936175),"LP 591-256":(46.0104167,.7638889)}
    for sid in positive_ids:
        p=source.loc[sid]; points[str(sid)]=(p.wavg_ra,p.wavg_dec)
    fp={k:coverage(images,*coords) for k,coords in points.items()}
    gal_lat=90-sep(images.centre_ra,images.centre_dec,192.85948,27.12825)
    report=dict(files={f.name:file_info(f) for f in files+[root/"table2.csv"]},
        versions=dict(numpy=np.__version__,pandas=pd.__version__,pyarrow=__import__("pyarrow").__version__),
        sources=len(source),measurements=pf.metadata.num_rows,images=len(images),fields=int(images.field.nunique()),
        field_epochs_abs_b_lt_5=int((abs(gal_lat)<5).sum()),coverage=fp,
        matches=matches,outcomes=outcomes,calibrators=len(cal_ids),gain_images=len(gain),
        science_images=len(science_images),gain_median_abs=float(gabs.median()) if len(gain) else None,
        gain_p90_abs=float(gabs.quantile(.9)) if len(gain) else None,
        gain_max_abs=float(gabs.max()) if len(gain) else None,
        integrated_gain_median_abs=float(iabs.median()) if len(gain) else None,
        integrated_gain_p90_abs=float(iabs.quantile(.9)) if len(gain) else None,
        integrated_gain_max_abs=float(iabs.max()) if len(gain) else None,
        peak_tail_counts=dict(below_095=int((gain.peak_ratio < .95).sum()),
                              above_105=int((gain.peak_ratio > 1.05).sum()),
                              below_090=int((gain.peak_ratio < .90).sum())),
        integrated_tail_counts=dict(below_095=int((gain.integrated_ratio < .95).sum()),
                                    above_105=int((gain.integrated_ratio > 1.05).sum()),
                                    below_090=int((gain.integrated_ratio < .90).sum())),
        gain_tail_casda_query_status=gain_status, gain_tail=tail, gain_rows=gain_rows)
    tap=root/"casda-tap.xml"
    if tap.exists():
        status, rows = parse_tap(tap)
        rows["in_dr1"]=rows.sbid.isin(images.SBID)
        report["casda"]={"query_status":status,
            "counts":[dict(pol=p,subtype=s,quality=q,dr1_overlap=bool(o),n=int(n)) for (p,s,q,o),n in rows.groupby(["pol_states","dataproduct_subtype","quality_level","in_dr1"]).size().items()],
            "sbids":sorted(map(int,rows.sbid.unique())),"dr1_overlap_sbids":sorted(map(int,rows.loc[rows.in_dr1,"sbid"].unique()))}
    return report

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(run(args.data_dir),indent=2,allow_nan=False)+"\n")

