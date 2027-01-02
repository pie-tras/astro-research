#!/usr/bin/env python3
"""Rate every potential finding and write ranked.csv and unlisted.csv.

Two ratings, never combined: `real` (is it a real source doing what we say?) and
`status` (has anyone else listed it?). The rules are in README.md. Needs pandas.
"""
import math
from pathlib import Path
import pandas as pd

HERE = Path(__file__).parent
REAL = ["confirmed", "strong", "good", "fair", "weak"]
STATUS = ["unlisted", "posted by us", "not checked", "unvetted list", "published", "known"]
# Our own Skydex entries: https://skydex.org/roman-xmm-lss-nine-distant, https://skydex.org/roman-lmc-nineteen-variable-stars,
# https://skydex.org/roman-lmc-wfi01-faint-eclipsing-binaries, https://skydex.org/roman-lmc-wfi13-wfi04-faint-eclipsing-binaries
# and https://skydex.org/roman-lmc-wfi06-wfi08-faint-eclipsing-binaries
POSTED = {f"RXL{i:04d}" for i in (181, 182, 200, 201, 204, 217, 224, 226, 230)}
# Followed back to 2013 or 2014 in DECam images, see docs/precovery.md.
LATER = {"RXL0158": "R1400-E1 in roman-1400-xmm-lss-tnos (follow-up edge-of-field, 31 December 2026)"}  # listed by others after we had found them
ORBITS = {"RXL0158": "found by us in DECam images of 2013-2025, orbit of 13.3 years: a 45.61 au, e 0.147, i 23.03 deg (findings/rxl0158, Skydex follow-up e1-rxl0158-13-year-orbit)",
          "RXL0182": "found by us in DECam images of 2014-2025, orbit of 12.4 years: a 89.16 au, e 0.575, i 20.04 deg (Skydex follow-up rxl0182-12-year-orbit)",
          "RXL0204": "found by Devanshi Singh (@devanshi-s04) in Rubin alerts of 2026 and DECam images of 2014-2024, orbit of 12.3 years: a 115.8 au, e 0.692, i 23.46 deg (Skydex follow-up rxl0204-12-year-orbit)"}
POSTED_LMC = set(pd.read_csv(HERE / "skydex/findings/code/roman-lmc-nineteen-variable-stars/objects.csv").id)


HELD_BACK = {"09=": "weak match with the third visit", "alias_gap": "period less certain", "diff_dr": "change less well centred on the star",
             "prior_sep": "a listed star is close"}


def status(known, published, unvetted=""):
    return "known" if known else "published" if published else "unvetted list" if unvetted else "unlisted"


def predicted():
    """Images the search did not use: is there light where the path says, more than at blank places beside it?"""
    t = pd.read_csv(HERE / "input/prediction_images.csv")
    out = {}
    for name, g in t[~t.linked].groupby("object"):
        o, blank = g[g.place == "object"].snr, g[g.place == "beside"].snr
        hit = (o > 3).mean()
        out[name] = (len(o), int((o > 3).sum()), hit >= 0.5 and o.median() > blank.quantile(0.95))
    return out


def movers():
    m = pd.read_csv(HERE / "input/movers.csv").merge(
        pd.read_csv(HERE / "input/published_matches.csv", keep_default_na=False, na_values={"separation_arcsec": [""]}), on="id")
    rows, test = [], predicted()
    for x in m.itertuples():
        linked_by_others = bool(x.published_as)
        if x.known or x.seen_by_other_telescope:
            real = "confirmed"
        elif x.grade == "A" or (x.grade == "B" and linked_by_others):
            real = "strong"
        elif x.grade == "B" or linked_by_others:
            real = "good"
        elif x.grade == "C" or (x.image_snr >= 10 and x.seen_fraction_not_F213 >= 0.5):
            real = "fair"
        else:
            real = "weak"
        n, seen, passed = test.get(f"RXL{x.id:04d}", (0, 0, None))
        if passed:
            real = {"good": "strong", "fair": "good"}.get(real, real)
        why = [f"{x.detections} detections on {x.nights} days over {x.arc_days:.1f} days",
               f"seen in {100 * x.seen_fraction_not_F213:.0f}% of images outside F213",
               f"stacked S/N {x.image_snr:.0f}", f"mover grade {x.grade}"]
        if n:
            why.append(f"seen in {seen} of {n} images that the search did not use"
                       + ("" if passed else ", which settles nothing: most of the misses are in the glare of brighter sources"))
        if x.halves == "agree":
            why.append("both halves give the same distance")
        if x.image_snr_blank > 5:
            why.append("light at the blank place too, so the stack is not clean")
        if x.seen_by_other_telescope:
            why.append(f"others found it in {x.seen_by_other_telescope}")
        elif linked_by_others:
            why.append("others linked it from the same images")
        rows.append(dict(id=f"RXL{x.id:04d}", kind="distant mover", field="Roman 1400 XMM-LSS", ra=x.ra, dec=x.dec,
                         mjd_utc=x.mjd_utc, real=real, status=status(x.known, x.published_as), mag_f146=x.F146_abmag,
                         distance_au=x.distance_au, distance_err_au=x.distance_err_au, detections=x.detections, snr=x.image_snr,
                         known_as=x.known, published_as=x.published_as, reported_to_mpc=x.reported_to_mpc, evidence="; ".join(why)))
    for r in rows:
        if r["id"] in POSTED and r["status"] == "unlisted":
            r.update(status="posted by us", published_as="roman-xmm-lss-nine-distant (ours)")
        if r["id"] in LATER:
            r.update(status="published", published_as=LATER[r["id"]])
        if r["id"] in ORBITS:
            r.update(real="confirmed", evidence=f"{ORBITS[r['id']]}; {r['evidence']}")
        elif r["status"] in ("posted by us", "unlisted") and r["distance_err_au"] == r["distance_err_au"]:
            r["evidence"] += "; distance_err_au is 1x formal (use 3x for short arcs)"
    return rows


def fast_movers():
    rows = []
    for x in pd.read_csv(HERE / "input/ecliptic_fast_movers.csv", keep_default_na=False).itertuples():
        rows.append(dict(id=x.id, kind="asteroid-speed mover", field="Roman 1083 ecliptic", ra=x.ra, dec=x.dec, mjd_utc=x.mjd_utc,
                         real="confirmed" if x.known else "strong", status=status(x.known, x.published_as),
                         detections=x.detections, snr=x.snr, known_as=x.known, published_as=x.published_as,
                         evidence=f"{x.detections} detections in 2 hours at {x.rate_arcsec_h:.1f} arcsec/h; others linked it from the same images"))
    return rows


def variables():
    rows = []
    ogle = pd.read_csv(HERE / "input/ogle_matches.csv").set_index("event_id")
    repeat = pd.read_csv(HERE / "input/lmc_repeat.csv").set_index("event_id")
    for x in pd.read_csv(HERE / "input/lmc_variables.csv", keep_default_na=False, na_values={
            c: [""] for c in ("time_coherence", "three_point_share", "straight_line_share")}).itertuples():
        c, o = x.time_coherence, ogle.loc[x.event_id] if x.event_id in ogle.index else None
        known = x.known or (f"OGLE:{o.ogle}" if o is not None and o.matched else "")
        steady = c >= 0.8 and x.three_point_share < 0.3 and x.straight_line_share < 0.7
        if known or (x.published_as and c >= 0.5):
            real = "strong"  # never "confirmed": we did not compare periods
        elif steady:
            real = "good"
        elif c >= 0.5 or x.published_as:
            real = "fair"
        else:
            real = "weak"
        # images the search did not use, see repeat_lmc.py
        again = repeat.loc[x.event_id]
        if again.repeat_corr >= 0.8:
            real = {"good": "strong", "fair": "good", "weak": "fair"}.get(real, real)
        elif again.repeat_corr < 0.3:
            real = "weak"
        s = status(known, x.published_as, x.unvetted_in)
        why = f"coherence {c:.2f}; three brightest points hold {100 * x.three_point_share:.0f}% of the signal" if c == c else "too few good points to test"
        if again.repeat_corr != again.repeat_corr:
            why += "; could not be compared in unused images"
        else:
            why += (f"; {'repeats' if again.repeat_corr >= 0.8 else 'does not repeat' if again.repeat_corr < 0.3 else 'repeats in part'} "
                    f"in {again.unused_images:.0f} unused images (correlation {again.repeat_corr:.2f})")
        if again.period_hours == again.period_hours:
            why += f"; period about {again.period_hours:.1f} hours, or half or twice that"
        if o is not None and (not x.known or x.known.startswith("OGLE4:")):
            why += f"; {o.ogle} is {o.separation_arcsec:.2f} arcsec away"
            if not o.matched and o.ogle in x.known:
                why += ", matched visually (other_periods_as_good = 0.125; docs/roman-lmc-search.md)"
            elif not o.matched:
                why += ", too far to call it the same star"
            elif o.fold_explains == o.fold_explains:
                why += (f" and our curve {'follows' if o.other_periods_as_good < 0.05 else 'does not clearly follow'} "
                        f"its period of {o.period_days:.3f} days")
        rows.append(dict(id=f"RLMC-{x.event_id}", kind=x.kind, field="Roman 1018 LMC", ra=x.ra, dec=x.dec, real=real, status=s,
                         detections=x.n_detections, snr=x.snr, known_as=known,
                         published_as=x.published_as or x.unvetted_in, evidence=why))
    for r in rows:
        if r["id"] in POSTED_LMC and r["status"] == "unlisted":
            r.update(status="posted by us", published_as="roman-lmc-nineteen-variable-stars (ours)")
    return rows


def repeated_variables(var_rows):
    """Stars of the search of all 350,491 stars, which repeat on another night. The 25 that variables() has too keep their multi-visit notes."""
    old = pd.read_csv(HERE / "input/lmc_variables.csv")
    by_id = {r["id"]: r for r in var_rows}
    rows = []
    for x in pd.read_csv(HERE / "roman_lmc_wfi01_two_visit.csv", keep_default_na=False).itertuples():
        cos_dec = math.cos(math.radians(float(x.dec)))
        sep = (((old.ra - x.ra) * cos_dec * 3600) ** 2 + ((old.dec - x.dec) * 3600) ** 2) ** 0.5
        why = f"repeats 12 days earlier (correlation {float(x.r17):.2f})"
        third_ok = str(x.three_visit_gold) == "True" or (
            x.r09_f146 != "" and x.dchi2_09_f146 != "" and float(x.r09_f146) >= 0.70 and float(x.dchi2_09_f146) >= 17.0
        )
        if third_ok:
            why += f" and 20 days earlier on other detectors ({float(x.r09_f146):.2f})"
        why += f"; {x.visually_vetted_note}" if x.visually_vetted_note else ""
        nearest = sep.idxmin()
        if sep.loc[nearest] < 0.3:
            target = by_id[f"RLMC-{old.loc[nearest, 'event_id']}"]
            target["evidence"] += f"; all-star search: {why}"
            continue
        lists = [m.strip() for m in x.matched_prior_lists.split(";") if m.strip()]
        catalogues = [m for m in lists if m.startswith(("JWST", "Hubble"))]
        unvetted = [m for m in lists if m.startswith(("vishnu597", "scope-ml"))]
        ours = [m for m in lists if m == "roman-lmc-wfi01-faint-eclipsing-binaries"]
        published = [m for m in lists if m not in catalogues + unvetted + ours]
        s = "posted by us" if ours else status("; ".join(catalogues), "; ".join(published), "; ".join(unvetted))
        rows.append(dict(id=x.designation, kind="variable", field="Roman 1018 LMC, all stars", ra=x.ra, dec=x.dec, mag_f146=x.F146_ab_p1006,
                         real="strong" if str(x.three_visit_gold) == "True" or catalogues or published else "good", status=s,
                         known_as="; ".join(catalogues), published_as="; ".join(published) or "; ".join(unvetted) or "".join(f"{m} (ours)" for m in ours),
                         evidence=why))
    return rows


def two_more_detectors():
    """Eclipsing binary candidates on WFI13 and WFI04, seen in three visits. Stars in other people's lists are not in this file."""
    rows = []
    for x in pd.read_csv(HERE / "roman_lmc_wfi13_wfi04_three_visit.csv", keep_default_na=False).itertuples():
        posted = x.tier == "gold_42"
        third = float(x.r_p1006_f146)
        dchi09 = float(x.dchi2_p1006_f146)
        why = (f"repeats 12 days earlier (correlation {float(x.r_nov17):.2f}) {'and' if third >= 0.4 else 'but not'} 20 days earlier ({third:.2f}); "
               f"period {float(x.period_d) * 24:.2f} hours, {float(x.depth_pct):.0f}% deep")
        if not posted:
            reasons = [words for code, words in HELD_BACK.items() if code in x.hold_reason]
            if reasons:
                why += "; held back: " + ", ".join(reasons)
        real = "strong" if posted else "weak" if (third < 0.3 or dchi09 < 0) else "good"
        rows.append(dict(id=x.designation, kind="variable", field="Roman 1018 LMC, WFI13 and WFI04", ra=x.ra_deg, dec=x.dec_deg, mag_f146=x.F146_ab,
                         real=real, status="posted by us" if posted else "unlisted",
                         published_as="roman-lmc-wfi13-wfi04-faint-eclipsing-binaries (ours)" if posted else "", evidence=why))
    return rows


def pairs_wfi06_wfi08():
    """Eclipsing binary candidates on WFI06 and WFI08, checked in a third visit. Stars in other people's lists are not in this file."""
    rows = []
    for x in pd.read_csv(HERE / "roman_lmc_wfi06_wfi08_three_visit.csv", keep_default_na=False).itertuples():
        posted = x.tier == "holds_up_40"
        why = (f"repeats 12 days earlier (correlation {x.r_nov17:.2f}) {'and' if posted else ', tested again'} 20 days earlier ({x.r_nov09:.2f}); "
               f"dips every {x.dip_period_d * 24:.2f} hours").replace(") ,", "),")
        if not posted:
            why += f"; held back: {x.held_back_because}"
        rows.append(dict(id=x.designation, kind="variable", field="Roman 1018 LMC, WFI06 and WFI08", ra=x.ra_deg, dec=x.dec_deg, mag_f146=x.f146_ab,
                         real="strong" if posted else "fair" if "from a neighbor" in x.held_back_because else "good",
                         status="posted by us" if posted else "unlisted",
                         published_as="roman-lmc-wfi06-wfi08-faint-eclipsing-binaries (ours)" if posted else "", evidence=why))
    return rows


def brightenings_wfi06_wfi08():
    """Localized slow brightening candidates (not shown to be one-time) and three Skydex slow-events.csv controls on WFI06 and WFI08."""
    rows = []
    for x in pd.read_csv(HERE / "roman_lmc_wfi06_wfi08_brightenings.csv", keep_default_na=False).itertuples():
        ctrl = x.tier == "control_skydex_slow_event"
        cap = " (hits 50-point cap)" if str(x.hit_max_width_cap) == "True" else ""
        other = f"other visit: {x.other_visit_state}" + (f" (chi2/n {float(x.other_visit_chi2):.2f})" if x.other_visit_chi2 != "" else "")
        why = (f"{x.discovery_visit}, {float(x.dur_h):.2f} h{cap}, +{float(x.direct_rel_amp_pct):.2f}% direct amp, "
               f"SNR15 {float(x.direct_snr15):.1f}, conc {float(x.ev_conc_15_20):.2f}, offset {float(x.diff_rad_px):.2f} px; "
               f"chi2_wave-chi2_bump {float(x.dchi2_wave_minus_bump):+.1f} at P {float(x.wave_best_p_h):.1f} h; {other}; "
               "not shown to be one-time")
        rows.append(dict(id=f"{x.sca}-{x.source_id}", kind="slow brightening", field="Roman 1018 LMC, WFI06 and WFI08 brightenings",
                         ra=float(x.ra), dec=float(x.dec), mjd_utc=float(x.mjd_start), mag_f146=float(x.f146_ab),
                         snr=float(x.direct_snr15), real="fair", status="published" if ctrl else "unlisted",
                         published_as="roman-lmc-short-brightening-event-search (slow-events.csv)" if ctrl else "",
                         evidence=why))
    return rows


def others():
    rows = []
    for x in pd.read_csv(HERE / "input/other.csv", keep_default_na=False, na_values={"mjd_utc": [""]}).to_dict("records"):
        x["status"] = "not checked" if x["id"] in ("ZTF-2", "ZTF-3", "ZTF-4", "ZTF-5") else status(x["known"], x["published_as"])
        x["known_as"] = x.pop("known")
        x.pop("span_days")
        rows.append(x)
    return rows


def main():
    var_rows = variables()
    rep_rows = repeated_variables(var_rows)
    t = pd.DataFrame(movers() + fast_movers() + var_rows + rep_rows + two_more_detectors() + pairs_wfi06_wfi08() + brightenings_wfi06_wfi08() + others())
    t["detections"] = t.detections.astype("Int64")
    t["_r"] = t.real.map(REAL.index)
    # S/N means different things for movers and variables: inside one rating, movers come first
    t["_k"] = ~t.kind.str.contains("mover")
    t = t.sort_values(["_r", "_k", "detections", "snr"], ascending=[True, True, False, False], kind="stable").drop(columns=["_r", "_k"])
    t.insert(0, "rank", range(1, len(t) + 1))
    assert t.id.is_unique and t.status.isin(STATUS).all() and t.real.isin(REAL).all()
    order = ["rank", "id", "kind", "field", "real", "status", "ra", "dec", "mjd_utc", "mag_f146", "distance_au", "distance_err_au",
             "detections", "snr", "known_as", "published_as", "reported_to_mpc", "evidence"]
    t[order].to_csv(HERE / "ranked.csv", index=False)
    t[t.status == "unlisted"][order].drop(columns=["known_as", "published_as", "reported_to_mpc"]).to_csv(HERE / "unlisted.csv", index=False)
    for name, g in t.groupby("field"):
        print("\n" + name)
        print(pd.crosstab(g.real, g.status).reindex([r for r in REAL if r in set(g.real)]).to_string())


if __name__ == "__main__":
    main()
