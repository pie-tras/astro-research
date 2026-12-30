"""Offline optical timing/coverage and provisional field split; no radio flux."""
import argparse
import hashlib
import json
from pathlib import Path

from research_vast_r1b_preflight import tess_screen,ztf_screen,file_info,valid_tess
from research_vast_r1b_synthetic import mcnemar_power

def independent_visits(epochs,state):
    # Multiple observations within one day do not yield independent visits.
    n=0;last=-float("inf")
    for e in sorted(epochs,key=lambda e:e["mjd_start"]):
        if e["state"]==state and e["mjd_start"]-last>=1:
            n+=1;last=e["mjd_start"]
    return n

def field_split(candidates,r1a_fields=()):
    """Connected components of source-to-field edges prevent field leakage."""
    groups=[]
    for c in candidates:
        match=[g for g in groups if any(set(x["fields"])&set(c["fields"]) for x in g)]
        merged=[c]+[x for g in match for x in g]
        groups=[g for g in groups if g not in match]+[merged]
    out={}
    for g in groups:
        fields=sorted({f for c in g for f in c["fields"]})
        key="|".join(fields)
        # R1a-examined sources/fields cannot be heldout. Otherwise fixed hash.
        partition="development" if any(c["r1a_seen"] for c in g) or set(fields)&set(r1a_fields) or int(hashlib.sha256(key.encode()).hexdigest(),16)%2==0 else "heldout"
        for c in g:out[c["source"]]=dict(group=key,partition=partition)
    return out

def screen(root,catalogue):
    cand=catalogue["candidates"]
    manifest={x["source"]:x for x in json.loads((root/"product-manifest.json").read_text())}
    logs=json.loads((root/"archive-log.json").read_text())
    split=field_split(cand,catalogue["r1a_fields"])
    rows=[]
    for c in cand:
        sid=c["source"]
        row=dict(source=sid,srsc=c["srsc"],r1a_seen=c["r1a_seen"],distance_pc=c["distance_pc"],
                 n_radio=len(c["epochs"]),**split[sid],tess_products=[],tess_errors=[])
        z=root/f"ztf-{sid}.csv"
        if z.exists():
            try:row["ztf"]=ztf_screen(z,c); row["ztf_file"]=file_info(z)
            except (ValueError,KeyError,TypeError) as e:row["ztf_error"]=str(e)
        elif c["dec_deg"]>-28:row["ztf_error"]="retrieval failed"
        else:row["ztf_error"]="outside prespecified northern coverage screen"
        mast=root/f"mast-{sid}.json"
        if mast.exists():
            j=json.loads(mast.read_text())
            row["mast_file"]=file_info(mast)
            if j.get("status")=="COMPLETE" and j.get("paging",{}).get("pagesFiltered",1)<=1:
                products=j["data"]
                row["mast_rows"]=len(products)
                row["mast_standard_spoc_any"]=any(valid_tess(p,c) for p in products)
                # Generous upper bound: any returned timeseries provenance or target,
                # padded sector intervals; not verified point coverage or association.
                row["mast_any_overlap_images"]=sum(any(p.get("t_min") is not None and p.get("t_max") is not None
                    and p["t_min"]-.02<=e["mjd_end"] and p["t_max"]+.02>=e["mjd_start"] for p in products)
                    for e in c["epochs"])
        m=manifest.get(sid)
        if m is None:row["tess_errors"].append("missing metadata")
        elif m["error"]:row["tess_errors"].append(m["error"])
        best={}
        for p in (m["products"] if m else []):
            path=root/f"tess-{sid}-{p['obsid']}.fits"
            if not path.exists():
                row["tess_errors"].append(f"sector {p['sequence_number']} retrieval failed");continue
            try:r=tess_screen(path,p,c)
            except (ValueError,KeyError,TypeError,OSError) as e:
                row["tess_errors"].append(f"sector {p['sequence_number']}: {e}");continue
            row["tess_products"].append(dict(**r,file=file_info(path)))
            for iid,v in r["epochs"].items():
                # Choose better classified coverage, no optical state-based product selection.
                if iid not in best or v["classified_coverage"]>best[iid]["classified_coverage"]:best[iid]=v
        states=[dict(image_id=e["image_id"],mjd_start=e["mjd_start"],**best.get(str(e["image_id"]),
                      dict(good_coverage=0.,classified_coverage=0.,g=None,state="unknown"))) for e in c["epochs"]]
        on=independent_visits(states,"on");off=independent_visits(states,"off")
        row.update(epochs=states,n_good_80=sum(e["good_coverage"]>=.8 for e in states),
                   n_classified=sum(e["classified_coverage"]>=.8 for e in states),
                   independent_on=on,independent_off=off,timing_eligible=on>=2 and off>=2)
        rows.append(row)
    eligible=[r for r in rows if r["timing_eligible"]]
    held=[r for r in eligible if r["partition"]=="heldout" and not r["r1a_seen"]]
    prospective_quiet=[r for r in rows if r["independent_off"]>=4 and r["independent_on"]==0]
    # Not independent radio nulls; no certified controls or verified positives.
    return dict(n_candidates=len(rows),n_r1a_seen=sum(r["r1a_seen"] for r in rows),
            n_with_valid_ztf=sum("ztf" in r for r in rows),n_ztf_nonempty=sum(r.get("ztf",{}).get("matched_good",0)>0 for r in rows),
            n_mast_complete=sum("mast_rows" in r for r in rows),n_mast_nonempty=sum(r.get("mast_rows",0)>0 for r in rows),
            n_mast_any_overlap=sum(r.get("mast_any_overlap_images",0)>0 for r in rows),
            n_mast_at_least_four_overlap=sum(r.get("mast_any_overlap_images",0)>=4 for r in rows),
            n_with_valid_tess=sum(bool(r["tess_products"]) for r in rows),
            n_good_radio_epoch=sum(r["n_good_80"] for r in rows),n_classified=sum(r["n_classified"] for r in rows),
            n_timing_eligible=len(eligible),n_heldout_timing_eligible=len(held),n_prospective_quiet=len(prospective_quiet),
            n_field_groups=len(set(r["group"] for r in rows)),n_provisional_heldout=sum(r["partition"]=="heldout" for r in rows),
            independent_verified_radio_positives=0,independent_radio_null_labels=0,
            exact_mcnemar_power_verified=0.,
            optimistic_max_power_if_all_heldout_eligible_verified=mcnemar_power(len(held),.3,.3),
            decision="STOP: timing/independent-label gate not met" if len(eligible)<10 or not held else
                     "STOP: no independent radio coupling/negative labels; power not established",
            rows=rows,requests=logs,downloaded_bytes=sum(x["saved_bytes"] for x in logs))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--catalogue",required=True,type=Path);p.add_argument("--optical-dir",required=True,type=Path)
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args();a.output.write_text(json.dumps(screen(a.optical_dir,json.loads(a.catalogue.read_text())),indent=2,allow_nan=False)+"\n")
