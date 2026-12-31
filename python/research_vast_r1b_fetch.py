"""Bounded public optical archive requests for the frozen R1b-cat cohort."""
import argparse
import concurrent.futures as cf
import json
from pathlib import Path
import subprocess

from research_vast_r1b_preflight import overlapping_products,mast_search_radius

MAST = "https://mast.stsci.edu/api/v0/invoke"
ZTF = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
M_DOWNLOAD = "https://mast.stsci.edu/api/v0.1/Download/file"
MAX_TESS = 40
MAX_STARS = 50

def request(task):
    label,args,path,limit=task
    if path.exists(): path.unlink()
    p=subprocess.run(["curl","-fLsS","--max-time","45","--max-filesize",str(limit),
        "--max-redirs","3","-w","%{http_code} %{size_download}","-o",str(path),*args],
        capture_output=True,text=True)
    if p.returncode and path.exists():path.unlink()
    return dict(label=label,file=path.name,curl_exit=p.returncode,http_and_bytes=p.stdout.strip(),
                error=p.stderr.strip()[:300] if p.returncode else None,
                saved_bytes=path.stat().st_size if path.exists() else 0)

def batch(tasks):
    with cf.ThreadPoolExecutor(max_workers=3) as pool:
        results=list(pool.map(request,tasks))
    return results

def metadata(root,candidates,tess_only=False):
    jobs=[]
    for c in candidates:
        source=c["source"]
        ra,dec=c["ra_deg"],c["dec_deg"]
        q={"service":"Mast.Caom.Filtered.Position","format":"json","pagesize":100,"page":1,
            "params":{"columns":"obsid,obs_id,obs_collection,dataproduct_type,provenance_name,target_name,s_ra,s_dec,t_min,t_max,t_exptime,sequence_number,dataURL",
            "filters":[{"paramName":"obs_collection","values":["TESS","HLSP"]},
                {"paramName":"dataproduct_type","values":["timeseries"]},
                {"paramName":"t_min","values":[{"min":60075,"max":60809}]}],
            "position":f"{ra},{dec},{mast_search_radius(c):.10f}"}}
        jobs.append((f"MAST {source}",["--data-urlencode","request="+json.dumps(q),MAST],root/f"mast-{source}.json",2000000))
        if not tess_only and dec>-28:
            jobs.append((f"ZTF {source}",["-G",ZTF,"--data-urlencode",f"POS=CIRCLE {ra} {dec} 0.0013888889",
                "--data-urlencode","TIME=60108 60809","--data-urlencode","FORMAT=csv",
                "--data-urlencode","BAD_CATFLAGS_MASK=65535"],root/f"ztf-{source}.csv",3000000))
    return batch(jobs)

def products(root,candidates):
    jobs=[]; manifest=[]
    for c in candidates:
        path=root/f"mast-{c['source']}.json"
        if not path.exists(): continue
        try: selected,err=overlapping_products(json.loads(path.read_text()),c)
        except (ValueError, KeyError, TypeError) as e:
            manifest.append(dict(source=c["source"],error=str(e),products=[]));continue
        manifest.append(dict(source=c["source"],error=err,products=selected))
    tic_sources={}
    for row in manifest:
        for p in row["products"]:
            tic_sources.setdefault(p["association"]["tic"],set()).add(row["source"])
    for row in manifest:
        selected=row["products"]
        if any(len(tic_sources[p["association"]["tic"]])>1 for p in selected):
            row.update(error="TIC matched multiple frozen stars",products=[])
            continue
        if len(jobs)+len(selected)>MAX_TESS:
            row.update(error="whole-star product cap",products=[])
            continue
        for p in selected:
            jobs.append((f"TESS {row['source']} sector {p['sequence_number']}",
                ["-G",M_DOWNLOAD,"--data-urlencode","uri="+p["dataURL"]],
                root/f"tess-{row['source']}-{p['obsid']}.fits",12000000))
    (root/"product-manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    return batch(jobs)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--catalogue",required=True,type=Path);p.add_argument("--optical-dir",required=True,type=Path)
    p.add_argument("--tess-only",action="store_true",help="Repeat only MAST/TESS; ZTF unchanged.")
    a=p.parse_args()
    cand=json.loads(a.catalogue.read_text())["candidates"]
    if len(cand)>MAX_STARS:raise ValueError("Star cap exceeded")
    r=metadata(a.optical_dir,cand,tess_only=a.tess_only)
    print("metadata",len(r),sum(x["curl_exit"]==0 for x in r),sum(x["saved_bytes"] for x in r),flush=True)
    (a.optical_dir/"archive-log.json").write_text(json.dumps(r,indent=2)+"\n")
    q=products(a.optical_dir,cand)
    print("products",len(q),sum(x["curl_exit"]==0 for x in q),sum(x["saved_bytes"] for x in q),flush=True)
    (a.optical_dir/"archive-log.json").write_text(json.dumps(r+q,indent=2)+"\n")

