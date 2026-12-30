"""Outcome-blind R1b-cat feasibility: astrometry, observation IDs/times, optics.

No DR1 radio flux, variability, SNR, forced flags, or image pixels are read.
Public metadata/optical retrieval is explicitly separated from offline screening.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
from astropy.utils import iers
from astropy.io import fits
import astropy.units as u

iers.conf.auto_download = False
MID_YEAR = 2024.5
MATCH_ARCSEC = 2.5

def file_info(p):
    with p.open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    return dict(bytes=p.stat().st_size, sha256=sha)

def unit(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    return np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)], axis=-1)

def offset(ra, dec, ra0, dec0):
    chord = np.linalg.norm(unit(ra, dec)-unit(ra0, dec0), axis=-1)
    return np.rad2deg(2*np.arcsin(np.clip(chord/2,0,1)))*3600

def number(line, a, b):
    try:
        return float(line[a-1:b])
    except ValueError:
        return np.nan

def prior_ids(path):
    # Only the historical star identifier and observation date are parsed.
    return {l[:10].strip() for l in path.read_text().splitlines()
            if re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}",l[76:95].strip())
            and "1900-01-01" <= l[76:95] < "2023-06-01"}

def propagate(ra, dec, epoch, pmra, pmdec, year):
    # Gaia pmRA includes cos(dec). Small displacement over <10 years.
    return ((ra + pmra*(year-epoch)/3.6e6/np.cos(np.deg2rad(dec)))%360,
            dec + pmdec*(year-epoch)/3.6e6)

def bjd(mjd, ra, dec):
    t = Time(mjd,format="mjd",scale="utc",location=EarthLocation.from_geocentric(0,0,0,unit=u.m))
    return t.tdb.jd+t.light_travel_time(SkyCoord(ra*u.deg,dec*u.deg),kind="barycentric").to_value(u.day)

def catalogue(radio, root, r1a):
    srsc = root/"stars.dat"
    historical = root/"radio.dat"
    prior = prior_ids(historical)
    stars=[]
    for l in srsc.read_text().splitlines():
        ident=l[:10].strip()
        stars.append(dict(srsc=ident,gaia=l[40:68].strip(),survey=l[150:159].strip(),epoch=l[189:208].strip(),
             ra=number(l,210,225),dec=number(l,233,248),plx=number(l,256,263),eplx=number(l,265,269),
             pmra=number(l,271,279),pmdec=number(l,289,297),multiple=number(l,307,309),prior=ident in prior))
    d=pd.DataFrame(stars)
    good=d[d.prior & (d.multiple==0)&(d.plx>=10)&(d.eplx>0)&(d.plx/d.eplx>=5)&d.pmra.notna()
           &d.pmdec.notna() & d.epoch.isin(["J2016","J2015.5"]) & d.survey.isin(["GaiaDR3","GaiaDR2"])].copy()
    good["epoch_year"]=good.epoch.str[1:].astype(float)
    good["ra_mid"],good["dec_mid"]=propagate(good.ra,good.dec,good.epoch_year,good.pmra,good.pmdec,MID_YEAR)
    # Restrict selection to the source identifier, positions and cadence counts.
    sf=radio/"VAST_Extragal_DR1_source_df.parquet"
    mf=radio/"VAST_Extragal_DR1_measurement_df.parquet"
    imf=radio/"VAST_Extragal_DR1_image_df.csv"
    src=pd.read_parquet(sf,columns=["source","wavg_ra","wavg_dec","n_measurements"])
    tree=cKDTree(unit(src.wavg_ra,src.wavg_dec))
    matches=tree.query_ball_point(unit(good.ra_mid,good.dec_mid),2*np.sin(np.deg2rad(MATCH_ARCSEC/3600)/2))
    seen={x["source"] for x in json.loads(r1a.read_text())["outcomes"]}
    out=[]
    for (_, row), match in zip(good.iterrows(),matches):
        if len(match)!=1: continue
        p=src.iloc[match[0]]
        if p.n_measurements<8: continue
        out.append(dict(srsc=row.srsc,gaia=row.gaia,source=int(p.source),ra_deg=float(row.ra_mid),
                        dec_deg=float(row.dec_mid),separation_arcsec=float(offset(row.ra_mid,row.dec_mid,p.wavg_ra,p.wavg_dec)),
                        radio_epochs=int(p.n_measurements),r1a_seen=int(p.source) in seen,distance_pc=float(1000/row.plx),
                        pmra_masyr=float(row.pmra),pmdec_masyr=float(row.pmdec)))
    # Reject multiple stellar associations; deterministic cap before optical queries.
    counts=pd.Series([r["source"] for r in out]).value_counts()
    out=sorted([r for r in out if counts[r["source"]]==1],key=lambda x:x["srsc"])[:50]
    ids={r["source"] for r in out}|seen
    # Only source/image ID columns are decoded; no radio outcomes are read.
    parts=[]
    for batch in pq.ParquetFile(mf).iter_batches(columns=["source","image_id"],batch_size=262144):
        m=batch.to_pandas()
        parts.append(m[m.source.isin(ids)])
    m=pd.concat(parts,ignore_index=True)
    if m.duplicated(["source","image_id"]).any():
        raise ValueError("Duplicate source/image")
    i=pd.read_csv(imf,usecols=["image_id","name","datetime","jd","duration","SBID"])
    i["field"]=i.name.str.extract(r"(VAST_\d+[+-]\d+)\.SB",expand=False)
    m=m.merge(i,on="image_id",validate="many_to_one")
    r1a_fields=sorted(set(m.loc[m.source.isin(seen),"field"]))
    for r in out:
        g=m[m.source.eq(r["source"])].sort_values("jd")
        if len(g)!=r["radio_epochs"] or g.field.isna().any(): raise ValueError("Incomplete image join")
        start=g.jd.to_numpy()-2400000.5
        end=start+g.duration.to_numpy()/86400
        bounds=bjd(np.column_stack([start,end]),r["ra_deg"],r["dec_deg"])
        r["fields"]=sorted(set(g.field))
        r["epochs"]=[dict(image_id=int(a),sbid=int(b),field=c,mjd_start=float(d),mjd_end=float(e),
                          bjd_start=float(f),bjd_end=float(h)) for a,b,c,d,e,(f,h) in
                     zip(g.image_id,g.SBID,g.field,start,end,bounds)]
    return dict(input_files={p.name:file_info(p) for p in [sf,mf,imf,srsc,historical,root/"ReadMe"]},
            stars=len(stars),historical_ids=len(prior),nearby_quality=len(good),
            match_counts={str(n):sum(len(x)==n for x in matches) for n in sorted(set(map(len,matches)))},
            r1a_fields=r1a_fields,candidates=out)

def position_at(candidate, year):
    return propagate(candidate["ra_deg"],candidate["dec_deg"],MID_YEAR,
                     candidate["pmra_masyr"],candidate["pmdec_masyr"],year)


def mast_search_radius(candidate):
    """Mid-epoch cone including the J2000-to-DR1 proper-motion track + 5 arcsec.

    CAOM positions are not consistently at the observation date. The metadata
    time filter is 2023–2025; include endpoint years bracketing that interval.
    Return degrees; this wider cone retrieves candidates, not associations.
    """
    ra,dec=candidate["ra_deg"],candidate["dec_deg"]
    radius=max(float(offset(*position_at(candidate,year),ra,dec))
               for year in (2000.,2015.5,2016.,2023.,2026.))
    return (radius+5.)/3600


def canonical_tic(value):
    """Reject non-TIC target names; normalize zero-padded TIC identifiers."""
    m=re.fullmatch(r"(?:TIC\s*)?([0-9]+)",str(value).strip(),re.I)
    return str(int(m.group(1))) if m and int(m.group(1))>0 else None


def tess_association(product,candidate):
    """Candidate match to documented plausible CAOM coordinate conventions.

    Position evidence is not a Gaia-to-TIC cross-ID. Require a unique TIC
    across matched products and confirm the same TICID in the FITS header.
    Allow J2000 (TIC), Gaia J2015.5/J2016, and product observation midpoint;
    do not match arbitrary positions along an inflated proper-motion cone.
    """
    if product.get("provenance_name") not in ("SPOC","TESS-SPOC"):return None
    if not str(product.get("dataURL","")).startswith("mast:") or not str(product["dataURL"]).endswith("_lc.fits"):return None
    tic=canonical_tic(product.get("target_name"))
    if tic is None:return None
    try:
        ra,dec,tmin,tmax=map(float,(product["s_ra"],product["s_dec"],product["t_min"],product["t_max"]))
        if not np.isfinite([ra,dec,tmin,tmax]).all() or not 0<=ra<360 or not -90<=dec<=90 or tmin>tmax:return None
        year=float(Time((tmin+tmax)/2,format="mjd").jyear)
        distances={label:float(offset(ra,dec,*position_at(candidate,epoch))) for label,epoch in
                   (("J2000",2000.),("J2015.5",2015.5),("J2016",2016.),("observation_midpoint",year))}
    except (ValueError,TypeError,KeyError):return None
    nearest=min(distances,key=distances.get)
    if distances[nearest]>MATCH_ARCSEC:return None
    return dict(tic=tic,closest_epoch=nearest,separation_arcsec=distances[nearest],
                epoch_separations_arcsec=distances)


def valid_tess(product,candidate):
    return tess_association(product,candidate) is not None

def overlapping_products(meta,candidate):
    """One verified-position SPOC product per sector, by provenance/cadence.
    Metadata intervals are only a 0.02-day padded candidate screen, not coverage.
    """
    if meta.get("status")!="COMPLETE": return [],"incomplete metadata"
    if meta.get("paging",{}).get("pagesFiltered",1)>1:return [],"truncated metadata"
    products=[]
    for p in meta["data"]:
        match=tess_association(p,candidate)
        if match is not None:products.append(dict(p,association=match))
    if len({p["association"]["tic"] for p in products})>1:return [],"multiple TIC IDs"
    chosen=[]
    for sector in sorted(set(p["sequence_number"] for p in products)):
        g=[p for p in products if p["sequence_number"]==sector]
        p=min(g,key=lambda p:(p["provenance_name"]!="SPOC",p["t_exptime"],p["obsid"]))
        if any(p["t_min"]-.02<=e["mjd_end"] and p["t_max"]+.02>=e["mjd_start"] for e in candidate["epochs"]):
            chosen.append(p)
    return chosen,None

def intervals_state(time, flux, error, good, cadence, lo, hi, baseline, scatter):
    """Exposure overlap using good flagged TESS cadence intervals in BJD_TDB.

    Bright state: >=2% and >=5 measurement errors and >=3 robust optical scatter.
    Quiescent: <=1% or <=2 errors/one scatter from baseline, capped at 2%.
    Require >=80% exposure in classified cadences; g is observed bright fraction.
    """
    left=time-cadence/2; right=time+cadence/2
    # Barycentric cadence centers can have slight overlaps; partition at
    # midpoints so neither good nor classified coverage is double counted.
    mid=(time[1:]+time[:-1])/2
    left[1:]=np.maximum(left[1:],mid)
    right[:-1]=np.minimum(right[:-1],mid)
    overlap=np.maximum(0,np.minimum(right,hi)-np.maximum(left,lo))
    delta=flux/baseline-1
    err=error/baseline
    on=good & (delta>=np.maximum.reduce([np.full_like(delta,.02),5*err,np.full_like(delta,3*scatter)]))
    off=good & (np.abs(delta)<=np.minimum(.02,np.maximum.reduce([np.full_like(delta,.01),2*err,np.full_like(delta,scatter)]))) & ~on
    cover=min(1.,float(np.sum(overlap[good])/(hi-lo)))
    classified=min(1.,float(np.sum(overlap[on|off])/(hi-lo)))
    if classified<.8:return dict(good_coverage=cover,classified_coverage=classified,g=None,state="unknown")
    g=float(np.sum(overlap[on])/np.sum(overlap[on|off]))
    return dict(good_coverage=cover,classified_coverage=classified,g=g,state="on" if g>=.8 else "off" if g<=.2 else "mixed")

def tess_screen(path, product, candidate):
    if tess_association(product,candidate) is None:raise ValueError("No positional TIC association")
    with fits.open(path) as h:
        hdr=h[0].header; tab=h[1].data; th=h[1].header
        if canonical_tic(hdr.get("TICID")) is None or canonical_tic(hdr.get("TICID"))!=canonical_tic(product["target_name"]):raise ValueError("TIC ID mismatch")
        if str(th.get("TIMESYS","")).upper()!="TDB" or str(th.get("TIMEUNIT","")).lower() not in ("d","day"):
            raise ValueError("Unsupported time system")
        crowd=th.get("CROWDSAP",hdr.get("CROWDSAP"))
        if crowd is None or not np.isfinite(crowd) or crowd<.8:raise ValueError("CROWDSAP missing or <0.8")
        time=np.asarray(tab["TIME"],float)+float(th["BJDREFI"])+float(th.get("BJDREFF",0))
        flux=np.asarray(tab["PDCSAP_FLUX"],float);error=np.asarray(tab["PDCSAP_FLUX_ERR"],float)
        quality=np.asarray(tab["QUALITY"])
        cadence=float(th.get("TIMEDEL",hdr.get("TIMEDEL",np.nan)))
        if not 0<cadence<=.02:raise ValueError("Invalid time cadence")
        # Sorted non-overlapping good cadence windows. Reject duplicate time stamps.
        validtime=np.isfinite(time)
        time,flux,error,quality=[x[validtime] for x in (time,flux,error,quality)]
        ix=np.argsort(time);time,flux,error,quality=[x[ix] for x in (time,flux,error,quality)]
        if np.any(np.diff(time)<cadence*.95):raise ValueError("Overlapping/duplicate cadences")
        good=(quality==0)&np.isfinite(flux)&np.isfinite(error)&(flux>0)&(error>0)
        if good.sum()<100:raise ValueError("Too few good optical points")
        baseline=float(np.median(flux[good]));scatter=float(1.4826*np.median(abs(flux[good]/baseline-1)))
        epochs={}
        for e in candidate["epochs"]:
            if time[0]-cadence/2>e["bjd_end"] or time[-1]+cadence/2<e["bjd_start"]:continue
            state=intervals_state(time,flux,error,good,cadence,e["bjd_start"],e["bjd_end"],baseline,scatter)
            # Nominal cadence timestamps can overlap even when every cadence
            # is flagged; record quality counts independently of good coverage.
            nominal=(time+cadence/2>e["bjd_start"])&(time-cadence/2<e["bjd_end"])
            flags,counts=np.unique(quality[nominal],return_counts=True)
            state.update(n_nominal_cadences=int(nominal.sum()),
                         n_quality_zero_cadences=int(np.sum(nominal&(quality==0))),
                         nominal_quality_counts={str(int(q)):int(n) for q,n in zip(flags,counts)})
            epochs[str(e["image_id"])]=state
        return dict(tic=canonical_tic(product["target_name"]),association=tess_association(product,candidate),sector=int(product["sequence_number"]),obsid=int(product["obsid"]),
                    crowd=float(crowd),cadence_sec=cadence*86400,n_good=int(good.sum()),scatter_fraction=scatter,epochs=epochs)

def ztf_screen(path,candidate):
    d=pd.read_csv(path)
    if not {"mjd","mag","magerr","catflags","ra","dec","oid","expid","filtercode"}.issubset(d.columns):
        raise ValueError("Not a ZTF CSV")
    if not len(d):return dict(rows=0,matched_good=0,n_within_hour=0,n_within_day=0,n_images_overlap=0)
    # Validate association per point at observation epoch; no merging bands,
    # no interpolation into optical states; ZTF is a timing-only diagnostic.
    year=Time(d.mjd.to_numpy(),format="mjd").jyear
    ra,dec=propagate(candidate["ra_deg"],candidate["dec_deg"],MID_YEAR,candidate["pmra_masyr"],candidate["pmdec_masyr"],year)
    match=offset(d.ra,d.dec,ra,dec)<=1.5
    g=d[match & (d.catflags==0)&np.isfinite(d.mag)&np.isfinite(d.magerr)&(d.magerr>0)&np.isfinite(d.mjd)].drop_duplicates("expid")
    near=[];inside=0
    for e in candidate["epochs"]:
        if g.empty:continue
        # mjd is archive observation time; use UTC, count timestamp inside,
        # not a confirmed full integration optical state.
        start,end=e["mjd_start"],e["mjd_end"]
        dist=np.maximum(np.maximum(start-g.mjd.to_numpy(),g.mjd.to_numpy()-end),0)
        near.append(float(dist.min()))
        inside+=int(dist.min()==0)
    return dict(rows=len(d),matched_good=len(g),oids=int(g.oid.nunique()),n_within_hour=sum(x<=1/24 for x in near),
                n_within_day=sum(x<=1 for x in near),n_images_overlap=inside)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--radio-dir",required=True,type=Path);p.add_argument("--optical-dir",required=True,type=Path)
    p.add_argument("--r1a-results",required=True,type=Path);p.add_argument("--output",required=True,type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(catalogue(a.radio_dir,a.optical_dir,a.r1a_results),indent=2,allow_nan=False)+"\n")

