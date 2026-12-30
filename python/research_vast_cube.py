"""One-source independent fixed-beam fit on released, compressed DR1 stamps.

Linux libcfitsio (via ctypes), NumPy, pandas, pyarrow. Limited to the verified
unrotated two-dimensional SIN WCS used in this cube; fail closed otherwise.
"""
import argparse
import ctypes as C
import ctypes.util
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

def planes(path):
    lib = C.CDLL(ctypes.util.find_library("cfitsio"))
    ptr=C.c_void_p(); status=C.c_int(); nhdu=C.c_int(); typ=C.c_int()
    def check():
        if status.value: raise RuntimeError(f"CFITSIO error {status.value}")
    lib.ffopen(C.byref(ptr),str(path).encode(),0,C.byref(status)); check()
    try:
        lib.ffthdu(ptr,C.byref(nhdu),C.byref(status)); check()
        for hdu in range(2,nhdu.value+1):
            lib.ffmahd(ptr,hdu,C.byref(typ),C.byref(status)); check()
            n=C.c_int(); more=C.c_int()
            lib.ffghsp(ptr,C.byref(n),C.byref(more),C.byref(status)); check()
            hdr={}
            for k in range(1,n.value+1):
                card=C.create_string_buffer(81)
                lib.ffgrec(ptr,k,card,C.byref(status)); check()
                line=card.value.decode("ascii")
                if line[8:10]=="= ":
                    value=line[10:].strip()
                    hdr[line[:8].strip()]=value.split("'")[1].strip() if value.startswith("'") else value.split("/")[0].strip()
            if hdr.get("ZNAXIS")!="2": raise ValueError("Not a 2D compressed image")
            nx,ny=int(hdr["ZNAXIS1"]),int(hdr["ZNAXIS2"])
            a=np.empty((ny,nx),np.float64); null=C.c_double(float("nan")); anynull=C.c_int()
            lib.ffgpv(ptr,82,C.c_longlong(1),C.c_longlong(nx*ny),C.byref(null),
                      a.ctypes.data_as(C.c_void_p),C.byref(anynull),C.byref(status)); check()
            yield hdr,a*1000
    finally:
        lib.ffclos(ptr,C.byref(status))

def pixel(h,ra,dec):
    if (h["CTYPE1"],h["CTYPE2"],h["BUNIT"])!=("RA---SIN","DEC--SIN","Jy/beam"):
        raise ValueError("Unsupported axes or units")
    for k,v in {"PC1_1":1,"PC2_2":1,"PC1_2":0,"PC2_1":0,"PV2_1":0,"PV2_2":0,"LONPOLE":180}.items():
        if float(h[k])!=v: raise ValueError(f"Unsupported WCS {k}")
    a,d,a0,d0=np.deg2rad([ra,dec,float(h["CRVAL1"]),float(h["CRVAL2"])])
    xi=np.cos(d)*np.sin(a-a0)
    eta=np.sin(d)*np.cos(d0)-np.cos(d)*np.sin(d0)*np.cos(a-a0)
    return (np.rad2deg(xi)/float(h["CDELT1"])+float(h["CRPIX1"])-1,
            np.rad2deg(eta)/float(h["CDELT2"])+float(h["CRPIX2"])-1)

def beamfit(h,a,x,y):
    yy,xx=np.indices(a.shape)
    east=(xx-x)*float(h["CDELT1"]); north=(yy-y)*float(h["CDELT2"])
    major,minor=float(h["BMAJ"]),float(h["BMIN"])
    pa=np.deg2rad(float(h["BPA"]))
    u=east*np.sin(pa)+north*np.cos(pa)
    v=east*np.cos(pa)-north*np.sin(pa)
    t=np.exp(-4*np.log(2)*((u/major)**2+(v/minor)**2))
    mask=(east**2+north**2<=(2*major)**2)&np.isfinite(a)
    if mask.sum()<30: raise ValueError("Insufficient finite samples")
    design=np.column_stack([t[mask],np.ones(mask.sum())])
    amplitude,offset=np.linalg.lstsq(design,a[mask],rcond=None)[0]
    return float(amplitude),float(offset)

def run(root):
    sid=13766065
    cube=root/f"{sid}.fits"
    images=pd.read_csv(root/"VAST_Extragal_DR1_image_df.csv")
    m=pd.read_parquet(root/"VAST_Extragal_DR1_measurement_df.parquet",filters=[("source","=",sid)],
                      columns=["source","image_id","ra","dec","flux_peak","flux_peak_err","local_rms","forced"])
    m=m.merge(images[["image_id","SBID"]],on="image_id",validate="one_to_one").set_index("SBID",verify_integrity=True)
    out=[]
    for h,a in planes(cube):
        sb=int(h["SBID"]); p=m.loc[sb]
        x,y=pixel(h,p.ra,p.dec)
        if not (20<x<a.shape[1]-20 and 20<y<a.shape[0]-20): raise ValueError("Target outside stamp interior")
        amp,offset=beamfit(h,a,x,y)
        # Grid separated by >=3 major beam FWHM; exclude overlapping central
        # aperture. MAD of blank fits is a descriptive correlated-noise estimate,
        # not a guarantee of source-free background or an independent flux error.
        beam=float(h["BMAJ"])/min(abs(float(h["CDELT1"])),abs(float(h["CDELT2"])))
        blanks=[]
        for by in np.arange(2*beam,a.shape[0]-2*beam,3*beam):
            for bx in np.arange(2*beam,a.shape[1]-2*beam,3*beam):
                if np.hypot(bx-x,by-y)>4*beam:
                    blanks.append(beamfit(h,a,bx,by)[0])
        if len(blanks)<8: raise ValueError("Insufficient blank fit positions")
        blank_sigma=float(1.4826*np.median(abs(np.array(blanks)-np.median(blanks))))
        delta=amp-float(p.flux_peak)
        denom=np.hypot(blank_sigma,float(p.flux_peak_err))
        out.append(dict(sbid=sb,forced=bool(p.forced),x=x,y=y,peak_fit_mjy=amp,offset_mjy=offset,
                        released_peak_mjy=float(p.flux_peak),released_error_mjy=float(p.flux_peak_err),
                        n_blank=len(blanks),blank_fit_mad_mjy=blank_sigma,delta_mjy=delta,
                        abs_delta_over_combined_noise=float(abs(delta)/denom)))
    if len({r["sbid"] for r in out})!=len(out): raise ValueError("Duplicate cube SBID")
    missing=sorted(set(map(int,m.index))-set(r["sbid"] for r in out))
    return dict(source=sid,bytes=cube.stat().st_size,sha256=hashlib.file_digest(cube.open("rb"),"sha256").hexdigest(),
                n_planes=len(out),n_forced=sum(r["forced"] for r in out),missing_sbids=missing,planes=out)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();a.output.write_text(json.dumps(run(a.data_dir),indent=2,allow_nan=False)+"\n")
