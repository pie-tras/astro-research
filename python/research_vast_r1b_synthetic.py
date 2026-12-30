"""Bounded R1b-cat synthetic code/recovery check; never a discovery benchmark."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import binom

def gls(y,g,C, nuisance=None):
    """Independent-column whitened least squares; signed template amplitude."""
    y,g,C=np.asarray(y,float),np.asarray(g,float),np.asarray(C,float)
    if len(y)<3 or y.shape!=g.shape or C.shape!=(len(y),len(y)) or not all(np.isfinite(x).all() for x in (y,g,C)):
        raise ValueError("Invalid observations")
    Z=np.ones((len(y),1)) if nuisance is None else np.column_stack([np.ones(len(y)),nuisance])
    X=np.column_stack([Z,g])
    L=np.linalg.cholesky(C)
    A=np.linalg.solve(L,X); b=np.linalg.solve(L,y)
    if np.linalg.matrix_rank(A)!=A.shape[1] or np.linalg.cond(A)>1e8:
        raise ValueError("Degenerate optical template/nuisance")
    coef=np.linalg.lstsq(A,b,rcond=None)[0]
    se=float(np.sqrt(np.linalg.inv(A.T@A)[-1,-1]))
    return float(coef[-1]),se,float(coef[-1]/se)

def reference(y,g,C,nuisance=None):
    """Projected score from C^-1 solves, independent of whitened design fit."""
    y,g,C=np.asarray(y,float),np.asarray(g,float),np.asarray(C,float)
    Z=np.ones((len(y),1)) if nuisance is None else np.column_stack([np.ones(len(y)),nuisance])
    WZ=np.linalg.solve(C,Z); Wg=np.linalg.solve(C,g); Wy=np.linalg.solve(C,y)
    gproj=g-Z@np.linalg.solve(Z.T@WZ,Z.T@Wg)
    info=float(gproj@np.linalg.solve(C,gproj))
    if info<=1e-12:raise ValueError("Degenerate template")
    se=info**-.5
    amp=float((gproj@Wy)/info)
    return amp,se,amp/se

def support(g):
    """At least two low and two high informative independent visits."""
    span=np.ptp(g)
    return bool(span>=.25 and sum(g<=min(g)+.25*span)>=2 and sum(g>=min(g)+.75*span)>=2)

def conditioned(y,g,C,nuisance=None):
    if not support(g):return None
    try:
        fit=gls(y,g,C,nuisance)
        ref=reference(y,g,C,nuisance)
        np.testing.assert_allclose(fit,ref,rtol=1e-8,atol=1e-9)
        loo=[]
        for j in range(len(y)):
            k=np.arange(len(y))!=j
            n=None if nuisance is None else nuisance[k]
            f=gls(y[k],g[k],C[np.ix_(k,k)],n)
            np.testing.assert_allclose(f,reference(y[k],g[k],C[np.ix_(k,k)],n),rtol=1e-8,atol=1e-9)
            loo.append(f[2])
    except (ValueError,np.linalg.LinAlgError):return None
    t=np.array([fit[2],*loo])
    # Consistency under every leave-one-epoch-out fit; min score calibrated
    # on the development controls rather than a standard normal null.
    score=float(min(abs(t))) if np.all(t>0) or np.all(t<0) else 0.
    return dict(amplitude=fit[0],error=fit[1],t=fit[2],score=score)

def baselines(y,C):
    one=np.ones(len(y)); w=np.linalg.solve(C,one)
    mu=float(w@y/(one@w))
    r=y-mu
    q=float(r@np.linalg.solve(C,r))
    # Generalized constant-model chi-square, conventional modulation index,
    # blind maximum standardized residual (same fixed covariance).
    rv=np.maximum(np.diag(C)-1/(one@w),1e-12)
    return dict(eta=q/(len(y)-1),v=float(abs(np.std(y,ddof=1)/np.mean(y))) if np.mean(y)!=0 else None,
                flare=float(max(abs(r)/np.sqrt(rv))))

def threshold(values,k):
    x=sorted([v for v in values if v is not None],reverse=True)
    if len(x)<=k:return 0.
    if k<=0:return float(x[0])
    # Use strict >; conservative cutoff when tied.
    return float((x[k-1]+x[k])/2)

def mcnemar_power(n,q,delta):
    """Unconditional exact two-sided McNemar power under assumed discordance."""
    if n==0 or q<=0 or not 0<=delta<=q:return 0.
    p=(q+delta)/(2*q); power=0.
    for m in range(1,n+1):
        k=np.arange(m+1)
        sig=2*np.minimum(binom.cdf(k,m,.5),binom.sf(k-1,m,.5))<=.05
        power+=binom.pmf(m,n,q)*binom.pmf(k[sig],m,p).sum()
    return float(power)

def synthetic_beam_check(seed=6102):
    """Conventional photometry on the same synthetic beam-stamp measurements."""
    from scipy.ndimage import gaussian_filter
    from research_vast_cube import beamfit
    rng=np.random.default_rng(seed)
    h={"CDELT1":-.0005,"CDELT2":.0005,"BMAJ":.004,"BMIN":.002,"BPA":35.}
    yy,xx=np.indices((61,61));x,y=30.2,29.5
    pa=np.deg2rad(h["BPA"]); a=np.array([-np.sin(pa),np.cos(pa)]);b=np.array([np.cos(pa),np.sin(pa)])
    k=abs(h["CDELT1"])*np.sqrt(8*np.log(2))
    cov=(h["BMAJ"]/k)**2*np.outer(a,a)+(h["BMIN"]/k)**2*np.outer(b,b)
    d=np.stack([xx-x,yy-y],axis=-1)
    t=np.exp(-.5*np.einsum("...i,ij,...j->...",d,np.linalg.inv(cov),d))
    mask=((xx-x)**2+(yy-y)**2)<=(2*h["BMAJ"]/abs(h["CDELT1"]))**2
    def noise():
        return gaussian_filter(rng.normal(0,1,t.shape),2.)
    def independent_fit(z):
        return float(np.dot(t[mask],z[mask])/np.dot(t[mask],t[mask]))
    blanks=[independent_fit(noise()) for _ in range(100)]
    se=float(np.std(blanks,ddof=1))
    g=np.array([0.,0.,1.,0.,1.,0.,1.,0.,0.,1.,0.]);truth=1.+.2*g
    stamps=[f*t+noise() for f in truth]
    y=np.array([beamfit(h,z,x,y)[0] for z in stamps])
    independent=np.array([independent_fit(z) for z in stamps])
    np.testing.assert_allclose(y,independent,rtol=1e-10,atol=1e-10)
    C=np.eye(len(y))*se**2
    fit=gls(y,g,C);np.testing.assert_allclose(fit,reference(y,g,C),rtol=1e-9,atol=1e-9)
    return dict(n_stamps=len(stamps),n_blank_realizations=len(blanks),estimated_peak_error_mjy=se,
                max_flux_fit_difference_mjy=float(max(abs(y-independent))),injected_amplitude_mjy=.2,
                recovered_amplitude_mjy=fit[0],estimated_amplitude_error_mjy=fit[1])
 
def simulate(seed=6101):
    rng=np.random.default_rng(seed)
    kinds=("null","unrelated_flare","coupled","phase_error","dilution","outlier","flat","collinear")
    rows=[]; max_error=0.
    n=11; K=.02**2*(.6**abs(np.subtract.outer(np.arange(n),np.arange(n))))
    for field in range(10):
        # Common realization shared by all simulated stars in this field.
        gain=rng.multivariate_normal(np.zeros(n),K)
        for kind in kinds:
            for rep in range(10):
                base=float(rng.uniform(2,15)); sigma=rng.uniform(.15,.35,n)
                C=np.diag(sigma**2)+base**2*K
                y=base*(1+gain)+rng.normal(0,sigma)
                g=np.zeros(n);g[rng.choice(n,4,replace=False)]=1
                nuisance=None; A=float(rng.choice([-1,1])*rng.uniform(.25,1.25))
                active=kind in ("coupled","phase_error","dilution")
                if kind=="coupled":y+=A*g
                elif kind=="phase_error":y+=A*np.roll(g,1)
                elif kind=="dilution":g=g*rng.uniform(.35,.8,n);y+=A*g
                elif kind in ("unrelated_flare","outlier"):
                    y[rng.integers(n)]+=rng.choice([-1,1])*rng.uniform(.8,2.5)
                elif kind=="flat":g[:]=.5
                elif kind=="collinear":nuisance=g.copy()
                fit=conditioned(y,g,C,nuisance)
                row=dict(field=field,kind=kind,positive=active,amplitude=A if active else None,
                         **baselines(y,C),optical_only=float(np.std(g,ddof=1)),conditioned=fit["score"] if fit else None)
                if fit:
                    row["fit_amplitude"]=fit["amplitude"];row["fit_error"]=fit["error"]
                    v=reference(y,g,C,nuisance)
                    max_error=max(max_error,max(abs(fit[k]-v[j]) for j,k in enumerate(("amplitude","error","t"))))
                rows.append(row)
    dev=[r for r in rows if r["field"]<5]; test=[r for r in rows if r["field"]>=5]
    devnull=[r for r in dev if not r["positive"]]
    cuts={k:threshold([r[k] for r in devnull],int(.05*len(devnull))) for k in ("conditioned","eta","v","flare","optical_only")}
    summary={}
    for name,t in cuts.items():
        def report(group):
            yes=[r for r in group if r[name] is not None and r[name]>t]
            return dict(n=len(group),flagged=len(yes),abstained=sum(r[name] is None for r in group))
        summary[name]=dict(threshold=t,development_controls=report(devnull),
            heldout_controls=report([r for r in test if not r["positive"]]),
            heldout_positives=report([r for r in test if r["positive"]]),
            heldout_by_kind={k:report([r for r in test if r["kind"]==k]) for k in kinds})
    cov=[]
    for kind in ("coupled","dilution","phase_error"):
        f=[r for r in test if r["kind"]==kind and r["conditioned"] is not None]
        z=np.array([(r["fit_amplitude"]-r["amplitude"])/r["fit_error"] for r in f])
        cov.append(dict(kind=kind,n=len(f),mean_normalized_bias=float(z.mean()),
                        rms_normalized_error=float(np.sqrt(np.mean(z*z))),within_1se=int(sum(abs(z)<=1)),
                        within_196se=int(sum(abs(z)<=1.96))))
    # Paired recovery comparisons per field; no claim of independent trials.
    for k in ("eta","v","flare","optical_only"):
        pos=[r for r in test if r["positive"]]
        def flag(r,key):return r[key] is not None and r[key]>cuts[key]
        summary[k]["paired_conditioned_wins"]=sum(flag(r,"conditioned") and not flag(r,k) for r in pos)
        summary[k]["paired_conditioned_losses"]=sum(flag(r,k) and not flag(r,"conditioned") for r in pos)
    return dict(seed=seed,n=len(rows),fields=10,dev_fields=list(range(5)),heldout_fields=list(range(5,10)),
                independent_gls_max_abs_difference=max_error,summary=summary,amplitude_error_check=cov,
                synthetic_beam_check=synthetic_beam_check(),
                power_upper_bounds=[dict(n=n,max_power_at_q_030=mcnemar_power(n,.3,.3)) for n in (0,10,23,25,29,50)])

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args();a.output.write_text(json.dumps(simulate(),indent=2,allow_nan=False)+"\n")
