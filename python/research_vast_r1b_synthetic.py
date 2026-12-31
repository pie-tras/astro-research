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

def loo_gls(y,g,C,nuisance=None):
    """Batched whitened GLS for all one-visit omissions; same design as gls()."""
    n=len(y)
    keep=np.array([np.arange(n)[np.arange(n)!=j] for j in range(n)])
    Z=np.ones((n,1)) if nuisance is None else np.column_stack([np.ones(n),nuisance])
    X=np.column_stack([Z,g])[keep]
    L=np.linalg.cholesky(C[keep[:,:,None],keep[:,None,:]])
    A=np.linalg.solve(L,X)
    b=np.linalg.solve(L,y[keep][...,None])
    if np.any(np.linalg.matrix_rank(A)!=A.shape[-1]) or np.any(np.linalg.cond(A)>1e8):
        raise ValueError("Degenerate leave-one-out template/nuisance")
    At=A.swapaxes(-1,-2);normal=At@A
    coef=np.linalg.solve(normal,At@b)[:,-1,0]
    se=np.sqrt(np.linalg.inv(normal)[:,-1,-1])
    return np.column_stack([coef,se,coef/se])


def conditioned(y,g,C,nuisance=None,verify_reference=True):
    if not support(g):return None
    try:
        fit=gls(y,g,C,nuisance)
        loo=loo_gls(y,g,C,nuisance)
        if verify_reference:
            np.testing.assert_allclose(fit,reference(y,g,C,nuisance),rtol=1e-8,atol=1e-9)
            for j in range(len(y)):
                k=np.arange(len(y))!=j
                n=None if nuisance is None else nuisance[k]
                np.testing.assert_allclose(loo[j],reference(y[k],g[k],C[np.ix_(k,k)],n),rtol=1e-8,atol=1e-9)
    except (ValueError,np.linalg.LinAlgError):return None
    t=np.array([fit[2],*loo[:,2]])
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
    if not x:return None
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
 
METHODS=("conditioned","eta","v","flare","optical_only")

def calibration(rows,name,alpha=.05):
    values=[r[name] for r in rows if r[name] is not None]
    k=int(alpha*len(values))
    return dict(threshold=threshold(values,k),n_evaluated=len(values),target_flag_count=k)

def flagged(row,name,t):
    return t is not None and row[name] is not None and row[name]>t

def flag_report(rows,name,t):
    n=len(rows);hits=sum(flagged(r,name,t) for r in rows)
    evaluated=sum(r[name] is not None for r in rows)
    return dict(n=n,flagged=hits,abstained=n-evaluated,evaluated=evaluated,
                rate_overall=hits/n if n else None,
                rate_evaluated=hits/evaluated if evaluated else None)

def summarize(dev,test):
    null=[r for r in dev if not r["positive"]]
    controls=[r for r in test if not r["positive"]]
    positives=[r for r in test if r["positive"]]
    kinds=sorted(set(r["kind"] for r in test))
    summary={}
    for name in METHODS:
        cal=calibration(null,name);t=cal["threshold"]
        summary[name]=dict(**cal,development_controls=flag_report(null,name,t),
            heldout_controls=flag_report(controls,name,t),heldout_positives=flag_report(positives,name,t),
            heldout_by_kind={k:flag_report([r for r in test if r["kind"]==k],name,t) for k in kinds})
    for k in METHODS[1:]:
        t=summary[k]["threshold"];ct=summary["conditioned"]["threshold"]
        summary[k]["paired_conditioned_wins"]=sum(flagged(r,"conditioned",ct) and not flagged(r,k,t) for r in positives)
        summary[k]["paired_conditioned_losses"]=sum(flagged(r,k,t) and not flagged(r,"conditioned",ct) for r in positives)
    return summary

def simulate(seed=6101,verify_reference=True,include_extras=True):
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
                    j=rng.integers(n); sign=rng.choice([-1,1]); spike=rng.uniform(.8,2.5)
                    # Positive-only physical flare vs signed single-visit artifact.
                    y[j]+=(1 if kind=="unrelated_flare" else sign)*spike
                elif kind=="flat":g[:]=.5
                elif kind=="collinear":nuisance=g.copy()
                fit=conditioned(y,g,C,nuisance,verify_reference=verify_reference)
                row=dict(field=field,kind=kind,positive=active,amplitude=A if active else None,
                         **baselines(y,C),optical_only=float(np.std(g,ddof=1)),conditioned=fit["score"] if fit else None)
                if fit:
                    row["fit_amplitude"]=fit["amplitude"];row["fit_error"]=fit["error"]
                    if verify_reference:
                        v=reference(y,g,C,nuisance)
                        max_error=max(max_error,max(abs(fit[k]-v[j]) for j,k in enumerate(("amplitude","error","t"))))
                rows.append(row)
    dev=[r for r in rows if r["field"]<5]; test=[r for r in rows if r["field"]>=5]
    summary=summarize(dev,test)
    # Additional diagnostics: identical evaluated support for all methods,
    # and pure quiet null calibration separately from the mixed no-coupling
    # controls (40% of which contain deliberately injected radio spikes).
    common_support=summarize([r for r in dev if r["conditioned"] is not None],
                             [r for r in test if r["conditioned"] is not None])
    quiet_dev=[r for r in dev if r["kind"]=="null"]
    quiet_control=[r for r in test if r["kind"]=="null"]
    pure={}
    for name in METHODS:
        cal=calibration(quiet_dev,name);t=cal["threshold"]
        pure[name]=dict(**cal,development_quiet=flag_report(quiet_dev,name,t),
                        heldout_quiet=flag_report(quiet_control,name,t),
                        heldout_mixed_controls=flag_report([r for r in test if not r["positive"]],name,t),
                        heldout_positives=flag_report([r for r in test if r["positive"]],name,t))
    cov=[]
    for kind in ("coupled","dilution","phase_error"):
        f=[r for r in test if r["kind"]==kind and r["conditioned"] is not None]
        z=np.array([(r["fit_amplitude"]-r["amplitude"])/r["fit_error"] for r in f])
        cov.append(dict(kind=kind,n=len(f),mean_normalized_bias=float(z.mean()),
                        rms_normalized_error=float(np.sqrt(np.mean(z*z))),within_1se=int(sum(abs(z)<=1)),
                        within_196se=int(sum(abs(z)<=1.96))))
    result=dict(seed=seed,n=len(rows),fields=10,dev_fields=list(range(5)),heldout_fields=list(range(5,10)),
                independent_gls_max_abs_difference=max_error if verify_reference else None,
                summary=summary,common_evaluated_support=common_support,pure_quiet_calibration=pure,
                amplitude_error_check=cov)
    if include_extras:
        result.update(synthetic_beam_check=synthetic_beam_check(),
                      power_upper_bounds=[dict(n=n,max_power_at_q_030=mcnemar_power(n,.3,.3)) for n in (0,10,23,25,29,50)])
    return result

def describe(values):
    v=np.array(values,dtype=float)
    return dict(mean=float(v.mean()),sd=float(v.std(ddof=1)),se=float(v.std(ddof=1)/np.sqrt(len(v))),
                min=float(v.min()),max=float(v.max()))

def seed_study(primary):
    # Fixed seed range chosen before inspection; each seed re-calibrates on
    # its own 5 development fields. No heldout threshold tuning. The primary
    # seed has independent parity checks; subsequent seeds use the same
    # GLS/batched-LOO estimator without duplicating those costly comparisons.
    rows=[]
    for seed in range(6101,6131):
        r=primary if seed==6101 else simulate(seed,verify_reference=False,include_extras=False)
        row=dict(seed=seed,methods={})
        for name in METHODS:
            q=r["summary"][name];e=r["common_evaluated_support"][name]
            row["methods"][name]=dict(heldout_control_flags=q["heldout_controls"]["flagged"],
                heldout_control_rate_overall=q["heldout_controls"]["rate_overall"],
                heldout_control_rate_evaluated=q["heldout_controls"]["rate_evaluated"],
                heldout_positive_flags=q["heldout_positives"]["flagged"],
                common_control_flags=e["heldout_controls"]["flagged"],
                common_control_rate=e["heldout_controls"]["rate_overall"],
                common_positive_flags=e["heldout_positives"]["flagged"])
        rows.append(row)
    summary={name:{key:describe([r["methods"][name][key] for r in rows])
                   for key in rows[0]["methods"][name]} for name in METHODS}
    paired=describe([r["methods"]["conditioned"]["common_control_flags"]-
                     r["methods"]["eta"]["common_control_flags"] for r in rows])
    return dict(n_seeds=len(rows),seeds=rows,summary=summary,paired_common_control_flag_difference_vs_eta=paired)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args()
    result=simulate()
    result["seed_study"]=seed_study(result)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")

