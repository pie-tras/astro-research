"""V2 follow-up: shared ephemeris latent states and held-out risk calibration."""
from pathlib import Path
import sys
import numpy as np

try:
    from research_archive_selection import normalize, entropy, outcomes
except ModuleNotFoundError as exc:
    if exc.name != "research_archive_selection":
        raise
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from research_archive_selection import normalize, entropy, outcomes

J = np.linspace(-.0018, .0018, 13)
W = normalize(np.exp(-.5*(J/.0006)**2))
BUDGET, CAP = 12, 6


def probs(t, periods, duration, sensitivity, coverage, offsets):
    actual = (periods[:,None]*(1+offsets[None,:])).ravel()
    phase = t[None,:]/actual[:,None]
    near = abs(phase-np.round(phase))*actual[:,None] < duration/2
    inside = np.vstack([near,np.full(len(t),.06)])
    return .015+.945*inside*sensitivity*coverage


def case(rng, stress):
    periods = rng.uniform(80,180)/np.arange(1,9)
    duration = rng.uniform(.6,1.5)
    truth = rng.choice(9,p=[.1]*8+[.2])
    offset = rng.normal(0,.0006) if stress else 0.
    def sample(t,s,c):
        actual=probs(t,periods,duration,s,c,np.array([offset]))
        return rng.random(len(t))<actual[truth]
    t = rng.uniform(-700,700,35)
    cheap=sample(t,.85,1.)
    def models(t,s,c):
        return [probs(t,periods,duration,s,c,off) for off in (np.array([0.]),J)]
    priors=[normalize(np.r_[np.tile(.1*w,8),.2]*np.prod(np.where(cheap,L,1-L),axis=1))
            for w,L in zip((np.ones(1),W),models(t,.85,1.))]
    ledger=[]
    for _ in range(70):
        k=rng.integers(1,4);t0=rng.uniform(-700,700);t=t0+rng.uniform(0,3,k)
        s=rng.uniform(.35,.98);wide=rng.random()<.25
        cost=int(rng.integers(1,5)+3*wide)
        c=rng.uniform(.45 if wide else .75,1.)
        if rng.random()<.12:continue
        obs=int(sample(t,s,c)@(2**np.arange(k-1,-1,-1)))
        ledger.append((cost,s,obs,[outcomes(L) for L in models(t,s,c)]))
    return priors,truth,ledger


def group(p):
    return np.r_[p[:-1].reshape(8,-1).sum(axis=1),p[-1]]


def gain(p,L):
    weighted=p[:,None]*L
    by=np.vstack([weighted[:-1].reshape(8,-1,L.shape[1]).sum(axis=1),weighted[-1]])
    joint=by.sum(axis=0)
    post=by/np.maximum(joint,1e-300)
    return float(entropy(group(p))-joint@entropy(post.T))


def run(p,ledger,model,policy):
    left=set(range(len(ledger)));spent=0;used=0
    # Fixed budget rather than threshold-dependent retrieval permits risk calibration after selection.
    while used<CAP:
        feasible=[i for i in sorted(left) if spent+ledger[i][0]<=BUDGET]
        if not feasible:break
        i=max(feasible,key=lambda i: ledger[i][1] if policy=='deepest' else gain(p,ledger[i][3][model])/ledger[i][0])
        cost,_,obs,L=ledger[i];p=normalize(p*L[model][:,obs]);spent+=cost;used+=1;left.remove(i)
    return group(p),spent


def ensemble(n,seed,stress):
    rng=np.random.default_rng(seed);out={k:[] for k in ('deepest_fixed','gain_fixed','gain_latent')}
    for _ in range(n):
        priors,truth,ledger=case(rng,stress)
        for k,model,policy in [('deepest_fixed',0,'deepest'),('gain_fixed',0,'gain'),('gain_latent',1,'gain')]:
            p,spent=run(priors[model],ledger,model,policy)
            out[k].append([p.max(),p.argmax()==truth,spent,-np.log(max(p[truth],1e-300)),truth==8])
    return {k:np.array(v) for k,v in out.items()}


def calibrate(a,cap=.02):
    # Smallest threshold on development set with <=cap wrong confident per case.
    for t in np.r_[.90,np.linspace(.901,1,100),1.000001]:
        if np.mean((a[:,0]>=t)&(a[:,1]==0))<=cap:return float(t)


def report(a,t):
    accept=a[:,0]>=t;correct=a[:,1]==1
    return tuple(round(float(x),4) for x in (t,np.mean(accept&correct),np.mean(accept&~correct),np.mean(~accept),a[:,2].mean(),a[:,3].mean(),np.mean(accept[a[:,4]==1]&~correct[a[:,4]==1])))


if __name__=='__main__':
    import time
    start=time.perf_counter()
    assert abs(group(np.r_[np.tile(.1*W,8),.2]).sum()-1)<1e-12
    for stress in (False,True):
        dev=ensemble(200,311,stress);test=ensemble(300,911,stress)
        for k in dev:
            print(stress,k,report(test[k],calibrate(dev[k])))
    print('seconds',time.perf_counter()-start)
