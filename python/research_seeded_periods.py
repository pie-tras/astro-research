"""V5 toy sparse box period search; not a benchmark of Rust BLS/FFA."""
import time
import numpy as np

P = np.linspace(8.,80.,1200)
D = 1.2


def search(t,y,periods):
    if not len(periods):return np.nan,0.
    # Exact discrete fixed-duration box starts at one observed phase.
    ph = t[None,:] % periods[:,None]
    inside = ((ph[:,None,:]-ph[:,:,None]) % periods[:,None,None]) < D
    count = inside.sum(axis=2)
    sums = inside @ y
    n=len(t)
    denom=np.sqrt(np.maximum(count*(1-count/n),1e-20))
    score=(count*y.mean()-sums)/denom
    score[(count<2)|(count>n-2)]=0
    idx=np.unravel_index(score.argmax(),score.shape)
    return periods[idx[0]],float(score[idx])


def seeds(t,y,threshold=3.):
    dips=t[y<np.median(y)-threshold]
    delta=np.abs(dips[:,None]-dips[None,:]);delta=delta[np.triu_indices(len(dips),1)]
    if not len(delta):return P[:0]
    # pair of dim samples within one duration of integer-period separation.
    cycles=delta[:,None]/P
    return P[np.any(np.abs(cycles-np.round(cycles))*P <= D,axis=0)]


def bench(n=60,seed=812):
    rng=np.random.default_rng(seed)
    for depth in [0.,2.,5.]:
        scores=[];tf=ts=0
        for _ in range(n):
            # 72 sparse epochs; inject exact grid period, phase at random.
            t=np.sort(rng.uniform(0,360,72));p=rng.choice(P);phase=rng.uniform(0,p)
            y=rng.normal(size=len(t))-depth*((t-phase)%p<D)
            st=time.perf_counter();full,fs=search(t,y,P);tf+=time.perf_counter()-st
            st=time.perf_counter();grid=seeds(t,y);seeded,ss=search(t,y,grid);ts+=time.perf_counter()-st
            # allow a one-duration accumulated phase drift across the baseline.
            good=lambda q: np.isfinite(q) and abs(1/q-1/p)*np.ptp(t)*p < D
            scores.append([len(grid),good(full),good(seeded),fs>=5,ss>=5,
                           good(full) and fs>=5,good(seeded) and ss>=5,fs,ss])
        print(depth,'mean candidates,correct period full/seed,flags full/seed,correct flags full/seed,scores',np.mean(scores,axis=0),'seconds',tf,ts,flush=True)


if __name__=='__main__':
    assert len(seeds(np.arange(5),np.zeros(5)))==0
    bench()
