"""V3/V4 offline analytic screens, not a survey recovery simulation."""
import numpy as np

AU = 149597870.7
ARCSEC = 206264.806247
COUNTS = np.array([.3, 1.4, 5.8, 38., 110., 240.]) * 1e6 / (1.96 * 3600**2)
MAGS = np.array([15.,17.,19.,21.,23.,25.])


def shadow(diameter, density, speed, seconds=66., days=72., cadence=726.):
    """Expected geometrical point-star intersections in live exposure capsules.

    Homogeneous density, constant angular speed (arcsec/hour), no overlap
    accounting: counts exposure-crossing pairs, not unique stars.
    """
    radius = diameter / (2 * 42 * AU) * ARCSEC
    n = int(days * 86400 / cadence)
    length = speed * seconds / 3600
    mean = n * density * (2 * radius * length + np.pi * radius**2)
    max_depth = min(1., 2 * radius / length)
    return mean, max_depth


def shadow_draw(diameter, speed, seconds, n=10000, seed=73):
    """Ideal known-track independent noise; omit caps in SNR MC, no own light."""
    rng = np.random.default_rng(seed)
    r = diameter / (2 * 42 * AU) * ARCSEC
    length = speed * seconds / 3600
    live = int(72 * 86400 / 726) * length
    lam = COUNTS[-1] * 2 * r * live
    k = rng.poisson(lam, n)
    group = np.repeat(np.arange(n), k)
    z = rng.uniform(0, COUNTS[-1], len(group))
    mag = np.interp(np.log(np.maximum(z,1e-15)), np.log(COUNTS), MAGS)
    low = z < COUNTS[0]
    mag[low] = np.maximum(12, 15+np.log10(z[low]/COUNTS[0])/.33)
    # Penny-like noise law from sim.rs, anchor per 66 s, background scales in time.
    anchor = 66 * 10**(.4*(27.615-21.15))
    background = ((.01*anchor)**2-anchor)*seconds/66
    flux = seconds*10**(.4*(27.615-mag))
    sigma = np.sqrt(flux+background+(.001*flux)**2)/flux
    depth = np.minimum(1., 2*r*np.sqrt(1-rng.uniform(-1,1,len(group))**2)/length)
    snr = depth/sigma
    total = np.sqrt(np.bincount(group, weights=snr**2, minlength=n))
    return lam, np.mean(k==0), np.mean(total>=5), np.median(total), np.quantile(total,.9)


def lens_width(mass, pi_rel, cut):
    """Exact annulus radii where point-lens centroid displacement >= cut (mas)."""
    theta = np.sqrt(8.144*mass*pi_rel)
    peak = theta/(2*np.sqrt(2))
    if cut >= peak:
        return theta, peak, 0., 0.
    c = cut/theta
    hi = (1+np.sqrt(1-8*c*c))/(2*c)
    lo = 2/hi  # stable root product
    return theta, peak, theta*lo, theta*hi


def lens_projection(mass, distance, sigma, n=400, seed=84):
    """Ideal 48 random scans, 5y, straight track, nuisance projection.

    Each star is drawn uniformly across the strip defined by a raw >=sigma
    deflection at closest approach (outer radius). No lens population model.
    """
    rng = np.random.default_rng(seed)
    theta, peak, _, outer = lens_width(mass,1000/distance,sigma)
    if outer == 0:
        return 0., 0., 0.
    scores=[]; raw=[]
    for _ in range(n):
        t = rng.uniform(-2.5,2.5,48)
        a = rng.uniform(0,2*np.pi,48)
        x,y = np.cos(a),np.sin(a)
        X = np.column_stack([x,y,t*x,t*y,np.cos(2*np.pi*t)*x+np.sin(2*np.pi*t)*y])
        t0=rng.uniform(-2.5,2.5)
        u=np.column_stack([500*(t-t0),np.full(48,rng.uniform(-outer,outer))])/theta
        shift=theta*u/(np.sum(u*u,axis=1)[:,None]+2)
        z=np.sum(shift*np.column_stack([x,y]),axis=1)/sigma
        resid=z-X@np.linalg.lstsq(X,z,rcond=None)[0]
        scores.append(np.linalg.norm(resid));raw.append(np.linalg.norm(z))
    return np.median(raw), np.median(scores), np.mean(np.array(scores)>=5)


if __name__=='__main__':
    print('density',COUNTS[-1], 'magnitude cut densities',COUNTS)
    for diameter in [20,30,50,100,200]:
        for sec in [55,66]:
            print('shadow',diameter,sec,'caps/depth',shadow(diameter,COUNTS[-1],.8,sec), 'ideal',shadow_draw(diameter,.8,sec))
    for speed in [.25,.8,3.]:
        print('50 km speed/density',speed,shadow(50,COUNTS[-1],speed),shadow(50,.25,speed))
    for mass in [.0009546,1.,10.]:
        for sigma in [.5,2.,10.]:
            print('lens',mass,sigma,lens_width(mass,10,sigma),lens_projection(mass,100,sigma))
    assert shadow(50,0,.8)[0]==0
    assert lens_width(.0009546,10,.5)[3]==0
