"""V2: bounded synthetic archive-request selection; no network or real data."""
import itertools
import json
import time
import numpy as np

N_ALIAS = 8
BUDGET = 12  # synthetic MB, not measured archive prices
MAX_REQUESTS = 6
CONFIDENCE = .90
METHODS = ('random', 'chronological', 'deepest', 'gain', 'gain_per_mb')


def normalize(p):
    return p / p.sum()


def entropy(p):
    return -np.sum(p * np.log(np.maximum(p, 1e-300)), axis=-1)


def likelihood(t, sensitivity, coverage, periods, duration, jitter=0.):
    """Rows are period aliases and neither; columns are exposure probabilities.

    Sensitivity = probability of detecting a fully sampled dip; coverage =
    probability usable footprint. Neither is an illustrative irregular-dip model.
    """
    phase = t[None, :] / (periods[:, None] * (1 + jitter))
    distance = np.abs(phase - np.round(phase)) * periods[:, None]
    inside = (distance < duration / 2).astype(float)
    inside = np.vstack([inside, np.full(len(t), .06)])
    return .015 + (.96 - .015) * inside * sensitivity * coverage


def outcomes(p):
    """P(binary outcomes | H), independent exposures conditional on H."""
    bits = np.array(list(itertools.product((0, 1), repeat=p.shape[1])))
    return np.prod(np.where(bits[None, :, :] == 1, p[:, None, :],
                            1-p[:, None, :]), axis=2)


def information(prior, L):
    mixture = prior @ L
    return float(entropy(mixture) - prior @ entropy(L))


def update(prior, L, observed):
    return normalize(prior * L[:, observed])


def case(rng, stress):
    # Two discovery dips at t=0 and t=gap, hence period gap/k.
    gap = rng.uniform(80, 180)
    periods = gap / np.arange(1, N_ALIAS+1)
    duration = rng.uniform(.6, 1.5)
    prior = np.r_[np.full(N_ALIAS, .8/N_ALIAS), .2]
    truth = rng.choice(len(prior), p=prior)
    # Shared timing error in stress case: nominal likelihood ignores it.
    jitter = rng.normal(0, .0006) if stress else 0.
    # Cheap whole light curve is common to every policy; no epoch-by-epoch cost.
    t = rng.uniform(-700, 700, 35)
    p = likelihood(t, .85, 1., periods, duration)
    actual = likelihood(t, .85, 1., periods, duration, jitter)
    observed = rng.random(len(t)) < actual[truth]
    prior = normalize(prior * np.prod(np.where(observed, p, 1-p), axis=1))
    requests = []
    for idx in range(70):
        k = rng.integers(1, 4)  # an indivisible request can return 1–3 epochs
        t0 = rng.uniform(-700, 700)
        t = t0 + rng.uniform(0, 3, k)
        sensitivity = rng.uniform(.35, .98)
        wide = rng.random() < .25
        cost = int(rng.integers(1, 5) + (3 if wide else 0))
        coverage = rng.uniform(.45, 1.) if wide else rng.uniform(.75, 1.)
        if rng.random() < .12:
            continue  # metadata establishes no useful coverage: no request
        p = likelihood(t, sensitivity, coverage, periods, duration)
        actual = likelihood(t, sensitivity, coverage, periods, duration, jitter)
        bits = (rng.random(k) < actual[truth]).astype(int)
        obs = int(bits @ (2**np.arange(k-1, -1, -1)))
        requests.append((cost, t0, sensitivity, outcomes(p), obs, rng.random()))
    return prior, truth, requests


def select(prior, requests, method, budget=BUDGET, cap=MAX_REQUESTS):
    p = prior.copy()
    remaining = set(range(len(requests)))
    spent = used = 0
    while used < cap and p.max() < CONFIDENCE:
        feasible = [i for i in sorted(remaining) if spent + requests[i][0] <= budget]
        if not feasible:
            break
        if method == 'random':
            i = min(feasible, key=lambda i: requests[i][5])
        elif method == 'chronological':
            i = min(feasible, key=lambda i: requests[i][1])
        elif method == 'deepest':
            i = max(feasible, key=lambda i: requests[i][2])
        else:
            def score(i):
                gain = information(p, requests[i][3])
                return gain / requests[i][0] if method == 'gain_per_mb' else gain
            i = max(feasible, key=score)
        cost, _, _, L, obs, _ = requests[i]
        p = update(p, L, obs)
        remaining.remove(i)
        spent += cost
        used += 1
    assert spent <= budget and used <= cap
    return p, spent, used


def metrics(p, truth, spent, used):
    order = np.argsort(-p)
    # smallest descending posterior set reaching 90%, including crossing member
    credible = order[:np.searchsorted(np.cumsum(p[order]), .9)+1]
    confident = p.max() >= CONFIDENCE
    return [int(confident and p.argmax() == truth), int(confident and p.argmax() != truth),
            int(not confident), int(truth in credible), spent, used, float(entropy(p)),
            -float(np.log(max(p[truth], 1e-300)))]


def benchmark(n=300, seed=291229, stress=False):
    rng = np.random.default_rng(seed)
    results = {m: [] for m in ('cheap_only',)+METHODS}
    for _ in range(n):
        prior, truth, requests = case(rng, stress)
        results['cheap_only'].append(metrics(prior, truth, 0, 0))
        for method in METHODS:
            p, spent, used = select(prior, requests, method)
            results[method].append(metrics(p, truth, spent, used))
    return {m: np.mean(v, axis=0).round(4).tolist() for m,v in results.items()}


def self_test():
    p = np.array([.5, .5])
    L = outcomes(np.array([[.1, .2], [.9, .8]]))
    np.testing.assert_allclose(L.sum(axis=1), 1)
    np.testing.assert_allclose(information(p, np.ones((2,1))), 0, atol=1e-12)
    np.testing.assert_allclose(information(p, np.eye(2)), np.log(2))
    np.testing.assert_allclose(update(p, np.eye(2), 1), [0,1])
    for m in METHODS:
        post, spent, used = select(p, [(13,0.,1.,np.eye(2),1,0.)], m)
        np.testing.assert_allclose(post, p)
        assert spent == used == 0


if __name__ == '__main__':
    start = time.perf_counter()
    self_test()
    print(json.dumps({'columns': ['correct_confident','wrong_confident','abstain',
        'coverage90','mean_mb','mean_requests','entropy_nats','log_loss'],
        'nominal': benchmark(), 'stress_shared_period_error': benchmark(stress=True)}, indent=2))
    print(f'elapsed {time.perf_counter()-start:.3f} s')
