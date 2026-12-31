"""Expected scores of the fifth sample: artificial stars with the e, e errors of the pool, drawn from each frozen description; 20 % replaced by random ratios (wrong periods)."""
import json, sys, numpy as np
sys.path.insert(0, '../supplement'); import spinladder as S, branches as B
from fifth_test import score, extra, P
z = np.load(P+'fifth.npz'); F = json.load(open('../supplement/branches.json')); rng = np.random.default_rng(0); G = np.linspace(S.Y0, S.Y1, 400)
for n in (120, 250):
    for truth in ('branches', 'constant', 'smooth'):
        r = []
        for _ in range(60):
            i = rng.choice(len(z['e']), n, replace=False); x = extra(z['ee'][i]); e0 = np.clip(z['e'][i]+x*rng.normal(size=n), .12, .66); y = np.empty(n)
            for j in range(n): p = B.dens(truth, F[truth+' both']['q'], np.full(400, e0[j]), G); y[j] = rng.choice(G, p=p/p.sum())
            k = rng.random(n) < .2; y[k] = rng.uniform(S.Y0+.01, S.Y1-.01, k.sum()); s = score(z['e'][i], y, x); r.append([s['branches', 'smooth'][0], s['branches', 'constant'][0]])
        r = np.array(r); print('n %d, truth %-9s branches-smooth %+.1f +- %.1f   branches-constant %+.1f +- %.1f'%(n, truth, r[:, 0].mean(), r[:, 0].std(), r[:, 1].mean(), r[:, 1].std()), flush=True)
