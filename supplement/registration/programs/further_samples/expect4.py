"""Expected gains for the fourth sample, normalised likelihoods, 20 % wrong periods added; uses only e."""
import json, sys, numpy as np
sys.path.insert(0, '../supplement'); import spinladder as S; import models as M
F = json.load(open('../supplement/frozen.json')); z = np.load('PRIVATE/scratch/spin-steps/fourth.npz'); rng = np.random.default_rng(5); ep = z['e'][(z['e'] > .18)&(z['e'] < .62)]
def draw_peak(q, e):
    p = np.exp(q[:4]); w, W, b, f, g = S.tail(np.array(q[4:])); L = S.spins(p); y = np.full(len(e), np.nan)
    while np.isnan(y).any():
        k = np.where(np.isnan(y))[0]; n = len(k); i = np.clip(np.round((e[k]-S.EG[0])/.01).astype(int), 0, len(S.EG)-1); j = rng.choice(len(S.Z), n, p=S.ZW); l = L[i, j]; m = L[i]@S.ZW; u = rng.random(n); c = rng.random(n) < f; v = np.where(u < g, rng.uniform(S.Y0, S.Y1, n), np.where(c, l+w*rng.standard_t(4, n), m+b+W*rng.normal(size=n))); ok = (v > S.Y0)&(v < S.Y1); y[k[ok]] = v[ok]
    return y
for n in (250, 400, 600):
    for truth in ('peak', 'ladder', 'smooth'):
        r = []
        for _ in range(60):
            e = rng.choice(ep, n); et = np.clip(e+.022*rng.normal(size=n), .15, .65) if truth == 'peak' else e; y = draw_peak(F['peak'], et) if truth == 'peak' else M.draw(truth, np.array(F[truth]), e, rng); w = rng.random(n) < .2; y[w] = rng.uniform(S.Y0, S.Y1, w.sum()); l = {m: S.lnl(m, F[m], e, y).sum() for m in F}; r.append((l['ladder']-l['smooth'], l['peak']-l['smooth']))
        r = np.array(r); print('n %d truth %-6s ladder-smooth %+.0f +- %.0f   peak-smooth %+.0f +- %.0f   peak-ladder %+.0f +- %.0f'%(n, truth, r[:, 0].mean(), r[:, 0].std(), r[:, 1].mean(), r[:, 1].std(), (r[:, 1]-r[:, 0]).mean(), (r[:, 1]-r[:, 0]).std()), flush=True)
