"""Expected gain of the frozen ladder and of the frozen friction peak over the frozen smooth curve, before the third sample is opened. Uses only e, never R."""
import json, numpy as np, models as M, theory_pop as T
S = 'PRIVATE/scratch/spin-steps/'; P = json.load(open('../data/frozen_params.json'))['both']; TH = np.array(json.load(open('../data/frozen_theory.json'))['below']['q']); ql, qs = np.array(P['ladder']), np.array(P['smooth'])
g = lambda e, y: (np.log(M.dens_ladder(ql, e, y)/M.dens_smooth(qs, e, y)), np.log(T.dens(TH, e, y, 'lag', 'below')/M.dens_smooth(qs, e, y)))
A, B = np.load(S+'A.npz', allow_pickle=True), np.load(S+'B.npz', allow_pickle=True); pool = np.load(S+'pool.npz', allow_pickle=True); rng = np.random.default_rng(11)
def run(nm, e0, n, noise, extra):
    """noise: sigma of the catalogue e; extra: added share of wrong periods (flat)"""
    out = {}
    for truth in ('ladder', 'smooth'):
        r = []
        for _ in range(300):
            e = rng.choice(e0, n) if n else e0; y = M.draw(truth, ql if truth == 'ladder' else qs, e, rng); w = rng.random(len(e)) < extra; y[w] = rng.uniform(M.Y0, M.Y1, w.sum()); eo = np.clip(e+noise*rng.normal(size=len(e)), .181, .619); a, b = g(eo, y); r.append((a.sum(), b.sum()))
        r = np.array(r); out[truth] = r
    L, F = out['ladder'], out['smooth']; print('%-44s n %3d | if steps: ladder %+.1f +- %.1f, peak %+.1f +- %.1f | if smooth: ladder %+.1f +- %.1f, peak %+.1f +- %.1f'%(nm, n or len(e0), L[:, 0].mean(), L[:, 0].std(), L[:, 1].mean(), L[:, 1].std(), F[:, 0].mean(), F[:, 0].std(), F[:, 1].mean(), F[:, 1].std()), flush=True)
if __name__ == '__main__':
    run('A published spins, orbits not from Gaia', A['e'], 0, .03, .0); run('B Gaia orbits, spins not from TESS', B['e'], 0, .0, .15)
    for n in (80, 120, 180, 240): run('A + C (own spins), e error .04, 20 % wrong', np.r_[A['e'], pool['e']], n, .04, .20)
