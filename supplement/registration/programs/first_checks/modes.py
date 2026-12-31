"""Mode of ln R in sliding slices of e (kernel density, bandwidth 0.03), bootstrap error. A plateau = the mode stands still while e moves."""
import sys, numpy as np
import steps
from spin_look import hut
g = np.arange(np.log(.65), np.log(3.6), .004)
def mode(x, bw=.03):
    D = np.exp(-.5*((g[:, None]-x[None])/bw)**2).sum(1); return g[np.argmax(D)], D.max()/len(x)
def table(x, e, w=.02, cs=np.arange(.08, .62, .02)):
    rng = np.random.default_rng(0); out = []
    for c in cs:
        k = np.abs(e-c) < w
        if k.sum() < 25: continue
        m, h = mode(x[k]); b = np.array([mode(x[k][rng.integers(0, k.sum(), k.sum())])[0] for _ in range(100)]); near = np.mean(np.abs(b-m) < .06); s = b[np.abs(b-m) < .06].std(); out.append((c, k.sum(), np.exp(m), s, near, hut(c)))
    return out
if __name__ == '__main__':
    for nm, kw in (('T 5000-6900 P 6-20', dict(P=(6, 20), T=(5000, 6900))), ('T 5900-6900 P 5-18', dict(P=(5, 18), T=(5900, 6900))), ('T 4500-5900 P 7-13', dict(P=(7, 13), T=(4500, 5900))), ('T 4500-5900 P 13-20', dict(P=(13, 20), T=(4500, 5900)))):
        steps.EB[0] = .05; x, e, d = steps.sample(sys.argv[1] if len(sys.argv) > 1 else 'look', **kw); print(nm, len(x))
        for r in table(x, e): print('   e %.2f n=%3d mode R %.3f +- %.1f %%  (share of bootstraps at this peak %.2f)  Hut %.2f'%(r[0], r[1], r[2], 100*r[3], r[4], r[5]), '*'*int(30*(r[2]-.6)))
