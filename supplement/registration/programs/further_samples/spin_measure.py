"""Rotation period from TESS full-frame light curves, eclipses masked. Per sector: raw aperture flux, bad cadences out, 1-hour bins, orbit phases of dips masked; sinusoid (1 and 2 harmonics) + straight line per TESS orbit; chi2 summed over sectors.
Output: best period, its strength, agreement between sectors. Search 1.5-16 d. The orbital period is used only to mask eclipses."""
import sys, os, glob, json, numpy as np
from multiprocessing import Pool
S = 'PRIVATE/scratch/spin-steps/'; FR = np.arange(1/16., 1/1.5, 1/27./12)
def clean(a, P, eclipsing):
    t, f, q = a[:, 0], a[:, 1], a[:, 3]; k = np.isfinite(t)&np.isfinite(f)&((q.astype(int)&~0) == 0)&(f != 0); t, f = t[k], f[k]
    if len(t) < 300: return None
    f = f/np.median(f)-1; gap = np.where(np.diff(t) > .8)[0]; st = np.r_[t[0], t[gap+1]]
    for s in st: k = (t < s)|(t > s+.35); t, f = t[k], f[k]                                                            # ramp after each gap
    b = np.floor(t*24).astype(int); u, i = np.unique(b, return_inverse=True); n = np.bincount(i); tb = np.bincount(i, t)/n; fb = np.bincount(i, f)/n
    w = 25; m = np.array([np.median(fb[max(0, j-w):j+w+1]) for j in range(len(fb))]); r = fb-m; s = 1.48*np.median(np.abs(r))+1e-6; dip = r < -4*s
    bad = dip | (np.abs(r) > 6*s)
    if eclipsing and dip.sum() >= 2:                                                                                    # mask the dips at the same orbital phase in the whole sector
        ph = np.mod(tb/P, 1); h = np.unique(np.round(ph[dip]/.01).astype(int)%100); bad |= np.isin(np.round(ph/.01).astype(int)%100, np.unique(np.r_[h-1, h, h+1])%100)
    bad = bad|np.roll(bad, 1)|np.roll(bad, -1); tb, fb = tb[~bad], fb[~bad]
    if len(tb) < 200: return None
    g = np.where(np.diff(tb) > .8)[0]; seg = np.searchsorted(tb[g+1], tb, 'right') if len(g) else np.zeros(len(tb), int); X = []
    for j in np.unique(seg): k = seg == j; X += [k*1., k*(tb-tb[k].mean())/7]
    return tb, fb, np.array(X).T
def gram(sec, nh):
    """fractional drop of chi2 on the frequency grid for one sector"""
    t, f, X = sec; Q, _ = np.linalg.qr(X); r = f-Q@(Q.T@f); out = np.empty(len(FR)); s0 = (r*r).sum()
    for i, v in enumerate(FR):
        C = np.array([g(2*np.pi*v*h*(t-t[0])) for h in range(1, nh+1) for g in (np.cos, np.sin)]).T; C = C-Q@(Q.T@C); c = np.linalg.lstsq(C, r, rcond=None)[0]; out[i] = 1-((r-C@c)**2).sum()/s0
    return out, s0, len(t)
def star(a):
    key, P, ecl = a
    try: z = np.load(S+'lc/%s.npz' % key)
    except Exception: return key, None
    G1, G2, amp = [], [], []
    for s in [k for k in z.files if k.startswith('s')]:
        c = clean(z[s], P, ecl)
        if c is None: continue
        g1, s0, n = gram(c, 1); g2, _, _ = gram(c, 2); G1.append(g1); G2.append(g2); amp.append(np.sqrt(s0/n))
    if not G1: return key, None
    A, B = np.mean(G1, 0), np.mean(G2, 0); i1, i2 = A.argmax(), B.argmax(); pk = [1/FR[g.argmax()] for g in G1]; f1 = FR[i1]; half = np.argmin(np.abs(FR-f1/2)); w = slice(max(half-3, 0), half+4)
    dbl = A[w].max()/A[i1] if f1/2 > FR[0] else 0; dbl2 = B[w].max()-A[i1] if f1/2 > FR[0] else -1
    return key, [1/f1, A[i1], 1/FR[i2], B[i2], dbl, dbl2, len(G1), float(np.mean(np.abs(np.array(pk)*f1-1) < .15)), float(np.median(amp)), 1/FR[w][A[w].argmax()] if f1/2 > FR[0] else np.nan]
COL = ['P1', 'p1', 'P2', 'p2', 'dbl', 'dbl2', 'nsec', 'agree', 'amp', 'Phalf']
if __name__ == '__main__':
    which, out = sys.argv[1], sys.argv[2]; z = np.load(S+which+'.npz', allow_pickle=True); ecl = z['eb'] if 'eb' in z.files else np.zeros(len(z['ra']), bool); pre = {'calib': 'c', 'pool': 'p'}[which]; J = [(pre+'%03d'%i, float(p), bool(b)) for i, (p, b) in enumerate(zip(z['P'], ecl))]
    with Pool(int(sys.argv[3])) as p: R = dict(p.imap_unordered(star, J, chunksize=2))
    M = np.array([R[k] if R.get(k) is not None else [np.nan]*len(COL) for k, _, _ in J]); np.savez(S+out, M=M, col=COL); print(which, 'measured', np.isfinite(M[:, 0]).sum(), 'of', len(J))
