"""Rotation period of a star from TESS full-frame light curves (QLP or TESS-SPOC files from MAST), as used for the samples of Sec. V.
usage: measure_spin.py P_ORB ECLIPSING(0/1) FILE.fits [FILE.fits ...]     (needs astropy)
Per sector: raw aperture flux; flagged cadences and 0.35 d after each gap removed; 1-hour bins; dips more than 4 robust sigma below a 2-day running median masked, for eclipsing stars at the same orbital phase in the whole sector;
sinusoid plus one straight line per TESS orbit on a frequency grid of periods 1.5-16 d. The fractional drops of chi^2 ('power') are averaged over the sectors and the period of the maximum is taken.
Accepted: power > 0.35, period < 13 d, at least two sectors of which 60 % satisfy |P_sector/P - 1| < 0.15, rms > 0.0007.
For both sets of new stars ECLIPSING was 0: only single dips were masked, nothing at the phase of the orbit; the orbital period then has no influence on the result."""
import sys
import numpy as np

FR = np.arange(1 / 16., 1 / 1.5, 1 / 27. / 12)
def clean(t, f, quality, P, eclipsing):
    k = np.isfinite(t) & np.isfinite(f) & (quality.astype(int) == 0) & (f != 0); t, f = t[k], f[k]
    if len(t) < 300: return None
    f = f / np.median(f) - 1; gap = np.where(np.diff(t) > .8)[0]
    for s in np.r_[t[0], t[gap + 1]]: k = (t < s) | (t > s + .35); t, f = t[k], f[k]
    u, i = np.unique(np.floor(t * 24).astype(int), return_inverse=True); n = np.bincount(i); tb, fb = np.bincount(i, t) / n, np.bincount(i, f) / n; m = np.array([np.median(fb[max(0, j - 25):j + 26]) for j in range(len(fb))]); r = fb - m; s = 1.48 * np.median(np.abs(r)) + 1e-6; dip = r < -4 * s; bad = dip | (np.abs(r) > 6 * s)
    if eclipsing and dip.sum() >= 2: ph = np.mod(tb / P, 1); h = np.unique(np.round(ph[dip] / .01).astype(int) % 100); bad |= np.isin(np.round(ph / .01).astype(int) % 100, np.unique(np.r_[h - 1, h, h + 1]) % 100)
    bad = bad | np.roll(bad, 1) | np.roll(bad, -1); tb, fb = tb[~bad], fb[~bad]
    if len(tb) < 200: return None
    g = np.where(np.diff(tb) > .8)[0]; seg = np.searchsorted(tb[g + 1], tb, 'right') if len(g) else np.zeros(len(tb), int); X = []
    for j in np.unique(seg): k = seg == j; X += [k * 1., k * (tb - tb[k].mean()) / 7]
    return tb, fb, np.array(X).T
def power(t, f, X):
    Q, _ = np.linalg.qr(X); r = f - Q @ (Q.T @ f); s0 = (r * r).sum(); out = np.empty(len(FR))
    for i, v in enumerate(FR): C = np.array([np.cos(2 * np.pi * v * (t - t[0])), np.sin(2 * np.pi * v * (t - t[0]))]).T; C = C - Q @ (Q.T @ C); out[i] = 1 - ((r - C @ np.linalg.lstsq(C, r, rcond=None)[0]) ** 2).sum() / s0
    return out, np.sqrt(s0 / len(t))
if __name__ == '__main__':
    from astropy.io import fits
    G, A = [], []
    for fn in sys.argv[3:]:
        h = fits.open(fn)[1].data; c = clean(h['TIME'].astype(float), h['SAP_FLUX'].astype(float), h['QUALITY'], float(sys.argv[1]), sys.argv[2] == '1')
        if c is not None: g, a = power(*c); G.append(g); A.append(a)
    if not G: sys.exit('no usable sector')
    m = np.mean(G, 0); P = 1 / FR[m.argmax()]; agree = np.mean([abs(1 / FR[g.argmax()] / P - 1) < .15 for g in G]); print('P_rot %.3f d  power %.2f  sectors %d  agreeing %.2f  rms %.5f  accepted %s' % (P, m.max(), len(G), agree, np.median(A), m.max() > .35 and P < 13 and len(G) >= 2 and agree >= .6 and np.median(A) > 7e-4))
