"""The smooth curve, and the earlier form of the model with constant heights ("ladder"): fits to each half and to both.
usage: 2_fits.py quick | abrupt      abrupt: the ladder with sharp passages at fixed e (grid of e, the rest refitted), against smoothly changing weights"""
import json, os, sys
import numpy as np
import spinladder as S

e, y, h = S.main_sample(); SEL = {'look': h == 'look', 'aside': h == 'aside', 'both': h != ''}
load = lambda: json.load(open('fits.json')) if os.path.exists('fits.json') else {}
def save(key, q, L): d = load(); d[key] = dict(q=list(map(float, q)), lnL=float(L)); json.dump(d, open('fits.json', 'w'), indent=1)
if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'quick':
        for s, k in SEL.items():
            for kind in ('smooth', 'ladder'): q, L = S.fit(kind, e[k], y[k], tries=4); save('%s %s' % (kind, s), q, L); print(kind, s, k.sum(), 'lnL %.1f' % L, flush=True)
    if m == 'abrupt':
        d = load(); q0 = np.array(d['ladder both']['q']); keep = S.STEP['ladder'][5]; best = -1e9
        for a in np.arange(.345, .39, .005):
            for b in np.arange(.465, .515, .005):                      # sharp passages: scan them, refit the rest
                q = q0.copy(); q[3], q[4], q[5] = a, b, -7.; i = [0, 1, 2, 6, 7, 8, 9, 10]; f = lambda v: -S.lnl('ladder', np.r_[v[:3], a, b, -7., v[3:]], e, y).sum(); L = -f(q[i])
                if L > best: best, start, ab = L, q[i], (a, b)
        a, b = ab; o = S.minimize(lambda v: -S.lnl('ladder', np.r_[v[:3], a, b, -7., v[3:]], e, y).sum(), start, method='Nelder-Mead', options=dict(maxiter=5000, maxfev=5000)); print('sharp passages at %.3f and %.3f: lnL %.1f, with smooth odds %.1f, difference %+.1f' % (a, b, -o.fun, d['ladder both']['lnL'], d['ladder both']['lnL'] + o.fun))
