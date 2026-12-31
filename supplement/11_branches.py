"""Fits of the three tilted branches with weights that change with e, and of the same branches with constant weights before the cut in R, to each half and to both halves of the main sample; scores on the half not fitted.  Writes branches.json."""
import json
import numpy as np
import spinladder as S, branches as B
e, y, h = S.main_sample(); d = json.load(open('fits.json')); Q = {}
for s in ('both', 'look', 'aside'):
    k = (h == s) | (s == 'both'); Q['smooth ' + s] = d['smooth ' + s]
    for kind in ('branches', 'constant'):
        q, L = B.fit(kind, e[k], y[k]); Q['%s %s' % (kind, s)] = dict(q=list(map(float, q)), lnL=float(L)); print('%-9s %-5s n %d  lnL - smooth %+.1f  heights %.3f %.3f %.3f  slopes %.2f %.2f %.2f  %s' % (kind, s, k.sum(), L - d['smooth ' + s]['lnL'], *np.exp(q[:3]), *(q[6:9] if kind == 'branches' else q[5:8]), 'equal odds at %.3f %.3f width %.3f' % (q[3], q[4], np.exp(q[5])) if kind == 'branches' else 'shares %.2f %.2f %.2f' % tuple(B.shares(kind, q, 0.))), flush=True)
json.dump(Q, open('branches.json', 'w'), indent=1)
for a, b in (('look', 'aside'), ('aside', 'look')):
    k = h == b; L = {m: B.lnl(m, Q[m + ' ' + a]['q'], e[k], y[k]) for m in ('branches', 'constant', 'smooth')}
    for m, r in (('branches', 'smooth'), ('branches', 'constant')): u = L[m] - L[r]; print('fitted to %s, scored on %s: %s - %s %+.1f +- %.1f' % (a, b, m, r, u.sum(), u.std() * len(u) ** .5))
