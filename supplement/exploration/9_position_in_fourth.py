"""Fourth sample: the friction function with its maximum at 1/3 of the spin and stars on the highest stable spin (frozen_third.json, normalised fits to the main sample), against the ladder, the smooth curve and the 'lowest' variant; then the profile of the position y0 with all other numbers kept."""
import sys; sys.path.insert(0, '.')      # run from the supplement folder: python exploration/9_position_in_fourth.py
import json
import numpy as np
import spinladder as S
F = json.load(open('exploration/frozen_third.json')); t = S.table('fourth_sample.tsv'); e, y = t['e'], np.log(t['P_orb_d'] / t['P_rot_d']); w = S.window(e, y); e, y = e[w], y[w]; n = len(e)
hi = lambda q: np.log(S.peak(np.array(q), e, y, below=False) + 1e-300); L = dict(third=hi(F['third']), highest=hi(F['highest']), lowest=S.lnl('peak', F['lowest'], e, y), ladder=S.lnl('ladder', F['ladder'], e, y), smooth=S.lnl('smooth', F['smooth'], e, y)); print('stars', n)
for a, b in (('third', 'smooth'), ('third', 'ladder'), ('third', 'lowest'), ('ladder', 'smooth')): d = L[a] - L[b]; print('%-7s - %-7s %+.1f +- %.1f' % (a, b, d.sum(), d.std() * np.sqrt(n)))
q = np.array(F['third']); g = np.arange(.20, .481, .02); p = np.array([hi(np.r_[q[0], np.log(v), q[2:]]).sum() for v in g]); print('profile of y0 (others kept):', ' '.join('%.2f:%+.1f' % (a, b - p.max()) for a, b in zip(g, p))); i = np.clip(p.argmax(), 1, len(g) - 2); c = np.polyfit(g[i - 1:i + 2], p[i - 1:i + 2], 2); print('maximum on this grid near y0 = %.2f;  1/3 is lower than the maximum by %.1f' % (-c[1] / 2 / c[0], np.polyval(c, -c[1] / 2 / c[0]) - hi(q).sum()))
