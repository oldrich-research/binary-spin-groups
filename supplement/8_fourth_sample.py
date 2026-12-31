"""Stars with Gaia DR4 orbits not used elsewhere and rotation periods of this work: the frozen descriptions scored without refitting."""
import json
import numpy as np
import spinladder as S
from importlib import import_module
score = import_module('3_other_samples').score
t = S.table('fourth_sample.tsv'); e, y = t['e'], np.log(t['P_orb_d'] / t['P_rot_d']); p = t['P_orb_d']; score('fourth sample', e, y); F = json.load(open('frozen.json')); w = S.window(e, y); d = S.lnl('peak', F['peak'], e[w], y[w]) - S.lnl('ladder', F['ladder'], e[w], y[w]); print('peak - ladder %+.1f +- %.1f' % (d.sum(), d.std() * np.sqrt(w.sum())))
for n, k in (('  power > 0.5', t['power'] > .5), ('  power 0.35-0.5', t['power'] <= .5), ('  P_orb 6-13 d', p < 13), ('  P_orb 13-20 d', p >= 13)): score(n, e[k], y[k])
