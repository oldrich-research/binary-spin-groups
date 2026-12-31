"""Rotation periods: TESS survey against Kepler for common stars; our own measurement against the published period (calibration)."""
import numpy as np
import spinladder as S, tables as T
t = T.fetched('periods_tess_kepler.tsv')
if t is None: T.skip('comparison with Kepler periods of Sec. II (0.97-1.02, 0.95, 0.18)')
else:
    a, b = t['P_rot_TESS_d'], t['P_rot_Kepler_d']; r = a / b; print('common stars', len(r))
    for lo, hi in ((1, 3), (3, 5), (5, 7), (7, 9), (9, 12), (12, 16), (16, 25), (25, 200)): k = (b >= lo) & (b < hi); g = k & (np.abs(r - 1) < .25); print('  Kepler period %2d-%2d d  n %4d  median ratio of all %.3f  within 15 %%: %d (%.2f)' % (lo, hi, k.sum(), np.median(r[k]), (np.abs(r[k] - 1) < .15).sum(), (np.abs(r[k] - 1) < .15).mean()))
c = S.table('calibration.tsv'); r = c['P_rot_this_work_d'] / c['P_rot_published_d']; k = (c['power'] > .35) & (c['P_rot_this_work_d'] < 13) & (c['sectors'] >= 2) & (c['sectors_agreeing'] >= .6) & (c['rms'] > 7e-4); print('calibration stars measured %d, accepted by the rule %d, within 15 %%: %.2f, within 7 %%: %.2f, median ratio of all accepted %.3f' % (len(r), k.sum(), (np.abs(r[k] - 1) < .15).mean(), (np.abs(r[k] - 1) < .07).mean(), np.median(r[k])))
