"""Eclipsing binaries: stars on the groups and between them, ratio of the densities in ln R with its 95 % interval (binomial, Clopper-Pearson).
Kepler: input/kepler_eclipsing.tsv, fetched (e of eclipse models, e >= 0.10).  TESS: tess_eclipsing.tsv (Hobson-Ritz et al. 2025, absolute tabulated eclipse-timing proxy >= 0.10: an approximate projection, not a strict bound on e).
Gaia: gaia_photometric.tsv, stars with the cuts of the main sample and a rotation period from Gaia's own photometry (gaiadr4 best_rotation_period)."""
import numpy as np
from scipy.stats import beta
import spinladder as S, tables as T
ON, OFF = ((1.02, 1.14), (1.52, 1.72), (2.18, 2.38)), ((1.18, 1.46), (1.78, 2.10)); W = lambda a: sum(np.log(q / p) for p, q in a)
for name, f in (('Kepler', 'kepler_eclipsing.tsv'), ('TESS', 'tess_eclipsing.tsv'), ('Gaia', 'gaia_photometric.tsv')):
    t = T.fetched(f) if name == 'Kepler' else S.table(f)
    if t is None: T.skip('Kepler 42 against 6, ratio 8.2 (3.5-24) of Sec. V'); continue
    R = t['R']; a, b = [[int(((R > p) & (R < q)).sum()) for p, q in w] for w in (ON, OFF)]; n, m = sum(a), sum(b); g = lambda p: p / (1 - p) * W(OFF) / W(ON); print('%-7s systems %d   on the groups %s = %d   between %s = %d   density ratio %.2f (95 %% %.2f to %.2f)' % (name, len(R), a, n, b, m, g(n / (n + m)), g(beta.ppf(.025, n, m + 1)), g(beta.ppf(.975, n + 1, m))))
t = S.table('gaia_photometric.tsv'); k = np.isfinite(t['P_rot_TESS_d']); r = t['P_rot_Gaia_d'][k] / t['P_rot_TESS_d'][k]; print('Gaia against TESS rotation periods: common stars %d, within 10 %%: %d' % (k.sum(), (abs(r - 1) < .10).sum()))
