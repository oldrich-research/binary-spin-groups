"""Fifth sample (PREREG3.md): Gaia DR4 orbits with an error of e of 0.05-0.08, spins measured by us with the unchanged rule. Frozen descriptions of branches.json, nothing refitted.  usage: fifth_test.py PROCESSES"""
import json, sys, numpy as np
from multiprocessing import Pool
sys.path.insert(0, '../supplement'); import spinladder as S, branches as B, spin_measure as M
P = 'PRIVATE/scratch/spin-steps/'
def score(e, y, x):
    F = json.load(open('../supplement/branches.json')); L = {m: B.lnl(m, F[m+' both']['q'], e, y, x) for m in ('branches', 'constant', 'smooth')}; n = len(e); r = {}
    for a, b in (('branches', 'smooth'), ('branches', 'constant'), ('constant', 'smooth')): d = L[a]-L[b]; r[a, b] = d.sum(), d.std()*np.sqrt(n)
    return r
def extra(ee): return np.sqrt(np.maximum(ee**2-.022**2, 0))
if __name__ == '__main__':
    z = np.load(P+'fifth.npz'); n = len(z['ra'])
    with Pool(int(sys.argv[1])) as p: R = dict(p.imap_unordered(M.star, [('g%04d'%i, float(z['P'][i]), False) for i in range(n)], chunksize=4))
    A = np.array([R['g%04d'%i] if R.get('g%04d'%i) is not None else [np.nan]*len(M.COL) for i in range(n)]); c = {k: A[:, i] for i, k in enumerate(M.COL)}; good = np.isfinite(c['P1'])&(c['p1'] > .35)&(c['P1'] < 13)&(c['nsec'] >= 2)&(c['agree'] >= .6)&(c['amp'] > 7e-4); print('orbits', n, 'with light curves', np.isfinite(c['P1']).sum(), 'accepted spins', good.sum())
    e, y, x = z['e'][good], np.log(z['P'][good]/c['P1'][good]), extra(z['ee'][good]); w = S.window(e, y); p = z['P'][good]
    for nm, k in (('FIFTH SAMPLE, preregistered', w), ('  P_orb 6-13 d', w&(p < 13)), ('  P_orb 13-20 d', w&(p >= 13))): print('%-28s n %3d  '%(nm, k.sum())+'  '.join('%s-%s %+.1f +- %.1f'%(a, b, *v) for (a, b), v in score(e[k], y[k], x[k]).items()))
    q = json.load(open('../supplement/branches.json'))['branches both']['q']; s = B.binned(q, e[w], y[w], ((.18, .30), (.30, .42), (.42, .62)))
    for lo, hi, m, v, dv, t, dt in s: print('e %.2f-%.2f  n %3d  shares of the groups %s  in the groups %.2f +- %.2f'%(lo, hi, m, '  '.join('%.2f +- %.2f'%u for u in zip(v, dv)), t, dt))
    d = s[0][3][0]-s[2][3][0]; print('share of group 1, first minus last range: %.2f +- %.2f = %.1f standard errors'%(d, np.hypot(s[0][4][0], s[2][4][0]), d/np.hypot(s[0][4][0], s[2][4][0])))
    with open('../supplement/fifth_sample.tsv', 'w') as f:
        f.write('source_id\tP_orb_d\te\te_err\tP_rot_d\tR\tTeff\tM_G\tpower\tsectors\n')
        for i in np.where(good)[0]: f.write('%d\t%.5f\t%.4f\t%.4f\t%.4f\t%.4f\t%.0f\t%.2f\t%.2f\t%d\n'%(z['source_id'][i], z['P'][i], z['e'][i], z['ee'][i], c['P1'][i], z['P'][i]/c['P1'][i], z['Teff'][i], z['MG'][i], c['p1'][i], c['nsec'][i]))
