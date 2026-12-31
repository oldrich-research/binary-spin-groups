"""Fourth sample (PREREG2.md): unused Gaia DR4 orbits of sun-like stars beyond the TESS rotation survey, spins measured by us. Frozen descriptions, normalised likelihoods, nothing refitted."""
import json, sys, numpy as np
from multiprocessing import Pool
sys.path.insert(0, '../supplement'); import spinladder as S, spin_measure as Q
P = 'PRIVATE/scratch/spin-steps/'; F = json.load(open('../supplement/frozen.json'))
if __name__ == '__main__':
    z = np.load(P+'fourth.npz'); n = len(z['ra'])
    with Pool(int(sys.argv[1])) as p: R = dict(p.imap_unordered(Q.star, [('f%04d'%i, float(z['P'][i]), False) for i in range(n)], chunksize=4))
    M = np.array([R['f%04d'%i] if R.get('f%04d'%i) is not None else [np.nan]*len(Q.COL) for i in range(n)]); c = {k: M[:, i] for i, k in enumerate(Q.COL)}; good = np.isfinite(c['P1'])&(c['p1'] > .35)&(c['P1'] < 13)&(c['nsec'] >= 2)&(c['agree'] >= .6)&(c['amp'] > 7e-4); print('stars in the pool', n, 'with light curves', np.isfinite(c['P1']).sum(), 'accepted spins', good.sum())
    e, y = z['e'][good], np.log(z['P'][good]/c['P1'][good]); w = S.window(e, y)
    def rep(nm, k):
        ee, yy = e[k], y[k]; l = {m: S.lnl(m, F[m], ee, yy) for m in F}; d = lambda a, b: '%+.1f +- %.1f'%((l[a]-l[b]).sum(), (l[a]-l[b]).std()*np.sqrt(len(ee))); C = lambda t: sum(((yy > np.log(p))&(yy < np.log(q))).sum() for p, q in t); on, gap = C(((1.02, 1.14), (1.52, 1.72), (2.18, 2.38))), C(((1.18, 1.46), (1.78, 2.10))); print('%-34s n %3d  ladder-smooth %s  peak-smooth %s  peak-ladder %s  on groups %d, between %d, density ratio %.2f'%(nm, len(ee), d('ladder', 'smooth'), d('peak', 'smooth'), d('peak', 'ladder'), on, gap, 1.172*on/max(gap, 1)))
    rep('FOURTH SAMPLE, preregistered', w); s = c['p1'][good] > .5; rep('  stronger waves (power > 0.5)', w&s); rep('  weaker waves', w&~s); p = z['P'][good]; rep('  P_orb 6-13 d', w&(p < 13)); rep('  P_orb 13-20 d', w&(p >= 13)); lock = np.abs(y[:, None]-np.log([1, 2, 3])).min(1) < .01; print('  within 1 %% of 1, 2 or 3: %d of %d'%((lock&w).sum(), w.sum()))
    with open('../supplement/fourth_sample.tsv', 'w') as f:
        f.write('source_id\tP_orb_d\te\te_err\tP_rot_d\tR\tTeff\tM_G\tpower\tsectors\n')
        for i in np.where(good)[0]: f.write('%d\t%.5f\t%.4f\t%.4f\t%.4f\t%.4f\t%.0f\t%.2f\t%.2f\t%d\n'%(z['source_id'][i], z['P'][i], z['e'][i], z['ee'][i], c['P1'][i], z['P'][i]/c['P1'][i], z['Teff'][i], z['MG'][i], c['p1'][i], c['nsec'][i]))
