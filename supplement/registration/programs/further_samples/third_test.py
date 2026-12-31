"""The preregistered test (PREREG.md). Opens P_orb/P_rot of the third sample for the first time. Everything about the models is frozen in data/frozen_params.json ('both') and data/frozen_theory.json ('below')."""
import json, numpy as np, models as M, theory_pop as T
S = 'PRIVATE/scratch/spin-steps/'; P = json.load(open('../data/frozen_params.json'))['both']; TH = np.array(json.load(open('../data/frozen_theory.json'))['below']['q']); ql, qs = np.array(P['ladder']), np.array(P['smooth'])
A = {k: v for k, v in np.load(S+'A.npz', allow_pickle=True).items()}; B = {k: v for k, v in np.load(S+'B.npz', allow_pickle=True).items()}; pool = {k: v for k, v in np.load(S+'pool.npz', allow_pickle=True).items()}; z = np.load(S+'pool_spin.npz'); m = z['M']; c = {k: m[:, i] for i, k in enumerate(z['col'])}
DIRECT = ('APOGEE', 'LAMOST', 'SB9', 'TESS-EB', 'TESS-10K'); EBS = ('TESS-EB', 'TESS-10K', 'ASAS-SN')
def rows(src, name, ra, de, Po, e, Pr, sp, T_): return [(str(a), str(b), float(r), float(d), float(p), float(x), float(q), str(s), float(t)) for a, b, r, d, p, x, q, s, t in zip(src, name, ra, de, Po, e, Pr, sp, T_)]
good = np.isfinite(c['P1'])&(c['p1'] > .35)&(c['P1'] < 13)&(c['nsec'] >= 2)&(c['agree'] >= .6)&(c['amp'] > 7e-4)&((pool['ee'] < .05)|~np.isfinite(pool['ee']))
a0 = ~((A['src'] == 'SB9')&(A['spin'] == 'TESS')); RA = rows(*(A[k][a0] for k in ('src', 'name', 'ra', 'dec', 'P', 'e', 'Prot', 'spin', 'Teff'))); RC = rows(*(pool[k][good] for k in ('src', 'name', 'ra', 'dec', 'P', 'e')), c['P1'][good], np.full(good.sum(), 'own TESS'), pool['Teff'][good]); RB = rows(np.full(len(B['ra']), 'Gaia DR4'), B['source_id'], *(B[k] for k in ('ra', 'dec', 'P', 'e', 'Prot', 'spin', 'Teff')))
def test(R, nm, verbose=True):
    if not R: print(nm, 'n 0'); return
    s = np.array([r[0] for r in R]); Po, e, Pr = (np.array([r[i] for r in R]) for i in (4, 5, 6)); y = np.log(Po/Pr); w = M.window(e, y); locked = np.isin(s, EBS)&(np.abs(y[:, None]-np.log([1, 2, 3])[None]).min(1) < .01); w &= ~locked; e, y = e[w], y[w]
    ls, ll, lt = np.log(M.dens_smooth(qs, e, y)), np.log(M.dens_ladder(ql, e, y)), np.log(T.dens(TH, e, y, 'lag', 'below')); a, b = ll-ls, lt-ls; C = lambda t: sum(((y > np.log(p))&(y < np.log(q))).sum() for p, q in t); on, gap = C(((1.02, 1.14), (1.52, 1.72), (2.18, 2.38))), C(((1.18, 1.46), (1.78, 2.10)))
    print('%-46s n %3d (outside the window %d, orbit-locked %d) | ladder-smooth %+.1f +- %.1f | peak-smooth %+.1f +- %.1f | on rungs %d, in gaps %d, density ratio %.2f'%(nm, len(y), (~w).sum()-locked.sum(), locked.sum(), a.sum(), a.std()*len(y)**.5, b.sum(), b.std()*len(y)**.5, on, gap, on/max(gap, .5)*1.172)); return e, y
if __name__ == '__main__':
    direct = [r for r in RA+RC if r[0] in DIRECT]; test(direct, 'PRIMARY orbits not from Gaia'); test([r for r in direct if r in RA], '  published spins'); test([r for r in direct if r in RC], '  own spins from TESS'); test([r for r in direct if r[0] in ('APOGEE', 'LAMOST', 'SB9')], '  orbits from velocities'); test([r for r in direct if r[0] in EBS], '  orbits from eclipses'); test([r for r in RA+RC if r[0] == 'ASAS-SN'], 'ASAS-SN light-curve fits (apart)'); test(RB, 'SECONDARY Gaia orbits, spins not from TESS')
    with open('../data/third_sample.tsv', 'w') as f:
        f.write('sample\torbit\tname\tra\tdec\tP_orb_d\te\tP_rot_d\tspin\tTeff\tR\n')
        for n, L in (('A', RA), ('C', RC), ('B', RB)):
            for r in L: f.write(n+'\t'+'\t'.join(str(v) for v in r)+'\t%.4f\n'%(r[4]/r[6]))
