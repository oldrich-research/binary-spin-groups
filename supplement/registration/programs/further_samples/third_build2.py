"""Samples for the preregistered test. COUNTS ONLY are printed, never the ratio.
 A: orbits not from Gaia (third.npz), spins from TESS, Kepler, K2, ZTF or ASAS-SN; stars never used before.
 B: Gaia DR4 orbits of stars never used before, spins not from TESS and not from Gaia (Kepler, K2, ZTF, ASAS-SN)."""
import sys, numpy as np
sys.path.insert(0, 'PRIVATE/units/first-look/GAIA_DR4/code')
from vtsv import tab, num
from scipy.spatial import cKDTree
import vb
D4 = 'PRIVATE/scratch/dr4-first-look/'; S = 'PRIVATE/scratch/spin-steps/'; X, I = S+'ext/', D4+'ind/'
U = lambda a, b: np.c_[np.cos(np.radians(b))*np.cos(np.radians(a)), np.cos(np.radians(b))*np.sin(np.radians(a)), np.sin(np.radians(b))]
def spins():
    out = []
    def put(nm, q, ra, de, p): v = np.c_[num(q[ra]), num(q[de]), num(q[p])]; v = v[np.isfinite(v).all(1)&(v[:, 2] > 0)]; out.append((nm, v)); print('spins', nm, len(v))
    put('Kepler', tab(I+'santos21.tsv', 'table1'), '_RA', '_DE', 'Prot'); put('Kepler', tab(I+'santos19.tsv', 'table3'), '_RA', '_DE', 'Prot'); put('Kepler', tab(X+'mcq.tsv', 'table1'), '_RA', '_DE', 'Prot')
    q = tab(I+'reinhold20.tsv'); a = [c for c in ('_RA', 'RAJ2000', 'RA_ICRS') if c in q][0]; b = [c for c in ('_DE', 'DEJ2000', 'DE_ICRS') if c in q][0]; put('K2', q, a, b, 'Prot' if 'Prot' in q else 'Per')
    put('ZTF', tab(X+'ztf_lu.tsv'), 'RA_ICRS', 'DE_ICRS', 'Prot'); put('ASAS-SN', tab(X+'asas_rot.tsv'), 'RAJ2000', 'DEJ2000', 'Per'); put('ZTF-var', tab(X+'ztf_by.tsv'), 'RAJ2000', 'DEJ2000', 'Per'); put('ZTF-var', tab(X+'ztf_rs.tsv'), 'RAJ2000', 'DEJ2000', 'Per'); return out
SP = spins()
def give(ra, de, Pr, sp):
    for nm, v in SP:
        s, i = cKDTree(U(v[:, 0], v[:, 1])).query(U(ra, de), distance_upper_bound=np.radians(3/3600)); k = np.isfinite(s)&~np.isfinite(Pr); Pr[k] = v[i[k], 2]; sp[k] = nm
    return Pr, sp
if __name__ == '__main__':
    d = [vb.load(h) for h in ('look', 'sealed')]; G = {c: np.concatenate([a[c] for a in d]) for c in ('source_id', 'ra', 'dec', 'pmra', 'period', 'eccentricity', 'eccentricity_error', 'teff', 'MG', 'solution_type', 'phot_g_mean_mag') if c in d[0]}
    z = {k: v for k, v in np.load(S+'third.npz', allow_pickle=True).items()}; rng = np.random.default_rng(0)
    # temperature and luminosity of A from the TESS survey table or, failing that, from the Gaia DR4 orbit list by position; else from the orbit catalogue
    Pr, sp = give(z['ra'], z['dec'], z['Prot'].copy(), z['spin'].astype('U8').copy()); T, M = z['Teff'].copy(), z['MG'].copy(); s, i = cKDTree(U(G['ra'], G['dec'])).query(U(z['ra'], z['dec']), distance_upper_bound=np.radians(4/3600)); k = np.isfinite(s)&~np.isfinite(T); T[k], M[k] = G['teff'][i[k]], G['MG'][i[k]]
    q = tab(X+'rowan.tsv'); ra, de, c0, gm = (num(q[c]) for c in ('RAJ2000', 'DEJ2000', 'BP-RPcor', 'GMag')); q2 = tab(X+'ttt.tsv'); s, i = cKDTree(U(ra, de)).query(U(z['ra'], z['dec']), distance_upper_bound=np.radians(4/3600)); k = np.isfinite(s)&~np.isfinite(T); T[k] = np.interp(np.nan_to_num(c0[i[k]], nan=9), [.4, .5, .65, .82, .98, 1.2, 1.5], [6900, 6500, 6050, 5770, 5300, 4800, 4200]); M[k] = gm[i[k]]
    t2 = dict(zip(q2['TIC'], num(q2['Teff']))); k = np.array([(a == 'TESS-10K')&(not np.isfinite(b)) for a, b in zip(z['src'], T)]); T[k] = [t2.get(n, np.nan) for n in z['name'][k]]; M[k] = np.where(np.isfinite(M[k]), M[k], 4.)
    f = lambda P, e: (P >= 6)&(P < 20)&(e > .18)&(e < .62); ok = f(z['P'], z['e'])&~z['dup']&~z['seen']&np.isfinite(Pr); print('A: orbits not from Gaia, new stars, P 6-20, e .18-.62, with a spin', ok.sum(), '; temperature unknown', (ok&~np.isfinite(T)).sum()); a = ok&(T > 5000)&(T < 6900)&(M > 2.5)&((z['ee'] < .05)|~np.isfinite(z['ee']))
    np.savez(S+'A.npz', src=z['src'][a], name=z['name'][a], ra=z['ra'][a], dec=z['dec'][a], P=z['P'][a], e=z['e'][a], ee=z['ee'][a], Prot=Pr[a], spin=sp[a], Teff=T[a], MG=M[a]); print('A sun-like', a.sum(), {(str(x), str(y)): int(((z['src'][a] == x)&(sp[a] == y)).sum()) for x in np.unique(z['src'][a]) for y in np.unique(sp[a]) if ((z['src'][a] == x)&(sp[a] == y)).any()})
    # B
    Z = [np.load(D4+'tars_%s.npz' % h, allow_pickle=True) for h in ('look', 'sealed')]; q = [(y['MG'] > 2.5)&(y['period'] > 4)&(y['period'] < 40)&(y['eccentricity_error'] < .1) for y in Z]; used = set(np.concatenate([y['source_id'][w] for y, w in zip(Z, q)]).tolist()); Pr = np.full(len(G['ra']), np.nan); sp = np.full(len(Pr), '', 'U8'); w = np.where(f(G['period'], G['eccentricity'])&(G['MG'] > 2.5)&(G['teff'] >= 5000)&(G['teff'] < 6900)&(G['eccentricity_error'] < .05))[0]; w = np.array([i for i in w if int(G['source_id'][i]) not in used]); print('Gaia orbits, sun-like, in range, never used:', len(w))
    # stars whose Kepler ratio was printed in the first look are out
    st = np.concatenate([v[:, :2] for n, v in SP[:2]]); s, _ = cKDTree(U(st[:, 0], st[:, 1])).query(U(G['ra'][w], G['dec'][w]), distance_upper_bound=np.radians(3/3600)); w = w[~np.isfinite(s)]
    p, q = give(G['ra'][w], G['dec'][w], np.full(len(w), np.nan), np.full(len(w), '', 'U8')); k = np.isfinite(p); u = np.unique(G['source_id'][w][k], return_index=True)[1]; w, p, q = w[k][u], p[k][u], q[k][u]
    np.savez(S+'B.npz', source_id=G['source_id'][w], ra=G['ra'][w], dec=G['dec'][w], P=G['period'][w], e=G['eccentricity'][w], ee=G['eccentricity_error'][w], Prot=p, spin=q, Teff=G['teff'][w], MG=G['MG'][w], G=G['phot_g_mean_mag'][w]); print('B: with a spin not from TESS or Gaia', len(w), {str(n): int((q == n).sum()) for n in np.unique(q)}, 'median G', np.median(G['phot_g_mean_mag'][w]).round(2))
