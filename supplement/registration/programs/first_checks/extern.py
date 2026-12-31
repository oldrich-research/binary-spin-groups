"""Independent sources, rule fixed before any ratio was computed: Kepler eclipsing binaries, P_rot = P1min of Lurie+ 2017 (their own choice; ACF period if missing), class SP; P_orb of the same table;
e from Windemuth+ 2019 (esinw, ecosw), else Kjurkchieva+ 2017.  G2: SB9 orbits x TESS periods.  Extra (not sealed): Gaia DR4 orbits x Kepler periods (Santos+ 2019, 2021)."""
import numpy as np, steps, stair, pyarrow.feather as F
from vtsv import tab, num
from scipy.spatial import cKDTree
from simsmooth import C, W, T, GP, draw
from spin_look import hut
I = steps.H+'ind/'; S = lambda e: 1.0*e
def show(R, e, P, name, e0):
    k = np.isfinite(R)&(e >= e0)&(R > .6)&(R < 4); x = np.log(R[k]); a, b = C(x, T), C(x, GP); ra = (a/W(T))/(max(b, .5)/W(GP)); print('%s: n=%d  on treads %d, in gaps %d, density ratio %.2f'%(name, k.sum(), a, b, ra))
    h = np.histogram(x, np.log([.6, .8, .95, 1.02, 1.14, 1.18, 1.32, 1.46, 1.52, 1.72, 1.78, 1.94, 2.10, 2.18, 2.38, 2.55, 2.8, 3.3, 4]))[0]; print('   <.8:%d .95:%d 1.02:%d [1.02-1.14]:%d 1.18:%d 1.32:%d 1.46:%d 1.52:%d [1.52-1.72]:%d 1.78:%d 1.94:%d 2.10:%d 2.18:%d [2.18-2.38]:%d 2.55:%d 2.8:%d 3.3:%d 4:%d'%tuple(h)); return k
if __name__ == '__main__':
    L = tab(I+'lurie.tsv'); kic = L['KIC'].astype(int); sp = np.char.upper(np.char.strip(L['Class'])) == 'SP'; Pr = np.where(np.isfinite(num(L['P1min'])), num(L['P1min']), num(L['PACF'])); Po = num(L['Porb']); e = np.full(len(kic), np.nan); src = np.full(len(kic), '', 'U3')
    K = tab(I+'kjurk.tsv', 'targets'); ke = {int(a): b for a, b in zip(K['KIC'], num(K['e']))}
    we = {}
    for t in ('table2', 'table3', 'table4', 'table5', 'table6', 'table7'):
        try: w = tab(I+'windemuth.tsv', t)
        except KeyError: continue
        if 'ecosw' in w: c = 'ID' if 'ID' in w else 'KIC'; we.update({int(a): np.hypot(b, d) for a, b, d in zip(w[c], num(w['esinw']), num(w['ecosw']))})
    for i, q in enumerate(kic):
        if q in we: e[i], src[i] = we[q], 'W19'
        elif q in ke: e[i], src[i] = ke[q], 'K17'
    k = sp&np.isfinite(e)&(Po >= 4)&(Po < 25); print('Kepler EBs with spots', sp.sum(), 'with e and P 4-25 d', k.sum()); R = Po/Pr
    q = np.zeros(len(kic), bool); q[np.where(k)[0]] = show(R[k], e[k], Po[k], 'G  Kepler eclipsing binaries, e >= .10', .10); show(R[k], e[k], Po[k], '   same, e >= .18', .18)
    o = np.where(q)[0]; o = o[np.argsort(e[o])]; print('   KIC P_orb e R Hut:', '; '.join('%d %.1f %.2f %.2f/%.2f'%(kic[i], Po[i], e[i], R[i], hut(e[i])) for i in o))
    np.savetxt(I+'../kepler_eb.tsv', np.c_[kic[o], Po[o], Pr[o], e[o], R[o]], fmt=['%d', '%.4f', '%.4f', '%.4f', '%.4f'], header='KIC P_orb P_rot e R', delimiter='\t')
    # G2
    B = tab(I+'sb9.tsv', 'orbits'); M = tab(I+'sb9.tsv', 'main'); pos = {}
    for s, a, d in zip(M['Seq'], M['RAJ2000'], M['DEJ2000']):
        try: h = [float(v) for v in a.split()]; g = [float(v) for v in d.split()]; pos[s] = (15*(h[0]+h[1]/60+h[2]/3600), (-1 if d.startswith('-') else 1)*(abs(g[0])+g[1]/60+g[2]/3600))
        except Exception: pass
    p, ec = num(B['Per']), num(B['e']); k = np.array([s in pos for s in B['Seq']])&(p >= 6)&(p < 20)&(ec >= .18)&(ec < .6); rd = np.array([pos[s] for s in B['Seq'][k]]); u = lambda a, b: np.c_[np.cos(np.radians(b))*np.cos(np.radians(a)), np.cos(np.radians(b))*np.sin(np.radians(a)), np.sin(np.radians(b))]
    t = F.read_table(I+'tars2.feather', columns=['ra', 'dec', 'pmra', 'pmdec', 'adopted_period', 'phot_g_mean_mag', 'teff']); g = {c: t[c].to_numpy(zero_copy_only=False) for c in t.column_names}; ra0 = g['ra']-16*g['pmra']/3.6e6/np.cos(np.radians(g['dec'])); de0 = g['dec']-16*g['pmdec']/3.6e6; s, j = cKDTree(u(ra0, de0)).query(u(rd[:, 0], rd[:, 1]), distance_upper_bound=np.radians(8/3600)); m = np.isfinite(s); print('SB9 orbits P 6-20 e .18-.6:', k.sum(), 'with TESS period', m.sum())
    lk = np.load(steps.H+'tars_look.npz', allow_pickle=True); lt = cKDTree(u(lk['ra'], lk['dec'])); dl, _ = lt.query(u(g['ra'][j[m]], g['dec'][j[m]])); new = dl > np.radians(3/3600); Ps, Es = p[k][m], ec[k][m]; Rr = Ps/g['adopted_period'][j[m]]; uq = np.unique(j[m]*1.0, return_index=True)[1]; w = np.zeros(m.sum(), bool); w[uq] = True
    show(Rr[w], Es[w], Ps[w], 'SB9 all', .18); show(Rr[w&new], Es[w&new], Ps[w&new], 'G2 SB9 orbits not in the look half', .18)
