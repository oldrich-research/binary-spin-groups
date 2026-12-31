"""Third sample: orbits that are not from Gaia, spins from TESS (TARS) or Kepler/K2. Prints COUNTS ONLY. The file with P_rot is written without the ratio; nothing here looks at P_orb/P_rot."""
import sys, numpy as np, pyarrow.feather as F
from astropy.io import fits
from scipy.spatial import cKDTree
sys.path.insert(0, 'PRIVATE/units/first-look/GAIA_DR4/code')
from vtsv import tab, num
D4 = 'PRIVATE/scratch/dr4-first-look/'; X = 'PRIVATE/scratch/spin-steps/ext/'; I = D4+'ind/'
U = lambda a, b: np.c_[np.cos(np.radians(b))*np.cos(np.radians(a)), np.cos(np.radians(b))*np.sin(np.radians(a)), np.sin(np.radians(b))]
sex = lambda s: (15*(int(s[0:2])+int(s[2:4])/60+float(s[4:6]+'.'+s[6:8])/3600), (-1 if s[8] == '-' else 1)*(int(s[9:11])+int(s[11:13])/60+float(s[13:15]+'.'+s[15:16])/3600))
O = []                                                             # orbits: src, name, ra, dec, P, e, e_err
def add(src, name, ra, de, P, e, ee): O.extend((src, str(n), float(a), float(b), float(p), float(x), float(y)) for n, a, b, p, x, y in zip(name, ra, de, P, e, ee))
j = fits.open(X+'joker.fits')[1].data; k = j['unimodal']&(j['n_visits'] >= 5)&np.isfinite(j['MAP_P'])&(j['MAP_P'] > 4)&(j['MAP_P'] < 40)&(j['MAP_K'] > 1); k &= np.char.startswith(np.char.strip(j['APOGEE_ID'].astype(str)), '2M')&(np.char.str_len(np.char.strip(j['APOGEE_ID'].astype(str))) == 18); q = j[k]; print('APOGEE unimodal, >= 5 visits, P 4-40 d', k.sum(), 'with MCMC errors', np.isfinite(q['MAP_e_err']).sum()); xy = np.array([sex(s[2:]) for s in q['APOGEE_ID']]); add('APOGEE', q['APOGEE_ID'], xy[:, 0], xy[:, 1], q['MAP_P'], q['MAP_e'], np.where(np.isfinite(q['MAP_e_err']), q['MAP_e_err'], np.nan))
L = [l for l in open(X+'lam/Tables/Table2.txt')]; n0 = [i for i, l in enumerate(L) if l.startswith('-----')][-1]; H = {}
import re
for l in L:
    m = re.match(r'^\s*(\d+)-\s*(\d+)\s+\S+\s+\S+\s+(\S+)', l)
    if m: H[m[3]] = (int(m[1])-1, int(m[2]))
R = [l for l in L[n0+1:] if l.strip()]; g = lambda c: np.array([float(l[H[c][0]:H[c][1]]) if l[H[c][0]:H[c][1]].strip() else np.nan for l in R]); lid = np.array([int(l[:19]) for l in R])
t1 = {int(l[:19]): (float(l[20:30]), float(l[31:40])) for l in open(X+'lam/Tables/Table1.txt') if l[:19].strip().isdigit()}; print('LAMOST columns', list(H)); ok = np.array([i in t1 for i in lid])&np.isfinite(g('P')); xy = np.array([t1.get(i, (0, 0)) for i in lid]); ec = 'e' if 'e' in H else 'ecc'; err = np.fmax(g('E_'+ec), g('e_'+ec)); add('LAMOST', lid[ok], xy[ok, 0], xy[ok, 1], g('P')[ok], g(ec)[ok], err[ok]); print('LAMOST orbits', ok.sum())
B, M_ = tab(I+'sb9.tsv', 'orbits'), tab(I+'sb9.tsv', 'main'); pos = {}
for s, a, d in zip(M_['Seq'], M_['RAJ2000'], M_['DEJ2000']):
    try: h = [float(v) for v in a.split()]; z = [float(v) for v in d.split()]; pos[s] = (15*(h[0]+h[1]/60+h[2]/3600), (-1 if d.startswith('-') else 1)*(abs(z[0])+z[1]/60+z[2]/3600))
    except Exception: pass
k = np.array([s in pos for s in B['Seq']])&(num(B['Per']) > 4)&(num(B['Per']) < 40); xy = np.array([pos[s] for s in B['Seq'][k]]); add('SB9', B['Seq'][k], xy[:, 0], xy[:, 1], num(B['Per'])[k], num(B['e'])[k], num(B['e_e'])[k]); print('SB9 orbits', k.sum())
E = tab(X+'prsa.tsv'); P = num(E['Per']); w1, w2, f1, f2 = (num(E[c]) for c in ('Wp-2g', 'Ws-2g', 'Phip-2g', 'Phis-2g')); s = np.mod(f2-f1, 1); ecw = np.pi/2*(s-.5); r = (w2-w1)/(w2+w1); esw = r; ecc = np.hypot(ecw, esw); mo = num(E['Morph']); k = np.isfinite(ecc)&(P > 4)&(P < 40)&(mo < .5)&(np.abs(r) < .7); print('TESS eclipsing binaries with two eclipses, detached, P 4-40 d', k.sum()); add('TESS-EB', E['TIC'][k], num(E['RAJ2000'])[k], num(E['DEJ2000'])[k], P[k], ecc[k], np.full(k.sum(), np.nan)); eb = dict(zip(E['TIC'], zip(ecw, esw)))
def ebl(fn, nm):                                                   # eclipse phases and widths -> e; two eclipses needed
    E = tab(X+fn); P = num(E['Per']); w1, w2 = num(E['Dur-pri']), num(E['Dur-sec']); r = (w2-w1)/(w2+w1); ec = np.hypot(np.pi/2*(np.mod(num(E['Phase']), 1)-.5), r); k = np.isfinite(ec)&(P > 4)&(P < 40)&(np.abs(r) < .7); print(nm, 'two eclipses, P 4-40 d', k.sum()); add(nm, E['TIC'][k], num(E['RAJ2000'])[k], num(E['DEJ2000'])[k], P[k], ec[k], np.full(k.sum(), np.nan))
ebl('ttt.tsv', 'TESS-10K')
E = tab(X+'rowan.tsv'); P = num(E['Per']); k = (P > 4)&(P < 40)&np.isfinite(num(E['e']))&(num(E['Chi2']) < 5); print('ASAS-SN detached eclipsing binaries, P 4-40 d', k.sum()); add('ASAS-SN', np.array(['A%d' % i for i in range(len(P))])[k], num(E['RAJ2000'])[k], num(E['DEJ2000'])[k], P[k], num(E['e'])[k], np.full(k.sum(), np.nan))
src, name, ra, de, Po, ec, ee = (np.array(v) for v in zip(*O))
t = F.read_table(I+'tars2.feather', columns=['ra', 'dec', 'pmra', 'pmdec', 'adopted_period', 'phot_g_mean_mag', 'parallax', 'teff', 'extinction_a0']); T = {c: t[c].to_numpy(zero_copy_only=False).astype(float) for c in t.column_names}; dt = 16.; ra0 = T['ra']-dt*np.nan_to_num(T['pmra'])/3.6e6/np.cos(np.radians(T['dec'])); de0 = T['dec']-dt*np.nan_to_num(T['pmdec'])/3.6e6
s, i = cKDTree(U(ra0, de0)).query(U(ra, de), distance_upper_bound=np.radians(4/3600)); hit = np.isfinite(s); Pr = np.full(len(ra), np.nan); Te = Pr.copy(); MG = Pr.copy(); sp = np.full(len(ra), '', 'U8'); Pr[hit] = T['adopted_period'][i[hit]]; Te[hit] = T['teff'][i[hit]]; MG[hit] = (T['phot_g_mean_mag']-.85*np.nan_to_num(T['extinction_a0'])+5*np.log10(np.maximum(T['parallax'], .01)/100))[i[hit]]; sp[hit] = 'TESS'
KR = []                                                            # Kepler and K2 spins
for f, n, c in ((I+'santos21.tsv', 'table1', 'Prot'), (I+'santos19.tsv', 'table3', 'Prot'), (X+'mcq.tsv', 'table1', 'Prot'), (I+'reinhold20.tsv', 'table2', 'Prot')):
    try: q = tab(f, n)
    except KeyError: q = tab(f)
    A = '_RA' if '_RA' in q else 'RAJ2000'; D = '_DE' if '_DE' in q else 'DEJ2000'; lg = q.get('logg', q.get('log(g)', None)); c = c if c in q else 'Per'; KR.append(np.c_[num(q[A]), num(q[D]), num(q[c]), num(q['Teff']) if 'Teff' in q else np.full(len(q[A]), np.nan), num(lg) if lg is not None else np.full(len(q[A]), np.nan)]); print(f.split('/')[-1], n, len(q[A]))
KR = np.concatenate(KR); KR = KR[np.isfinite(KR[:, :3]).all(1)]; s, i = cKDTree(U(KR[:, 0], KR[:, 1])).query(U(ra, de), distance_upper_bound=np.radians(4/3600)); h2 = np.isfinite(s)&~hit; Pr[h2] = KR[i[h2], 2]; Te[h2] = KR[i[h2], 3]; MG[h2] = np.where(KR[i[h2], 4] > 3.8, 4., np.where(np.isfinite(KR[i[h2], 4]), 0., 4.)); sp[h2] = 'Kepler'
seen = np.zeros(len(ra), bool); Z = [np.load(D4+'tars_%s.npz' % h, allow_pickle=True) for h in ('look', 'sealed')]; q = [(z['MG'] > 2.5)&(z['period'] > 4)&(z['period'] < 40)&(z['eccentricity_error'] < .1) for z in Z]; sr = np.concatenate([z['ra'][a] for z, a in zip(Z, q)]); sd = np.concatenate([z['dec'][a] for z, a in zip(Z, q)]); s, _ = cKDTree(U(sr, sd)).query(U(ra, de), distance_upper_bound=np.radians(4/3600)); seen = np.isfinite(s)
kk = tab(I+'kirk.tsv'); kl = np.loadtxt(D4+'kepler_eb.tsv'); kp = {int(a): (b, c) for a, b, c in zip(kk['KIC'], num(kk['_RA']), num(kk['_DE']))}; kx = np.array([kp[int(a)] for a in kl[:, 0] if int(a) in kp]); s, _ = cKDTree(U(kx[:, 0], kx[:, 1])).query(U(ra, de), distance_upper_bound=np.radians(4/3600)); seen |= np.isfinite(s)
prio = {n: i for i, n in enumerate(('APOGEE', 'LAMOST', 'SB9', 'TESS-EB', 'TESS-10K', 'ASAS-SN'))}; order = np.argsort([prio[a] for a in src], kind='stable'); v = U(ra, de); pairs = cKDTree(v).query_pairs(np.radians(4/3600)); rank = np.empty(len(ra), int); rank[order] = np.arange(len(ra)); dup = np.zeros(len(ra), bool)
for a, b in pairs: dup[a if rank[a] > rank[b] else b] = True          # one entry per star, velocities before eclipses
np.savez(X+'../third.npz', src=src, name=name, ra=ra, dec=de, P=Po, e=ec, ee=ee, Prot=Pr, spin=sp, Teff=Te, MG=MG, seen=seen, dup=dup)
ms = np.isfinite(Pr)&(MG > 2.5)&(Te > 5000)&(Te < 6900); print('\ncounts: orbits with a spin | sun-like | P 6-20 d and e .18-.62 | of these new stars')
for a in prio:
    w = (src == a)&~dup; f = (Po >= 6)&(Po < 20)&(ec > .18)&(ec < .62); print('%-8s %5d %5d %4d %4d   (TESS %d, Kepler/K2 %d) | median e error %.3f | new, any e P 6-20: %d'%(a, (w&np.isfinite(Pr)).sum(), (w&ms).sum(), (w&ms&f).sum(), (w&ms&f&~seen).sum(), (w&ms&f&~seen&(sp == 'TESS')).sum(), (w&ms&f&~seen&(sp == 'Kepler')).sum(), np.nanmedian(ee[w&ms&f]) if np.isfinite(ee[w&ms&f]).any() else np.nan, (w&ms&~seen&(Po >= 6)&(Po < 20)).sum()))
