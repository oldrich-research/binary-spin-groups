"""Gets the tables that this supplement may not pass on from the VizieR service (CDS Strasbourg; mirror at the CfA) and builds from them the files in input/ that the programs read.
Owners: Santos et al. 2019, 2021; McQuillan et al. 2014; Lurie et al. 2017; Kjurkchieva et al. 2017 (AAS journals); Windemuth et al. 2019 (MNRAS); SB9 (Pourbaix et al. 2004).  Their terms hold for what is fetched.
usage: python fetch_tables.py        (standard library and numpy; about 25 MB, a minute or two; repeats nothing that is already in input/raw/)"""
import os, sys, urllib.request
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); RAW = os.path.join(HERE, 'input', 'raw'); os.makedirs(RAW, exist_ok=True)
HOSTS = ('https://vizier.cds.unistra.fr', 'https://vizier.cfa.harvard.edu')
SRC = dict(santos19=('J/ApJS/244/21', 'table3', 15000), santos21=('J/ApJS/255/17', 'table1', 35000), mcquillan14=('J/ApJS/211/24', 'table1', 30000), lurie17=('J/AJ/154/250', 'table2', 2000), windemuth19=('J/MNRAS/489/1644', '', 700), kjurkchieva17=('J/AJ/154/105', 'targets', 500), sb9=('B/sb9', '', 4000))
def get(key):
    cat, tab_, least = SRC[key]; f = os.path.join(RAW, key + '.tsv')
    if os.path.exists(f): return open(f, encoding='utf-8', errors='replace').read()
    for h in HOSTS:
        u = '%s/viz-bin/asu-tsv?-source=%s&-out.max=unlimited&-out.all' % (h, cat + ('/' + tab_ if tab_ else ''))
        try: x = urllib.request.urlopen(u, timeout=300).read().decode('utf-8', 'replace')
        except Exception as e: print('  %s: %s' % (h, e)); continue
        n = sum(1 for l in x.split('\n') if l and l[0] != '#')
        if x.startswith('#') and n >= least: open(f + '.part', 'w', encoding='utf-8').write(x); os.replace(f + '.part', f); print('%-14s %s  %d lines from %s' % (key, cat, n, h)); return x
        print('  %s: no complete table (%d lines)' % (h, n))
    sys.exit('could not fetch %s; nothing was built' % cat)
def tab(x, name):                                                       # one table of an asu-tsv answer -> dict of string arrays
    L = x.split('\n'); i = 0; cur = ''
    while i < len(L):
        if L[i].startswith('#Name:'): cur = L[i].split()[1]
        if L[i] and L[i][0] != '#':
            H = L[i].split('\t'); j = i + 3; R = []
            while j < len(L) and L[j] and L[j][0] != '#': R.append(L[j].split('\t')); j += 1
            if cur.endswith(name) and len(H) > 1: R = [r for r in R if len(r) == len(H)]; return {h: np.array([r[k].strip() for r in R]) for k, h in enumerate(H)}
            i = j; continue
        i += 1
    raise KeyError(name)
def num(a): return np.array([float(x) if x not in ('', '-', '~') else np.nan for x in a])
def unit(a, d): a, d = np.radians(a), np.radians(d); return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
def near(ra, dec, q, value, sec=3.2):                                   # value of the nearest star of table q within sec arcsec, else nan
    p, c = unit(num(q['_RA']), num(q['_DE'])), unit(np.atleast_1d(ra), np.atleast_1d(dec)); o = np.argsort(p[:, 2]); p, v = p[o], num(q[value])[o]; s = np.radians(sec / 3600); out = np.full(len(c), np.nan); key = np.zeros(len(c), int); lo, hi = np.searchsorted(p[:, 2], c[:, 2] - s), np.searchsorted(p[:, 2], c[:, 2] + s)
    for i, (a, b) in enumerate(zip(lo, hi)):
        if b > a:
            d = ((p[a:b] - c[i]) ** 2).sum(1); d[~np.isfinite(v[a:b])] = 9; k = d.argmin()
            if d[k] < s * s: out[i] = v[a + k]; key[i] = int(q['KIC'][o[a + k]]) if 'KIC' in q else 0
    return out, key
def own(name): return np.genfromtxt(os.path.join(HERE, name), delimiter='\t', names=True, dtype=None, encoding='utf-8')
def write(name, head, rows): f = os.path.join(HERE, 'input', name); open(f, 'w', encoding='utf-8').write('\t'.join(head) + '\n' + ''.join('\t'.join(str(v) for v in r) + '\n' for r in rows)); print('built input/%s, %d rows' % (name, len(rows)))
if __name__ == '__main__':
    X = {k: get(k) for k in SRC}; s19, s21, mcq = tab(X['santos19'], 'table3'), tab(X['santos21'], 'table1'), tab(X['mcquillan14'], 'table1')
    t = own('tess_periods_kepler_field.tsv'); a, ka = near(t['ra_deg'], t['dec_deg'], s21, 'Prot'); b, kb = near(t['ra_deg'], t['dec_deg'], s19, 'Prot'); p, k = np.where(np.isfinite(a), a, b), np.where(np.isfinite(a), ka, kb)
    write('periods_tess_kepler.tsv', ('KIC', 'P_rot_TESS_d', 'P_rot_Kepler_d'), [(i, x, y) for i, x, y in zip(k, t['P_rot_TESS_d'], p) if np.isfinite(y)])
    t = own('recovery_kepler_field.tsv'); a, b = near(t['ra_deg'], t['dec_deg'], s19, 'Prot')[0], near(t['ra_deg'], t['dec_deg'], s21, 'Prot')[0]; write('recovery_kepler.tsv', ('source_id', 'P_orb_d', 'P_rot_other_d', 'catalogue', 'in_TARS'), [(i, q, x if np.isfinite(x) else y, 'Santos2019' if np.isfinite(x) else 'Santos2021', n) for i, q, x, y, n in zip(t['source_id'], t['P_orb_d'], a, b, t['in_TARS'])])
    # Kepler eclipsing binaries of class SP: periods of Lurie et al. (P1min, else the autocorrelation period), e of Windemuth et al., else Kjurkchieva et al.
    L, W, K = tab(X['lurie17'], 'table2'), {}, tab(X['kjurkchieva17'], 'targets')
    for n in ('table2', 'table3', 'table4', 'table5', 'table6', 'table7'):
        try: w = tab(X['windemuth19'], n)
        except KeyError: continue
        if 'ecosw' in w: W.update({int(i): np.hypot(x, y) for i, x, y in zip(w['ID' if 'ID' in w else 'KIC'], num(w['esinw']), num(w['ecosw']))})
    ke = dict(zip(K['KIC'].astype(int), num(K['e']))); pr = np.where(np.isfinite(num(L['P1min'])), num(L['P1min']), num(L['PACF'])); po = num(L['Porb']); kic = L['KIC'].astype(int); e = np.array([W.get(i, ke.get(i, np.nan)) for i in kic]); R = po / pr
    c = (np.char.upper(L['Class']) == 'SP') & np.isfinite(e) & np.isfinite(R) & (po >= 4) & (po < 25) & (e >= .10) & (R > .6) & (R < 4); i = np.where(c)[0]; i = i[np.argsort(e[i])]; write('kepler_eclipsing.tsv', ('KIC', 'P_orb_d', 'P_rot_d', 'e', 'R'), [(kic[j], '%.4f' % po[j], '%.4f' % pr[j], '%.4f' % e[j], '%.4f' % R[j]) for j in i])
    # rest of the other orbits: SB9 orbits with our own TESS periods; periods of McQuillan et al. for five binaries
    B, M = tab(X['sb9'], 'orbits'), tab(X['sb9'], 'main'); orb = {(s, o): (float(p), float(x)) for s, o, p, x in zip(B['Seq'], B['o'], B['Per'], B['e']) if p and x}; main = {s: (r, d, sp) for s, r, d, sp in zip(M['Seq'], M['RAJ2000'], M['DEJ2000'], M['Sp1'])}; rest = []; types = []
    sexa = lambda r, d: (15 * sum(float(v) / f for v, f in zip(r.split(), (1, 60, 3600))), (-1 if d.startswith('-') else 1) * sum(abs(float(v)) / f for v, f in zip(d.split(), (1, 60, 3600))))
    for x in own('sb9_own_periods.tsv'): p, ec = orb[str(x['SB9']), str(x['orbit'])]; r, d, sp = main[str(x['SB9'])]; r, d = sexa(r, d); rest.append(('primary', 'SB9', 'SB9-%d' % x['SB9'], '%.5f' % r, '%.5f' % d, '%.5f' % p, '%.4f' % ec, '%.4f' % x['P_rot_this_work_d'], 'this work (TESS)', '%.4f' % (p / x['P_rot_this_work_d']))); types.append((x['SB9'], sp or 'unknown', '%.2f' % ec, '%.3f' % (p / x['P_rot_this_work_d'])))
    left = []                                                               # the seven SB9 systems left out of the test, with the periods of the TESS survey
    for x in own('sb9_left_out.tsv'): p, ec = orb[str(x['SB9']), str(x['orbit'])]; left.append((x['SB9'], '%.5f' % p, '%.4f' % ec, '%.4f' % x['P_rot_TESS_survey_d'], '%.4f' % (p / x['P_rot_TESS_survey_d'])))
    write('sb9_left_out.tsv', ('SB9', 'P_orb_d', 'e', 'P_rot_d', 'R'), left)
    first = []                                                              # SB9 systems with periods of the TESS survey, the comparison made before that test
    for x in own('sb9_survey_periods.tsv'): p, ec = orb[str(x['SB9']), str(x['orbit'])]; first.append((x['SB9'], '%.5f' % p, '%.4f' % ec, '%.4f' % x['P_rot_TESS_survey_d'], '%.4f' % (p / x['P_rot_TESS_survey_d']), x['in_search_half']))
    write('sb9_survey_periods.tsv', ('SB9', 'P_orb_d', 'e', 'P_rot_d', 'R', 'in_search_half'), first)
    for f in ('other_orbits.tsv', 'gaia_orbits_other_spins.tsv'):
        for x in own(f):
            if x['spin_from'] == 'McQuillan2014': v = near(x['ra_deg'], x['dec_deg'], mcq, 'Prot')[0][0]; rest.append(tuple(x[c] for c in ('set', 'orbit', 'name', 'ra_deg', 'dec_deg', 'P_orb_d', 'e')) + ('%.4f' % v, 'McQuillan2014', '%.4f' % (x['P_orb_d'] / v)))
    write('other_orbits_rest.tsv', ('set', 'orbit', 'name', 'ra_deg', 'dec_deg', 'P_orb_d', 'e', 'P_rot_d', 'spin_from', 'R'), rest); write('sb9_types.tsv', ('SB9', 'spectral_type', 'e', 'R'), types)
