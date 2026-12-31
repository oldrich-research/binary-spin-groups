"""Tables of other owners.  Some of them may not be passed on with this supplement; `python fetch_tables.py` gets them from their owners into input/.  Every program runs without them and says which numbers it skips."""
import os
import numpy as np
import spinladder as S

def fetched(name):
    f = os.path.join(S.HERE, 'input', name); return np.genfromtxt(f, delimiter='\t', names=True, dtype=None, encoding='utf-8') if os.path.exists(f) else None
def skip(what): print('skipped, needs fetch_tables.py: ' + what)
def rows(t, cols): return [tuple(x[c] for c in cols) for x in t]
def other_orbits():
    """orbits not from Gaia ('primary') and Gaia orbits with rotation periods from other surveys ('secondary'), in the order of the original table (resampling depends on it); second value: complete, that is with the fetched part"""
    a, b, c = S.table('other_orbits.tsv'), S.table('gaia_orbits_other_spins.tsv'), fetched('other_orbits_rest.tsv'); n = a.dtype.names; r = [] if c is None else rows(c, n); per = {(x[1], str(x[2])): x for x in r}
    f = lambda t: [per.get((x[1], str(x[2])), x) for x in rows(t, n)]; a = f(a); i = max(k for k, x in enumerate(a) if x[1] == 'LAMOST') + 1; r = a[:i] + [x for x in r if x[1] == 'SB9'] + a[i:] + f(b)
    d = [('set', 'U9'), ('orbit', 'U9'), ('name', 'U24'), ('ra_deg', float), ('dec_deg', float), ('P_orb_d', float), ('e', float), ('P_rot_d', float), ('spin_from', 'U18'), ('R', float)]
    t = np.array(r, dtype=d); return t[np.isfinite(t['P_rot_d'])], c is not None
