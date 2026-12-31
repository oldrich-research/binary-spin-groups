"""The strict acceptance rule applied to the columns of the shipped target lists must return exactly the accepted binaries: 370 and 271, of these 354 and 251 in the likelihood box.  Also: the cuts of the target selection hold for the printed columns, and the lists of accepted binaries agree with the target lists in every column.  Stops with an error if anything differs."""
import numpy as np
import spinladder as S
for name, want, ee in (('fourth', (2380, 370, 354), (0, .05)), ('fifth', (2040, 271, 251), (.05, .08))):
    t, a = S.table(name + '_targets.tsv'), S.table(name + '_sample.tsv'); P = t['P_rot_d']
    ok = np.isfinite(P) & (t['power'] > .35) & (P < 13) & (t['n_sectors'] >= 2) & (t['sectors_agreeing'] >= .6) & (t['rms'] > 7e-4); box = ok.copy(); box[ok] = S.window(t['e'][ok], np.log(t['P_orb_d'][ok] / P[ok]))
    assert (len(t), ok.sum(), box.sum()) == want, (name, len(t), ok.sum(), box.sum())
    assert (ok == (t['accepted'] == 1)).all() and (box == (t['in_window'] == 1)).all(), name + ': marks differ from the rule'
    assert all((t[c][ok] == a[c]).all() for c in t.dtype.names), name + ': the list of accepted binaries differs from the target list'
    cut = (t['P_orb_d'] >= 6) & (t['P_orb_d'] < 20) & (t['e'] > .18) & (t['e'] < .62) & (t['e_err'] >= ee[0]) & (t['e_err'] < ee[1]) & (t['Teff'] >= 5000) & (t['Teff'] < 6900) & (t['M_G'] > 2.5) & (t['G'] < 13.3) & (t['parallax_mas'] < 2.05); assert cut.all(), (name, 'cuts fail for', (~cut).sum())
    assert np.allclose(t['R'][ok], t['P_orb_d'][ok] / P[ok], rtol=1e-12); print('%s sample: targets %d, accepted %d, in the box %d; identical to the marks and to the list of accepted binaries; smallest accepted power %.10f' % (name, *want, t['power'][ok].min()))
