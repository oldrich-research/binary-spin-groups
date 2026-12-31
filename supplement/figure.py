"""Fig. 1, vector PDF. (a) main sample with the three branches; (b) further samples with the same branches; (c) shares of the three groups against e (shares.json).
usage: figure.py OUTPUT.pdf   (needs matplotlib)"""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import spinladder as S, branches as B, tables as T

plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'cm', 'axes.linewidth': .6, 'pdf.fonttype': 42})
RED, BLUE, GREEN, OCHRE = '#b5323c', '#24557f', '#1b7f5c', '#c07a14'; COL = (BLUE, GREEN, OCHRE)
q = np.array(json.load(open('branches.json'))['branches both']['q']); G = json.load(open('shares.json')); x = np.linspace(.001, .66, 300); xb = np.linspace(.18, .62, 200); P = B.shares('branches', q, xb)
fig, ax = plt.subplots(1, 3, figsize=(7.1, 3.35)); plt.subplots_adjust(left=.062, right=.99, bottom=.31, top=.93, wspace=.36); LEG = dict(loc='upper left', fontsize=7, frameon=False, handlelength=1.6, borderaxespad=0, borderpad=0, labelspacing=.3, handletextpad=.5, bbox_to_anchor=(0, -.215))
def frame(a, title):
    a.plot(x, S.hut(x), '--', c='.35', lw=.9, label='constant time lag')
    for k in range(3): r = np.exp(q[k] + q[6 + k] * (xb - B.C[k])); a.plot(xb, np.where(P[k] > .1, r, np.nan), '-', c=RED, lw=1.7, label='three groups' if k == 0 else None)
    a.set_yscale('log'); a.set_ylim(.8, 3.4); a.set_xlim(0, .66); a.set_yticks([.8, 1, 1.5, 2, 2.5, 3]); a.yaxis.set_major_formatter(FormatStrFormatter('%g')); a.minorticks_off(); a.set_xlabel('eccentricity $e$'); a.set_title(title, fontsize=8, loc='left')
s = S.table('stars.tsv'); ax[0].scatter(s['e'], s['P_orb_d'] / s['P_rot_d'], s=1.6, c=BLUE, lw=0, alpha=.7); frame(ax[0], '(a) main sample'); ax[0].set_ylabel('$R=P_{\\rm orb}/P_{\\rm rot}$', labelpad=1); ax[0].legend(**LEG)
frame(ax[1], '(b) further samples'); H = []
for fn, c, lab in (('fourth_sample.tsv', '.45', 'new stars, first set'), ('fifth_sample.tsv', '#a9b7c6', 'new stars, second set')):
    if os.path.exists(fn): t = S.table(fn); H.append(ax[1].scatter(t['e'], t['P_orb_d'] / t['P_rot_d'], s=2.4, c=c, lw=0, label=lab, zorder=1))
t, full = T.other_orbits(); w = t['set'] == 'primary'; H.append(ax[1].scatter(t['e'][w], t['R'][w], s=9, marker='s', facecolors='none', edgecolors=GREEN, lw=.7, label='orbits not from $Gaia$', zorder=4))
t = T.fetched('kepler_eclipsing.tsv')
if not full: T.skip('the green squares of SB9 and McQuillan et al. 2014 and all black points of Fig. 1(b)')
if t is not None: H.append(ax[1].scatter(t['e'], t['R'], s=8, c='k', lw=0, label='$Kepler$ eclipses', zorder=5))
ax[1].legend(handles=H, **{**LEG, 'handlelength': 1.})
a = ax[2]
for k in range(3):
    a.plot(xb, P[k], '-', c=COL[k], lw=1.2)
    for name, mk, off, full in (('main sample', 'o', 0, True), ('new stars', 's', .006, False), ('new stars, second set', '^', -.006, False)):
        if name in G: r = [v for v in G[name] if np.isfinite(v[3][0])]; a.errorbar([(v[0] + v[1]) / 2 + off for v in r], [v[3][k] for v in r], yerr=[v[4][k] for v in r], fmt=mk, ms=3.6, c=COL[k], mfc=COL[k] if full else 'w', mew=.7, elinewidth=.6)
for k, (u, v) in enumerate(((.182, 1.04), (.435, .93), (.622, 1.10))): a.text(u, v, 'group %d' % (k + 1), color=COL[k], fontsize=7, ha=('left', 'center', 'right')[k])
a.set_ylim(-.05, 1.2); a.set_yticks([0, .2, .4, .6, .8, 1]); a.set_xlim(.17, .63); a.set_xlabel('eccentricity $e$'); a.set_ylabel('share among the three groups', labelpad=1); a.set_title('(c) shares of the groups', fontsize=8, loc='left')
h = [plt.Line2D([], [], marker=m, c='.3', mfc=f, ls='', ms=3.6, label=l) for m, f, l, n in (('o', '.3', 'main sample', 'main sample'), ('s', 'w', 'new stars, first set', 'new stars'), ('^', 'w', 'new stars, second set', 'new stars, second set')) if n in G]; a.legend(handles=h, **{**LEG, 'handlelength': 1.})
plt.savefig(sys.argv[1]); print('ok')
