"""First look at R = P_orb/P_rot against eccentricity (look half)."""
import sys, numpy as np
H = 'PRIVATE/scratch/dr4-first-look/'
def hut(e): e2 = e*e; return (1+7.5*e2+45/8*e2**2+5/16*e2**3)/((1-e2)**1.5*(1+3*e2+3/8*e2**2))
def peri(e): return np.sqrt(1+e)/(1-e)**1.5
def load(half='look'):
    z = np.load(H+'spin_%s.npz' % half, allow_pickle=True); d = {k: z[k] for k in z.files}; d['R'] = d['period']/d['r_best_rotation_period']; d['MG'] = d['r_phot_g_mean_mag']+5*np.log10(np.maximum(d['r_parallax'], 1e-3)/100); d['col'] = d['r_phot_bp_mean_mag']-d['r_phot_rp_mean_mag']; return d
if __name__ == '__main__':
    d = load(); P, e, R, s = d['period'], d['eccentricity'], d['R'], d['solution_type']; print({x: (s == x).sum() for x in np.unique(s)})
    sb = np.isin(s, ['SB1', 'SB2', 'AstroSpectroSB1', 'EclipsingSpectroSB1', 'EclipsingSpectroSB2'])&(P < 60)&(P > 1); print('SB P 1-60 d', sb.sum())
    bins = np.r_[0, np.exp(np.arange(np.log(.25), np.log(8), .1)), 1e9]
    for lo, hi in ((0, .02), (.02, .05), (.05, .1), (.1, .15), (.15, .2), (.2, .3), (.3, .4), (.4, .5), (.5, .6), (.6, .8)):
        k = sb&(e >= lo)&(e < hi); x = R[k]; em = np.median(e[k]) if k.any() else 0
        h = np.histogram(x, bins)[0]; print('e %.2f-%.2f n=%d hut %.2f peri %.2f'%(lo, hi, k.sum(), hut(em), peri(em)));  print('   ', ' '.join('%.2f:%d'%(np.sqrt(bins[i]*bins[i+1]), h[i]) for i in range(1, len(h)-1)))
