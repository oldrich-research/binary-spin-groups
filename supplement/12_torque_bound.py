"""Smallest torque of an aligned quadrupole tide (m = 2) on a star with spin Omega = R n in an orbit of eccentricity e, for every response that is the same function of frequency for all components, positive for positive frequency, odd, and changes with frequency by no more than |d ln D/d ln omega| <= s.
Torque = sum_j W_j D(j n - 2 Omega), W_j = X_j^(-3,2)(e)^2; |D| = 1 at the slowest component.  Going inwards from the fastest component, the smallest possible remaining sum is homogeneous in its first magnitude, so the recursion below is exact for the finite set of components.  A positive value: no such response gives a stationary spin by itself."""
import json
import numpy as np
from scipy.optimize import brentq
import spinladder as S, branches as B
def bound(e, R, s=1., jmax=89):
    k = np.abs(S.J) <= jmax; w = S.hansen2(e)[k]; y = (S.J - 2 * R)[k]; o = np.argsort(np.abs(y)); x = np.abs(y[o]); a = w[o] * np.sign(y[o]); t = a[-1]
    for i in range(len(o) - 2, -1, -1): t = a[i] + t * (x[i + 1] / x[i]) ** (-s if t >= 0 else s)
    return t
q = np.array(json.load(open('branches.json'))['branches both']['q']); C3 = lambda e: np.exp(q[2] + q[8] * (e - B.C[2]))
print('fitted centre of the third branch at e = 0.535: R = %.4f, smallest torque %+.4f (components up to |j| = 30: %+.4f), smallest s that allows zero %.2f' % (C3(.535), bound(.535, C3(.535)), bound(.535, C3(.535), 1., 30), brentq(lambda s: bound(.535, C3(.535), s), 0, 18)))
print('fixed R = 2.26, e = 0.535: %+.4f, smallest s %.2f' % (bound(.535, 2.26), brentq(lambda s: bound(.535, 2.26, s), 0, 18)))
g = np.linspace(.50, .58, 81); v = [bound(e, C3(e)) for e in g]; print('along the fitted centre, e = 0.50 to 0.58: %+.3f to %+.3f' % (min(v), max(v)))
