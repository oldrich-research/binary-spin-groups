"""At what e does a star leave tread k?  Torque balance: r * X_k^2 = sum_{j>k} X_j^2 - sum_{j<k} X_j^2, where r = friction of the resonant (slow) component over the friction of the others (taken equal, constant Q).
r = 1 is plain constant Q. One r must give all jumps."""
import numpy as np
from tide_p import hansen
K = np.arange(-8, 60)
def need(e, k): X = hansen(e, K)**2; return (X[K > k].sum()-X[K < k].sum())/X[K == k][0]
if __name__ == '__main__':
    es = np.arange(.15, .75, .005); N = {k: np.array([need(e, k) for e in es]) for k in (2, 3, 4, 5, 6)}
    for r in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8): print('r=%.1f  star leaves tread k at e ='%r, {k: (round(float(np.interp(r, N[k], es)), 3) if N[k].max() > r else None) for k in N})
    for e, k in ((.33, 2), (.47, 3)): print('observed jump e=%.2f from tread k=%d needs r=%.2f'%(e, k, need(e, k)))
