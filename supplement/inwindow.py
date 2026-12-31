"""Shares and fractions of the mixture INSIDE the window 0.18 < e < 0.62, 0.85 < R < 3.4.  In a range of e the five fractions before the cut, p_i, are free (maximum likelihood, EM; positions, slopes and widths of branches.json kept).  Component i has the probability Z_i(e) to fall into the window; the fraction inside is the mean of p_i Z_i / sum_j p_j Z_j over the stars of the range.  Errors: 400 resamplings of the stars of the range, everything repeated.  These are soft estimates of a mixture, not counts of members."""
import numpy as np
import spinladder as S, branches as B
def em(D, Z, p, it=400):
    for _ in range(it):
        r = p[:, None] * D; r /= r.sum(0); N = (p[:, None] * Z).sum(0); w = r.sum(1) + (p[:, None] * (1 - Z) / N).sum(1); q = w / w.sum()
        if np.abs(q - p).max() < 1e-7: return q
        p = q
    return p
def inside(p, Z): f = p[:, None] * Z; return (f / f.sum(0)).mean(1)
def fractions(q, e, y, bins, n=400, seed=1):
    """list of (e_min, e_max, stars, shares of the three groups, errors, fraction of the stars in the groups, error, fraction before the cut, floor)"""
    rng = np.random.default_rng(seed); D, Z, F = B.parts('branches', q, e, y); out = []
    for lo, hi in bins:
        k = np.where((e >= lo) & (e < hi))[0]
        if len(k) < 5: out.append((lo, hi, len(k), [np.nan] * 3, [np.nan] * 3, np.nan, np.nan, np.nan, np.nan)); continue
        g = lambda i: em(D[:, i], Z[:, i], F[:, i].mean(1) * .5 + .1); p = g(k); f = inside(p, Z[:, k]); R = [(lambda i: inside(g(i), Z[:, i]))(rng.choice(k, len(k))) for _ in range(n)]; R = np.array(R); s = lambda v: v[:3] / max(v[:3].sum(), 1e-12); out.append((lo, hi, len(k), s(f), np.array([s(v) for v in R]).std(0), f[:3].sum(), R[:, :3].sum(1).std(), p[:3].sum(), f[4]))
    return out
def whole(q, e, y): D, Z, F = B.parts('branches', q, e, y); return F.mean(1), (F * Z / (F * Z).sum(0)).mean(1)
