"""TESS full-frame light curves (QLP, else TESS-SPOC) for the pool and the calibration stars: up to 6 sectors a star, stored as small npz (time, raw aperture flux, detrended flux, quality)."""
import sys, os, io, time, threading, urllib.request, urllib.parse, numpy as np
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from tess_stars2px import tess_stars2px_function_entry as t2p
S = 'PRIVATE/scratch/spin-steps/'; os.makedirs(S+'lc', exist_ok=True); L = threading.Lock(); last = [0.]
def get(u, to=40):
    with L: w = last[0]+.16-time.time(); time.sleep(max(w, 0)); last[0] = time.time()      # at most ~6 requests a second
    return urllib.request.urlopen(u, timeout=to).read()
def tic(ra, de):
    """nearest bright TIC star within 6 arcsec (TIC-8 at the Harvard VizieR mirror)"""
    q = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=IV/38/tic&-c=%.6f%%2b%.6f&-c.rs=8&-out=TIC&-out=Tmag&-out.max=5' % (ra, de) if de >= 0 else 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=IV/38/tic&-c=%.6f%.6f&-c.rs=8&-out=TIC&-out=Tmag&-out.max=5' % (ra, de)
    r = [l.split('\t') for l in get(q).decode().split('\n') if l and l[0] != '#']; r = [(float(b), int(a)) for a, b in (x[:2] for x in r if len(x) >= 2) if a.strip().isdigit() and b.strip()]; return min(r)[1] if r else 0
def urls(t, n):
    x = str(t).zfill(16); d = '/'.join((x[:4], x[4:8], x[8:12], x[12:])); b = 'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/'; return [b+f'qlp/s{n:04d}/{d}/hlsp_qlp_tess_ffi_s{n:04d}-{x}_tess_v01_llc.fits', b+f'tess-spoc/s{n:04d}/target/{d}/hlsp_tess-spoc_tess_phot_{x}-s{n:04d}_tess_v1_lc.fits']
def star(a):
    key, ra, de, t = a; o = S+'lc/%s.npz' % key
    if os.path.exists(o): return 1
    try:
        if not t: t = tic(ra, de)
        if not t: return 0
        sec = [int(s) for s in t2p(int(t), ra, de)[3] if 0 < s <= 96]; out = {}; miss = 0
        for n in sec:
            if len(out) >= 6 or (miss >= 4 and not out): break
            for u in urls(t, n):
                try: h = fits.open(io.BytesIO(get(u)))[1].data
                except Exception: h = None
                if h is not None:
                    c = h.columns.names; f = 'SAP_FLUX'; g = [x for x in ('KSPSAP_FLUX', 'PDCSAP_FLUX', 'DET_FLUX', 'SYS_RM_FLUX') if x in c]; out['s%d' % n] = np.c_[h['TIME'], h[f], h[g[0]] if g else h[f], h['QUALITY']].astype(float); break
            else: miss += 1
        np.savez_compressed(o, tic=t, **out); return 2 if out else 0
    except Exception as e: print(key, repr(e)[:120], flush=True); return -1
if __name__ == '__main__':
    J = []; z = np.load(S+'calib.npz'); J += [('c%03d' % i, float(a), float(b), 0) for i, (a, b) in enumerate(zip(z['ra'], z['dec']))]
    z = np.load(S+'pool.npz', allow_pickle=True); o = np.argsort(~z['eb'], kind='stable'); J += [('p%03d' % i, float(z['ra'][i]), float(z['dec'][i]), int(z['name'][i]) if z['src'][i] in ('TESS-EB', 'TESS-10K') else 0) for i in o]; t0 = time.time(); n = {}
    with ThreadPoolExecutor(5) as ex:
        for k, r in enumerate(ex.map(star, J)):
            n[r] = n.get(r, 0)+1
            if k % 40 == 0: print(k, len(J), n, round(time.time()-t0), flush=True)
    print('DONE', n, round(time.time()-t0))
