"""The queries to the Gaia archive behind all Gaia rows of this supplement, and how the tables were made from them.
usage: python gaia_queries.py show | run [PART]     run: writes input/gaia/orbits_PP.csv (33 parts) and rotation_PP.csv (500 stars in a part), one request at a time; with PART only that part of the orbits, as a try.  Use an empty input/gaia directory: part files that exist are reused without a check.
The rotation periods are asked for the orbits with the cuts of gaia_photometric only, by identifier: the join of all orbits with the rotation table, by which we had asked first (24 parts), often runs into the archive's time limit.
The archive returns at most 50,000 rows and does not say when it cuts an answer.  So every part that this program fetches is compared with the count(*) of the same query, and the program stops if they differ or a part reaches the limit; at the end the orbits with the cuts in period, error of e and temperature are compared with the archive (28,032 on 28 December 2026).
When the tables of this supplement were made the orbits were asked in 16 parts without this check, and the last part (source_id mod 33 = 30, 31, 32) was cut at 50,000 of 56,252 rows.  Missing in stars, stars_full_precision, main_parents, the targets, recovery and gaia_orbits_other_spins: those 6,252 orbits, 249 of them with the cuts named above.  gaia_photometric, no_parallax, cut_query and missed_main were made later from the complete answers.

From the answers to the tables:
 M_G = phot_g_mean_mag - ag + 5 log10(parallax/100), ag = 0 where it is missing, parallax in mas.
 stars, stars_full_precision   orbits matched with the TESS All-Sky Rotation Survey (doi:10.5281/zenodo.19917941) within 4 arcsec and 0.4 mag in G; period 6-20 d, eccentricity_error < 0.05, teff 5000-6900 K, M_G > 2.5; rotation period = adopted_period of the survey.
     To reproduce stars, use unrounded M_G and the printed precision of the orbital period, eccentricity error and temperature; on the full values one star less (5000 K) and four more (error of e 0.05) pass.
     half: 'look' if the first byte of sha256(source_id as text) is below 128, else 'aside'.
 main_parents    the same cuts without the match, parallax > 2.05 mas, eccentricity 0.10-0.62.
 fourth_targets  the same cuts, eccentricity 0.18-0.62, parallax < 2.05 mas, G < 13.3, no match in the survey; without the stars of gaia_orbits_other_spins (by identifier) and without positions within 4 arcsec of the list for which we had sought periods before.  Overlap with other comparisons is possible.
 fifth_targets   as fourth_targets, but eccentricity_error 0.05-0.08, and without fourth_targets.   *_sample: the accepted ones (18_check_tables.py).
 gaia_photometric   the cuts of stars, eccentricity 0.18-0.60, with best_rotation_period of the second query above zero; P_rot_TESS_d from the survey, matched as for stars.
 missed_main     the binaries among the missing orbits that pass the cuts of stars.   cut_query   all orbits of the cut part with 6-20 d, eccentricity_error < 0.05, teff 5000-6900 K; received = 0: missing.
 no_parallax     orbits with the same three cuts and an empty parallax.
 recovery_k2, recovery_kepler_field   orbits with parallax > 2.05 mas and teff 5000-6900 K that have a rotation period from K2 or Kepler within 3 arcsec.
 gaia_orbits_other_spins   the cuts of stars, eccentricity 0.18-0.62, no TESS period, a rotation period from K2, Kepler, ASAS-SN or ZTF within 3 arcsec.
 calibration     150 stars drawn from the main sample (positions from Gaia); 147 could be measured."""
import csv, math, os, re, sys, time, gzip, urllib.error, urllib.parse, urllib.request
TAP = 'https://gea.esac.esa.int/tap-server/tap/async'
TYPES = "('SB1','SB2','AstroSpectroSB1','AstroSpectroSB2','EclipsingSpectroSB1','EclipsingSpectroSB2')"
ORBITS = """select o.source_id, o.solution_type, o.period, o.period_error, o.eccentricity, o.eccentricity_error, g.ra, g.dec, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.teff, g.logg, g.ag, g.ruwe
from gaiadr4.nss_two_body_orbit o join gaiadr4.gaia_source g on g.source_id = o.source_id
where o.solution_type in %s and mod(o.source_id, {m}) >= {a} and mod(o.source_id, {m}) < {b}""" % TYPES
ROTATION = """select r.source_id, r.best_rotation_period, r.best_rotation_period_error, r.num_valid_segments
from gaiadr4.vari_rotation_modulation r
where r.source_id in ({ids})"""
CUTS = ORBITS.split('where')[1].split(' and mod')[0] + ' and o.period >= 6 and o.period < 20 and o.eccentricity_error < 0.05 and g.teff >= 5000 and g.teff < 6900'
LIMIT = 50000
def part(k): return ORBITS.format(m=33, a=k, b=k + 1)                                      # 33 parts: the classes of source_id mod 33
def count(q): return int(ask('select count(*) as n from' + q.split('from', 1)[1]).split()[1])
class Stay(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *a, **k): return None
def ask(q):
    d = urllib.parse.urlencode(dict(PHASE='RUN', REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q)).encode()
    try: job = urllib.request.build_opener(Stay).open(TAP, d, timeout=60).headers['Location']
    except urllib.error.HTTPError as e:
        if e.code not in (302, 303): raise
        job = e.headers['Location']
    while True:
        time.sleep(3); p = urllib.request.urlopen(job + '/phase', timeout=60).read().decode().strip()
        if p in ('ERROR', 'ABORTED'): raise OSError(re.sub(r'<[^>]+>', ' ', urllib.request.urlopen(job + '/error', timeout=60).read().decode())[:400])
        if p == 'COMPLETED': x = urllib.request.urlopen(job + '/results/result', timeout=900).read(); return (gzip.decompress(x) if x[:2] == b'\x1f\x8b' else x).decode()
def rows(x): return x.count('\n') - 1
def again(f, *a):
    for t in range(5):
        try: return f(*a)
        except OSError as e: print('  archive:', e, flush=True); time.sleep(20 * (t + 1))
    sys.exit('the archive does not answer')
def get(f, q):                                                          # one part, kept only if it is complete
    if os.path.exists(f): return
    c = again(count, q); x = again(ask, q); print(os.path.basename(f), rows(x), 'rows, count(*)', c, flush=True)
    if rows(x) != c or c >= LIMIT: sys.exit('stopped: this part is not complete')
    open(f, 'w', encoding='utf-8').write(x)
def cuts(r): return 6 <= num(r['period']) < 20 and num(r['eccentricity_error']) < .05 and 5000 <= num(r['teff']) < 6900
def bright(r): return num(r['phot_g_mean_mag']) - (num(r['ag']) if num(r['ag']) == num(r['ag']) else 0) + 5 * math.log10(num(r['parallax']) / 100) > 2.5 if num(r['parallax']) > 0 else False
def num(v): return float(v) if v not in ('', 'null') else float('nan')
if __name__ == '__main__':
    if sys.argv[1:2] != ['run']: print(ORBITS.format(m='33', a='k', b='k+1'), '\n   k = 0 to 32\n'); print(ROTATION.format(ids='500 identifiers')); sys.exit()
    D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'input', 'gaia'); os.makedirs(D, exist_ok=True); one = sys.argv[2:3]
    for k in ([int(one[0])] if one else range(33)): get(os.path.join(D, 'orbits_%02d.csv' % k), part(k))
    if one: sys.exit()
    R = [r for k in range(33) for r in csv.DictReader(open(os.path.join(D, 'orbits_%02d.csv' % k), encoding='utf-8')) if cuts(r)]; c = again(count, ORBITS.split('where')[0] + 'where' + CUTS); print('orbits with the cuts in period, error of e and temperature: %d, archive: %d; without a parallax: %d' % (len(R), c, sum(num(r['parallax']) != num(r['parallax']) for r in R)), flush=True)
    if len(R) != c: sys.exit('stopped: the parts together are not complete')
    I = [r['source_id'] for r in R if bright(r) and .18 <= num(r['eccentricity']) < .60]; n = 0
    for k in range(0, len(I), 500): f = os.path.join(D, 'rotation_%02d.csv' % (k // 500)); get(f, ROTATION.format(ids=','.join(I[k:k + 500]))); n += sum(num(r['best_rotation_period']) > 0 for r in csv.DictReader(open(f, encoding='utf-8')))
    print('stars of gaia_photometric: %d' % n)
