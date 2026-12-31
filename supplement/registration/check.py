"""Compares the files here and in the supplement with the checksum records written when the checks were set.  usage: python registration/check.py   (from the supplement folder)"""
import hashlib, os, re
D = os.path.dirname(os.path.abspath(__file__)); U = os.path.dirname(D); h = lambda b: hashlib.sha256(b).hexdigest(); rd = lambda f: open(f, 'rb').read()
orig = {r[0]: r for r in (l.rstrip('\n').split('\t') for l in open(os.path.join(D, 'HASHES.tsv'), encoding='utf-8'))}; bad = 0
for f, r in orig.items():
    if f != 'file' and h(rd(os.path.join(D, f))) != r[2]: print('CHANGED AFTER PACKING', f); bad += 1
two = rd(os.path.join(D, 'PREREG2.md')); cut = [h(two[:two.index(m)].rstrip(b'\n') + b'\n') for m in (b'## Addendum,', b'## Second addendum')]      # the text as it stood before each addendum
for rec in ('PREDICTION.sha256', 'PREREG.sha256', 'PREREG2.sha256', 'PREREG3.sha256'):
    for l in open(os.path.join(D, rec), encoding='utf-8'):
        m = re.match(r'([0-9a-f]{64})  (\S+)', l)
        if not m: print('   ', l.strip()); continue
        s, n = m.groups(); b = os.path.basename(n); sub = 'first_checks' if rec == 'PREDICTION.sha256' else 'further_samples'; ways = [os.path.join(D, b), os.path.join(U, b), os.path.join(U, 'exploration', b)]; got = [h(rd(w)) for w in ways if os.path.exists(w)]; t = orig.get('programs/%s/%s' % (sub, b))
        if s in got: say = 'same file here'
        elif n == 'PREREG2.md' and s in cut: say = 'same as the text before the addendum'
        elif t and t[1] == s: say = 'same file here' if t[3] == 'no' else 'original had this checksum; here the name of a private folder is replaced'
        elif b == 'extern.py': say = 'first form, replaced 16 seconds later (class code in lower case); not kept'
        else: say = 'NOT FOUND'; bad += 1
        print('%-34s %-9s %s' % (n, s[:8], say))
print('all records accounted for' if not bad else '%d records not accounted for' % bad); raise SystemExit(bad > 0)
