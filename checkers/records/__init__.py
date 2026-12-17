"""The record sets and their first failures. For each set we know the bases, the bound and its two factors; the bound is the
first composite that passes every base (the first failure).
- Sets with base 2 (k = 4, 5, 6): every composite passing base 2 is in the published Feitsma-Galway list of base-2 strong
  pseudoprimes below 2^64 (sha256 pinned). The scan streams the list and stops at the largest bound: no entry below a bound
  passes every base, and the bound is listed (~10 s incl. the sha256).
- The 3-base set (no base 2) is checked by the exhaustive search in checkers/sw. count3() here is an optional second check:
  count every odd n < bound passing all bases (passers.c count) and compare with pi(bound - 1) - 1: equality means no
  composite passes (~3 h on 16 threads)."""
import hashlib, os, subprocess, tempfile, time
from pathlib import Path
from checkers.numtheory import is_prime, sprp

RECORDS = {
    3: dict(bases=[13094253581391855527, 2633707926855447135, 12901507009591778],
            bound=600974188237, factors=(387613, 1550449), published=350269456337, pi_below=23043425543),
    4: dict(bases=[2, 659769005588302215, 5514091171170680293, 9973587771049086225],
            bound=101330941484033, factors=(5811797, 17435389), published=55245642489451),
    5: dict(bases=[2, 10677911659644103935, 1898072438816190325, 11884248067641228081, 1683337498813110925],
            bound=15022737452478367, factors=(61283639, 245134553), published=7999252175582851),
    6: dict(bases=[2, 10589073418237428060, 7254677626861446925, 2546357707561033125, 11649433929260437701, 17624864381506289305],
            bound=1544242304569884481, factors=(717459013, 2152377037), published=585226005592931977),
}
FEITSMA_SHA256 = '3bf87f9a7fb5f64d0635534bdaee2b1e494f76d85596dcca678dc13e91cd6302'
SRC = Path(__file__).resolve().parent / 'passers.c'


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 22), b''):
            h.update(chunk)
    return h.hexdigest()


def build(out_dir):
    exe = Path(out_dir) / 'passers'
    subprocess.run(['gcc', '-O3', '-march=native', '-fopenmp', str(SRC), '-o', str(exe)], check=True, capture_output=True)
    return exe


def boundary(k, r):
    """the bound itself: the product of its two prime factors, passing every base of the set"""
    p, q = r['factors']; n = r['bound']
    ok = p * q == n and is_prime(p) and is_prime(q) and all(sprp(n, b) for b in r['bases']) and all(0 < b < 2 ** 64 for b in r['bases'])
    return ok, f'bound {n} = {p} x {q}, prime factors, passes every base: {ok}'


def feitsma(exe, FEITSMA, records=RECORDS):
    """sets with base 2: no list entry below the bound passes every base; the bound is listed"""
    FEITSMA = Path(FEITSMA)
    h = sha256(FEITSMA)
    if h != FEITSMA_SHA256:
        print(f'FAIL Feitsma list sha256 {h} != pinned {FEITSMA_SHA256}'); return False
    src = (FEITSMA, 'txt')
    sets = [f"{k}:{r['bound']}:{','.join(map(str, r['bases']))}" for k, r in records.items() if r['bases'][0] == 2]
    out = subprocess.run([str(exe), 'first', str(src[0]), src[1], *sets], capture_output=True, text=True, check=True).stdout
    ok = True
    for line in out.splitlines():
        _, k, _, rows, _, first, _, listed = line.split(); k, rows, first, listed = int(k), int(rows), int(first), int(listed)
        bok, bmsg = boundary(k, records[k])
        good = first == 0 and listed == 1 and bok
        ok &= good
        print(f"{'PASS' if good else 'FAIL'} {k}-base record: {rows:,} base-2 pseudoprimes below the bound ({src[0].name}): "
              f"{'none passes every base' if first == 0 else 'EARLY PASSER ' + str(first)}; bound listed: {bool(listed)}; {bmsg}")
    return ok


KNOWN_SETS = {'2': ([2], 2047), '2,3': ([2, 3], 1373653), '2,3,5': ([2, 3, 5], 25326001), 'record-4': (RECORDS[4]['bases'], RECORDS[4]['bound'])}


def first_failures(exe, FEITSMA, sets):
    """{label: bases (base 2 among them)} -> {label: the first composite below 2^64 passing every base, or None}: one pass over the
    Feitsma-Galway list (every composite passing base 2 is in it), each answer re-checked here in Python (strong tests, not prime)"""
    if sha256(FEITSMA) != FEITSMA_SHA256: raise RuntimeError(f'{FEITSMA}: sha256 differs from the pinned list')
    labels = list(sets); args = [f"{i}:{2 ** 64 - 1}:{','.join(map(str, sets[l]))}" for i, l in enumerate(labels)]
    out = subprocess.run([str(exe), 'first', str(FEITSMA), 'txt', *args], capture_output=True, text=True, check=True).stdout
    got = {}
    for line in out.splitlines():
        f = line.split(); n = int(f[5]); bases = sets[labels[int(f[1])]]
        if n and (is_prime(n) or not all(sprp(n, b) for b in bases)): raise RuntimeError(f'passers says {n} for {bases}: Python disagrees')
        got[labels[int(f[1])]] = n or None
    return got


def check_sets(exe, FEITSMA):
    """known answers of the any-set scan: the first base-2 / {2,3} / {2,3,5} strong pseudoprimes, and the 4-base record"""
    got = first_failures(exe, FEITSMA, {k: b for k, (b, _) in KNOWN_SETS.items()}); ok = True
    for k, (b, want) in KNOWN_SETS.items():
        good = got.get(k) == want; ok &= good
        print(f"{'PASS' if good else 'FAIL'} first failure of {{{k}}}: {got.get(k)} (known {want})")
    return ok


def count3(exe):
    """the 3-base set: odd passers below the bound == pi(bound - 1) - 1 (no composite passes)"""
    r = RECORDS[3]
    bok, bmsg = boundary(3, r)
    out = subprocess.run([str(exe), 'count', str(r['bound']), *map(str, r['bases'])], capture_output=True, text=True, check=True).stdout
    comp = [l for l in out.splitlines() if l.startswith('COMPOSITE_PASSER')]
    passers = int(out.split('passers')[-1].split()[0])
    good = bok and not comp and passers == r['pi_below'] - 1
    print(f"{'PASS' if good else 'FAIL'} 3-base record: {passers:,} odd passers below the bound, pi(bound - 1) - 1 = {r['pi_below'] - 1:,}; "
          f"composite passers {len(comp)}; {bmsg}")
    return good


LARGE = 18000001305000023653   # = 3000000109 x 6000000217, a base-2 strong pseudoprime above 2^63


def check_large(exe):
    """the scan's arithmetic above 2^63 (where a Montgomery reduction that adds would overflow): a one-line list holding LARGE"""
    with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False) as f:
        f.write(f'{LARGE}\n')
    out = subprocess.run([str(exe), 'first', f.name, 'txt', f'0:{2 ** 64 - 1}:2'], capture_output=True, text=True, check=True).stdout
    os.unlink(f.name)
    got = int(out.split()[5]); good = got == LARGE and sprp(LARGE, 2) and not is_prime(LARGE)
    print(f"{'PASS' if good else 'FAIL'} scan arithmetic above 2^63: {LARGE} passes base 2 (scan says {got or 'no'})")
    return good
