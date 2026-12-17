"""The Sorenson-Webster search (sw3.c; GMP + its own arithmetic). sw3 finds every composite n <= B that is a strong pseudoprime
to all given bases (any bases, base 2 not needed), with a completeness count per run (STATS unresolved=0). It skips primes
dividing a base; those n (odd composite divisors of a base) are checked by divisors() here. A base set's first failure below B
is min(sw3 hits, divisors()). Method and proofs: NOTES.md.
check() reproduces known answers: the published 3-base set and an earlier 3-base set, each with exactly its two hits below B;
a 4-base set with base 2, whose only hit is its bound; and a base with Wieferich primes, where sw3 + divisor hits must equal
brute force below 1e9, number for number."""
import itertools, math, os, re, subprocess, tempfile, time
from pathlib import Path
from checkers.numtheory import factor, is_prime, sprp

SRC = Path(__file__).resolve().parent / 'sw3.c'
# (label, B, X, bases, expected hits {n: (p, q)}, expected STATS primes); X = max(1000, cbrt B)
KNOWN = [
    ('an earlier 3-base set', 451394906177, 7671, [1760132462272774148, 643049627702719122, 11227718775510838140],
     {397369632421: (445741, 891481), 442779552361: (470521, 941041)}, 54439),
    ('published 3-base set', 360000000000, 7113, [4230279247111683200, 14694767155120705706, 16641139526367750375],
     {350269456337: (197279, 1775503), 352510167257: (197909, 1781173)}, 49087),
    ('4-base set (the base-2 path)', 101330941484033, 46630, [2, 659769005588302215, 5514091171170680293, 9973587771049086225],
     {101330941484033: (5811797, 17435389)}, 668734),
]


# (label, B, X, bases, passers per Wieferich p): the 3-base record's first base alone is Wieferich at 17, 103, 389 (and 70729 > sqrt(B))
WIEF = ('anchor 1760132462272774148 alone (Wieferich at 17, 103, 389)', 10**9, 1001, [1760132462272774148], {17: 3, 103: 4, 389: 2})


def build(out_dir):
    exe = Path(out_dir) / 'sw3'
    subprocess.run(['gcc', '-O2', '-march=native', '-fopenmp', '-o', str(exe), str(SRC), '-lgmp', '-lm'], check=True, capture_output=True)
    return exe


_RUNS = {}   # (B, X, bases, threads) -> result: a mutation check re-judges the same run instead of repeating it


def run(exe, B, X, bases, threads=8):
    key = (int(B), int(X), tuple(int(b) for b in bases), threads)
    if key in _RUNS: return _RUNS[key]
    _RUNS[key] = res = _run(exe, B, X, bases, threads)
    return res


def _run(exe, B, X, bases, threads):
    """(hits {n: [prime factors]}, stats {key: int}, exit code) of one sw3 run"""
    r = subprocess.run([str(exe), str(B), str(X), *map(str, bases)], capture_output=True, text=True,
                       env=dict(os.environ, OMP_NUM_THREADS=str(threads)), timeout=900)
    hits, stats = {}, {}
    for line in r.stdout.splitlines():
        f = line.split()
        if f and f[0] == 'HIT':
            hits[int(f[1])] = [int(x) for x in f[f.index('factors') + 1:]]   # HIT n t=T <how> factors p1 p2 ...
        elif f and f[0] == 'STATS':
            stats = {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', line)}
    return hits, stats, r.returncode


def divisors(B, bases):
    """odd composite n <= B dividing some base and passing every base (the zero-residue case sw3 skips)"""
    out = set()
    for a in bases:
        f = [p for p in factor(a) if p % 2]; ps = sorted(set(f)); ex = [f.count(p) for p in ps]
        for es in itertools.product(*[range(e + 1) for e in ex]):
            n = 1
            for p, e in zip(ps, es):
                n *= p ** e
            if 3 < n <= B and not is_prime(n) and all(sprp(n, b) for b in bases):
                out.add(n)
    return sorted(out)


def check_one(exe, label, B, X, bases, expect, primes):
    hits, stats, rc = run(exe, B, X, bases)
    div = divisors(B, bases)
    first = min(list(hits) + div) if hits or div else None
    want_first = min(expect)
    facts_ok = all(sorted(hits.get(n, [])) == sorted(pq) and pq[0] * pq[1] == n and all(sprp(n, b) for b in bases)
                   for n, pq in expect.items())
    good = (rc == 0 and stats.get('unresolved') == 0 and stats.get('primes') == primes and set(hits) == set(expect)
            and facts_ok and div == [] and first == want_first)
    print(f"{'PASS' if good else 'FAIL'} sw3 {label}: B={B}, hits {sorted(hits)} (want {sorted(expect)}), first failure {first} "
          f"(want {want_first}), divisor hits {div}, STATS unresolved={stats.get('unresolved')} primes={stats.get('primes')} "
          f"(want 0 / {primes}), exit {rc}")
    return good


def check_wieferich(exe, label, B, X, bases, per_p, threads=8):
    """sw3's non-square-free path: its hits + divisor hits == the brute-force composite passers <= B (number for number), and each
    Wieferich p's passer count (an n under its smallest p with p^2 | n) as recorded; every hit's prime factors multiply to n;
    unresolved = 0"""
    from checkers import records
    hits, stats, rc = run(exe, B, X, bases, threads)
    out = subprocess.run([str(records.build(tempfile.mkdtemp(prefix='mr-sw3w-'))), 'count', str(B + 1), *map(str, bases)],
                         capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS=str(threads)), timeout=900, check=True).stdout
    brute = {int(l.split()[1]) for l in out.splitlines() if l.startswith('COMPOSITE_PASSER')}
    got = set(hits) | set(divisors(B, bases))
    by_p = {p: sum(1 for n in got if next((q for q in sorted(per_p) if n % (q * q) == 0), None) == p) for p in per_p}
    bad_f = [n for n, f in hits.items() if math.prod(f) != n or any(not is_prime(q) for q in f)]   # factors with multiplicity
    good = rc == 0 and stats.get('unresolved') == 0 and got == brute and by_p == per_p and not bad_f
    print(f"{'PASS' if good else 'FAIL'} sw3 {label}: B={B}, {len(got)} passers == brute force {len(brute)} (only sw3 {sorted(got - brute)[:3]}, "
          f"only brute {sorted(brute - got)[:3]}), non-square-free by p {by_p} (want {per_p}), factors not multiplying to n {bad_f[:3]}, "
          f"unresolved={stats.get('unresolved')}, exit {rc}")
    return good


def check(known=KNOWN):
    t0 = time.time()
    d = tempfile.mkdtemp(prefix='mr-sw3-')
    exe = build(d)
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(len(known)) as pool: oks = list(pool.map(lambda k: check_one(exe, *k), known))   # 8 threads each, side by side
    oks.append(check_wieferich(exe, *WIEF))
    ok = all(oks)
    print(f"{'PASS' if ok else 'FAIL'}: sw3 oracle ({len(oks)} known answers, {time.time() - t0:.0f} s)")
    return ok
