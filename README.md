# Miller–Rabin base sets

Sets of fixed 64-bit bases that give deterministic Miller–Rabin primality test results up to a bound, and the programs that
check them. Each bound is the first composite that passes every base in its set, so the test is exact for every n below it.

| Bases | Works for n < | Set |
|---|---|---|
| 3 | 600,974,188,237 | 13094253581391855527, 2633707926855447135, 12901507009591778 |
| 4 | 101,330,941,484,033 | 2, 659769005588302215, 5514091171170680293, 9973587771049086225 |
| 5 | 15,022,737,452,478,367 | 2, 10677911659644103935, 1898072438816190325, 11884248067641228081, 1683337498813110925 |
| 6 | 1,544,242,304,569,884,481 | 2, 10589073418237428060, 7254677626861446925, 2546357707561033125, 11649433929260437701, 17624864381506289305 |

The best known sets are collected at [miller-rabin.appspot.com](https://miller-rabin.appspot.com/). An earlier 4-base set from
this search (good to 68,631,876,934,741) is listed there; the four above are newer and, as of December 2026, not yet listed.
A write-up is at [jacen.li/projects/miller-rabin](https://jacen.li/projects/miller-rabin/).

The strong test convention is the one that site uses: the base is reduced mod n first, and a reduced base of 0 passes.

## Checking them

Linux, Python 3.9+, gcc with OpenMP, and GMP (`libgmp-dev`).

```console
$ ./verify
PASS 3 bases: bound 600974188237 = 387613 x 1550449, prime factors, passes every base: True
...
PASS 3-base record: exhaustive search to the bound finds [600974188237], divisor hits [], unresolved=0; ...
SKIP 4, 5 and 6 base records: give --list PATH to check them against the Feitsma-Galway list
PARTIAL PASS: the 4, 5 and 6 base records were not checked
```

The sets with base 2 need the list of base-2 strong pseudoprimes below 2^64 (Feitsma and Galway), as a text file with one
number per line in ascending order: 31,894,014 lines, 664 MB, sha256
`3bf87f9a7fb5f64d0635534bdaee2b1e494f76d85596dcca678dc13e91cd6302`. It is too large to keep here; miller-rabin.appspot.com
offers it as `2-SPRP-2-to-64.zip` (204 MB). `verify` refuses a file whose sha256 differs.

```console
$ ./verify --list 2-SPRP-2-to-64.txt
...
PASS 4-base record: 157,111 base-2 pseudoprimes below the bound (2-SPRP-2-to-64.txt): none passes every base; bound listed: True; ...
PASS 5-base record: 1,356,863 base-2 pseudoprimes below the bound ...
PASS 6-base record: 10,495,080 base-2 pseudoprimes below the bound ...
ALL PASS
```

The whole run takes about 15 seconds on a 32-core Xeon.

`./verify --list PATH --set 2 B2 B3 ...` prints the first composite below 2^64 that passes every base of any set containing 2.
`./verify --list PATH --known` also runs the checkers against known answers (the first strong pseudoprimes to {2}, {2, 3} and
{2, 3, 5}, the published 3-base set, and a brute-force comparison below 10^9).

## How the checks work

- **Sets with base 2 (4, 5 and 6 bases).** Every composite that passes base 2 below 2^64 is in the Feitsma–Galway list. A set
  is exact below its bound when no listed number below the bound passes the other bases, and the bound itself is listed and
  passes all of them. `checkers/records/passers.c` streams the list; Python re-checks the bound and its factors.
- **The 3-base set (no base 2).** `checkers/sw/sw3.c` is an exhaustive search in the style of Sorenson and Webster
  ([arXiv:1509.00864](https://arxiv.org/abs/1509.00864)), adapted to composite bases. It lists every composite up to the bound
  that is a strong pseudoprime to all the bases and must end with `unresolved=0`; the only one it finds is the bound. Odd
  composite divisors of a base are checked separately. The method and its proofs are in
  [checkers/sw/NOTES.md](checkers/sw/NOTES.md).

These checkers share no code with the search that found the sets. The search itself is not in this repository.

## Sinclair's 7-base set

The set {2, 325, 9375, 28178, 450775, 9780504, 1795265022} is the usual choice for 64-bit numbers. Its first strong
pseudoprime is 18,907,984,704,215,386,081 = 2,510,510,221 × 7,531,530,661, about 1.025 × 2^64: the same search lists every
composite up to that number that passes all seven bases, and it is the only one. The runs are described in NOTES.md.

## License

Apache-2.0.
