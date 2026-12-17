# Sorenson-Webster search for composite bases: method notes, proofs and validation

Written for Sinclair's 7-base set; the code is sw3.c here (called sw.c below), the same search plus a per-base Wieferich check when base 2 is absent.

Bases A = (2, 325, 9375, 28178, 450775, 9780504, 1795265022).
Bound: B = 18907984704215386081 = 2510510221 x 7531530661 (q = 3p - 2), about 1.025 x 2^64.
The code is sw.c (C + GMP + OpenMP). It lists every composite n <= B that is a strong pseudoprime (spsp) to every base in A.

How the bases factor:
- 325 = 5^2 * 13
- 9375 = 3 * 5^5
- 28178 = 2 * 73 * 193
- 450775 = 5^2 * 13 * 19 * 73
- 9780504 = 2^3 * 3 * 407521
- 1795265022 = 2 * 3 * 299210837

Base primes: P_A = {2, 3, 5, 13, 19, 73, 193, 407521, 299210837}.

## 1. What n can look like
(a) n is odd. For even n > 2, n - 1 is odd, so base 2 would need 2^(n-1) = 1 mod n, which is impossible since gcd(2, n) > 1.
(b) gcd(n, a) = 1 for every base. Otherwise a prime p divides both n and a. Then a^d is 0 mod p, so it cannot be +1 or -1 mod n.
    So n has no prime factor in P_A.
(c) n is square-free, over the whole range n <= B.
    - Suppose p^2 | n. An spsp is a Fermat pseudoprime, so a^(n-1) = 1 mod p^2 for every base a.
    - The order of a mod p^2 divides n - 1, which is prime to p. It also divides p(p-1). So it divides p - 1, and
      a^(p-1) = 1 mod p^2: p is a Wieferich prime to base a.
    - For base 2 this needs p <= sqrt(B) ~ 4.35e9. The only base-2 Wieferich primes below 6.7e15 are 1093 and 3511. That search
      (Dorais and Klyve, J. Integer Seq. 14 (2011)) covers sqrt(B) by six orders of magnitude.
    - Neither 1093 nor 3511 is Wieferich to base 325: 325^1092 != 1 mod 1093^2 and 325^3510 != 1 mod 3511^2. sw.c checks this
      at startup.
    - So no n <= B with a square factor is an spsp to both 2 and 325.

## 2. The signature theorem holds for composite bases (Jaeschke, Prop. 1)
Let n = p1 ... pt be square-free and odd. Let a be any integer prime to n; a does not have to be prime. Write n - 1 = 2^S D with
D odd, and e_i = v2(ord_{p_i}(a)).
Claim: n is an spsp to base a  <=>  a^(n-1) = 1 mod n  and  e_1 = ... = e_t.

(=>) The Fermat condition is immediate. There are two cases:
- If a^D = 1 mod n, every ord_{p_i}(a) divides the odd number D, so every e_i = 0.
- If a^(2^j D) = -1 mod n for some j < S, then mod each p_i, ord_{p_i}(a) divides 2^(j+1) D but not 2^j D, so every e_i = j + 1.

(<=) Let e be the common value. Since ord_{p_i}(a) | n - 1 = 2^S D, we have e <= S, and ord_{p_i}(a) | 2^e D.
- If e = 0, then a^D = 1 mod every p_i, hence mod n (Chinese remainder theorem; n is square-free).
- If e >= 1, then y = a^(2^(e-1) D) satisfies y^2 = 1 and y != 1 mod each p_i. Since p_i is prime, y = -1 mod p_i. By CRT,
  y = -1 mod n, with j = e - 1 < S.

The proof uses only three things: each p_i is prime, p_i does not divide a, and CRT. Nothing about a being prime is used.
So all prime factors of n share one signature sigma = (e(a)) over the bases in A.

## 3. Facts the search uses (n = k q, q the largest prime, p the second largest, k = p1 ... p_{t-1})
(3.1) For every base a, q divides h(a, k) (Bleichenbacher, Thm 3.23). Write k - 1 = u 2^d with u odd, and c = sigma_a.
      h(a, k) = a^u - 1 when c = 0, and a^(u 2^(c-1)) + 1 when c > 0.
      Proof:
      - a^(kq-1) = a^((k-1) + k(q-1)) = a^(k-1) mod q, so ord_q(a) | k - 1 = u 2^d.
      - By §2, v2(ord_q(a)) = c. So c <= d, otherwise no q exists and the k is skipped.
      - If c = 0, ord_q(a) | u. If c > 0, ord_q(a) | u 2^c but not u 2^(c-1), so a^(u 2^(c-1)) is a square root of 1 that is
        not 1 mod the prime q, hence -1.
      Again only ord_q(a) is used; the base can be composite.
(3.2) lambda_k = lcm of ord_{p_i}(a) over the bases a and the primes p_i | k. Then lambda_k | kq - 1, so q = k^-1 mod lambda_k.
      If gcd(k, lambda_k) > 1, no q exists.
(3.3) Legendre filter. For a prime q with s = v2(q - 1): (a/q) = +1 exactly when ord_q(a) | (q-1)/2, i.e. when sigma_a < s.
      So s >= max sigma, and (a/q) = -1 exactly when sigma_a = s. This one rule covers both of the paper's Props 2.5 and 2.6.
      For a composite base, (a/q) = (2/q)^(e_2) * prod over odd r || a with odd exponent of (r/q). Each (r/q) = (q/r) (-1)^((r-1)/2 (q-1)/2)
      comes from a table of q mod r.
      Here: (325/q) = (13/q), (9375/q) = (3/q)(5/q), (28178/q) = (2/q)(73/q)(193/q), (450775/q) = (13/q)(19/q)(73/q),
      (9780504/q) = (2/q)(3/q)(407521/q), (1795265022/q) = (2/q)(3/q)(299210837/q).
      The seven symbols are independent: each base brings a prime the earlier ones lack. So the filter keeps about 2^-7.
(3.4) The wheel. The class q mod W, with W = 32 * 3 * 5 * 13 = 6240, already decides (2/q), (13/q), (3/q)(5/q), and v2(q-1)
      when that is below 5. Classes where no prime can pass are skipped. Only classes that (3.3) would reject for every prime in
      them are removed, so the result is unchanged. Checked: the filter-pass count is identical with and without the wheel.
(3.5) Every prime of n except q and p is below B^(1/3), since p1 < p < q gives p1^3 < n <= B. So k = r p, where r is a set of
      primes from the signature table (primes up to B^(1/3), grouped by exact signature, all < p) with r p (p+1) <= B.
      Every square-free n with t >= 2 primes arises exactly once: r = 1 gives t = 2; otherwise r is the set of primes below p.

## 4. Search and completeness
- Loop over every prime p <= sqrt(B) not in P_A, using a segmented sieve with p - 1 factored by sieving.
- For each p, compute sigma_p and lambda_p (exact orders, from the factorization of p - 1).
- For each k = r p as in (3.5):
  - k <= X: q is found from the gcd of the h(a, k) (3.1); first h(2, k) = 2^E +- 1, then the others mod it. After dividing out
    k's own primes:
    - if the progression q = k^-1 mod lambda_k in (p, B/k] is short, each term is tested for division;
    - otherwise the cofactor is factored (bounded Brent rho). Anything left unfactored is printed UNRESOLVED and the run is not
      complete.
  - k > X: walk q = k^-1 mod lambda_k over (p, B/k] (3.2), through the wheel (3.4), the filter (3.3) and the h test mod q (3.1,
    64-bit), then the full strong test of n with GMP.
- A hit is counted only when q is prime, so each n is printed once, with its own factors.
- Completeness checks in each run:
  - primes processed = pi(sqrt B) - 1 - #(P_A below sqrt B), with pi from a separate plain sieve (picount.c);
  - UNRESOLVED = 0;
  - the STATS line: per-branch counts and the largest t reached.

## 5. Validation (results in RESULTS below)
- Feitsma-Galway base-2 list (ref.py, plain Python strong tests; cmp.sh compares lists number for number):
  {2,3} at 1e10 and 1e12; {2,325} at 1e12; {2,325,9375} at 1e13; {2,325,9375,28178} at 1e14; {2,3,5,7} at 1e13. Each was run
  with several X, with the filter on and off, and with the wheel; all are exact matches. These runs reach t = 6.
- Record first failures, each the only hit with its own bases: FOUR 101330941484033 and FIVE 15022737452478367 (exact).
  SIX 1544242304569884481: run queued.
- psi_9 = 3825123056546413051 (bases 2..23; three prime factors): run queued.
- Sinclair set: no hit <= 2^64 (as check_set.py / Feitsma), and B itself must be found (t = 2).
- ubsearch cross-check: every ubsearch hit <= B must be in the t = 2 list.

## RESULTS (2026-11-09, -O2)
| run | bases | bound | hits | primes processed = pi(sqrt B) - excluded | unresolved | time |
|---|---|---|---|---|---|---|
| Feitsma checks (cmp.sh) | 7 base sets | 1e10-1e14 | exact match, number for number | - | 0 | seconds |
| FOUR record | its 4 bases | 101330941484033 | 101330941484033 only | 668734 = 668744 - 10 | 0 | 3 s |
| FIVE record | its 5 bases | 15022737452478367 | 15022737452478367 only | 6979305 = 6979321 - 16 | 0 | 96 s |
| psi_9 | 2..23 | 3825123056546413051 | 3825123056546413051 = 149491 x 747451 x 34233211 only (t = 3) | 96157190 = 96157199 - 9 | 0 | ~30 min (16 thr, shared) |
| SIX record | its 6 bases | 1544242304569884481 | 1544242304569884481 only | 62493501 = 62493518 - 17 | 0 | ~27 min (16 thr, shared) |
| **Sinclair** | the 7 | 18907984704215386081 | **18907984704215386081 = 2510510221 x 7531530661 only** | 205685399 = 205685408 - 9 | 0 | 437 s (48 thr) |

Main run: 222e9 progression steps, 151e6 sieve k, 93205 gcd k (2 gcd residues resolved), t up to 6
(kt3 124.6e6, kt4 6.0e6, kt5 63e3, kt6 178). check_hits.py: every factor prime, all 7 bases pass (records' sprp), the ubsearch hit
<= B is in the list. So no composite n <= 2^64 passes all seven bases (as check_set.py / Feitsma), and none in (2^64, B) either:
**the first strong pseudoprime to Sinclair's 7 bases is 18907984704215386081 = 2510510221 x 7531530661**.

Confirmation runs (all PASS, check_hits.py; 48 threads outside the cpuq lane, nice 19, production paused):
| run | result |
|---|---|
| same search, X = 4e5, -O3 build (other gcd / sieve split) | the same single hit; 205685399 primes; 0 unresolved; 649e9 steps |
| 6 Sinclair bases (no 1795265022), B = 2^64 - 1, vs Feitsma (ref.py) | 119 = 119, exact; 203280213 = pi(2^32) 203280221 - 8 |
| 5 Sinclair bases (2..450775), B = 2^64 - 1, vs Feitsma | 1264 = 1264, exact; t up to 7; 203280214 = 203280221 - 7 |
| all 7 bases, Feitsma list to 2^64 - 1 (ref.py) | empty, as check_set.py |
