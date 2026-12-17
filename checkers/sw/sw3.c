// sw3.c. Without base 2, every prime p <= sqrt(B) is checked directly for being Wieferich to all bases, instead of the
// base-2 argument (only 1093, 3511). GMP plus its own 64-bit arithmetic.
// Non-square-free n: an spsp n with p^2 | n has p Wieferich to every base (a^(n-1) = 1 mod p^2 forces
// a^(p-1) = 1 mod p^2, as p does not divide n - 1). For each such p <= sqrt(B) the odd multiples n = p^2 m <= B are tested directly
// (strong test to every base, 64-bit; B < 2^64 required, else exit 3) and the passers are hits ("wieferich" path; an n with two such
// squares is reported once, under the smallest p). stderr names each p and its count (STATS is unchanged: stored stats stay as they were).
// sw3.c: every composite n <= B that is a strong pseudoprime (spsp) to all given bases (Sorenson & Webster 2015, arXiv 1509.00864,
// adapted to arbitrary integer bases; NOTES.md). n is odd, square-free (checked: no prime is Wieferich to every
// base below 6.7e15 except as reported) and coprime to the bases, so n = p1 < ... < pt, all with one signature
// sigma(p) = (v2(ord_p a))_a (Jaeschke Prop. 1). Write n = k q, q the largest prime, p the second largest.
//   k <= X: q | gcd_a h(a, k)  (GMP; Bleichenbacher Thm 3.23)
//   k >  X: q = k^-1 mod lambda_k, q in (p, B/k]; each q passes a Legendre filter ((a/q) = -1 iff sigma_a == v2(q-1)) and the
//           h test a^e = -/+1 mod q (64-bit), then the full strong test of n (GMP).
// k = r p with r a product of same-signature primes < p (r = 1: t = 2). Primes up to B^(1/3) are kept in a signature table.
// Usage: sw B X base1 base2 ... [--pmin P] [--pmax P] [--nofilter]   (threads: OMP_NUM_THREADS)
// Output: HIT n t p1 p2 ... lines, then a STATS line. Build: gcc -O2 -fopenmp sw.c -lgmp -lm
#include <gmp.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef unsigned __int128 u128;
#define MAXB 12
#define LEG_MAX (1u << 29)

static uint64_t WP[64]; static int NWP;   // primes <= sqrt(B) Wieferich to every base (ascending)
static int NB; static uint64_t BASE[MAXB]; static u128 BOUND; static uint64_t XCUT, PMIN = 3, PMAX; static int NOFILTER = 0;
static mpz_t BOUNDZ;

// ---------------------------------------------------------------- 64-bit Montgomery (odd n < 2^64)
typedef struct { uint64_t n, ni, r1, r2; } mont_t;
static inline uint64_t redc(const mont_t *m, u128 T) {   // T < n * 2^64 -> T / 2^64 mod n (subtraction variant: no overflow)
    uint64_t q = (uint64_t)T * m->ni; u128 qn = (u128)q * m->n;
    uint64_t th = (uint64_t)(T >> 64), qh = (uint64_t)(qn >> 64);
    return th >= qh ? th - qh : th - qh + m->n;
}
static void mont_init(mont_t *m, uint64_t n) {
    uint64_t x = n; for (int i = 0; i < 6; i++) x *= 2 - n * x;   // x = n^-1 mod 2^64
    m->n = n; m->ni = x; m->r1 = (uint64_t)(((u128)1 << 64) % n); m->r2 = (uint64_t)((u128)m->r1 * m->r1 % n);
}
static inline uint64_t mmul(const mont_t *m, uint64_t a, uint64_t b) { return redc(m, (u128)a * b); }
static inline uint64_t to_m(const mont_t *m, uint64_t a) { return mmul(m, a % m->n, m->r2); }
static uint64_t mpow(const mont_t *m, uint64_t am, uint64_t e) {   // am in Montgomery form; result in Montgomery form
    uint64_t r = m->r1;
    while (e) { if (e & 1) r = mmul(m, r, am); am = mmul(m, am, am); e >>= 1; }
    return r;
}
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t n) { mont_t m; mont_init(&m, n); return redc(&m, mpow(&m, to_m(&m, a), e)); }

// ---------------------------------------------------------------- small helpers
static uint64_t gcd64(uint64_t a, uint64_t b) { while (b) { uint64_t t = a % b; a = b; b = t; } return a; }
static u128 gcd128(u128 a, u128 b) { while (b) { u128 t = a % b; a = b; b = t; } return a; }
static void u128_to_mpz(mpz_t z, u128 x) { mpz_set_ui(z, (unsigned long)(x >> 64)); mpz_mul_2exp(z, z, 64); mpz_add_ui(z, z, (unsigned long)(uint64_t)x); }
static u128 mpz_to_u128(const mpz_t z) { mpz_t t; mpz_init(t); mpz_tdiv_q_2exp(t, z, 64); u128 hi = mpz_get_ui(t); mpz_tdiv_r_2exp(t, z, 64); u128 r = (hi << 64) | mpz_get_ui(t); mpz_clear(t); return r; }
static uint64_t isqrt_u128(u128 x) { uint64_t r = (uint64_t)sqrtl((long double)x); while ((u128)r * r > x) r--; while ((u128)(r + 1) * (r + 1) <= x) r++; return r; }
static uint64_t icbrt_u128(u128 x) { uint64_t r = (uint64_t)cbrtl((long double)x); while ((u128)r * r * r > x) r--; while ((u128)(r + 1) * (r + 1) * (r + 1) <= x) r++; return r; }

static int strong_mpz(const mpz_t n, uint64_t a) {   // n odd > 2, any a: strong probable prime to base a (a = 0 mod n counts as pass, never for us: n coprime)
    mpz_t d, x, nm1, b; int ok = 0; mpz_inits(d, x, nm1, b, NULL);
    mpz_sub_ui(nm1, n, 1); mp_bitcnt_t s = mpz_scan1(nm1, 0); mpz_tdiv_q_2exp(d, nm1, s);
    mpz_set_ui(b, a); mpz_mod(b, b, n);
    if (mpz_sgn(b) == 0) { ok = 0; goto out; }
    mpz_powm(x, b, d, n);
    if (mpz_cmp_ui(x, 1) == 0 || mpz_cmp(x, nm1) == 0) { ok = 1; goto out; }
    for (mp_bitcnt_t i = 1; i < s; i++) { mpz_powm_ui(x, x, 2, n); if (mpz_cmp(x, nm1) == 0) { ok = 1; goto out; } }
out: mpz_clears(d, x, nm1, b, NULL); return ok;
}

// ---------------------------------------------------------------- per-prime data: signature and lambda
static uint64_t SMALLP[1 << 17]; static int NSMALL;   // primes < 2^20
typedef struct { uint64_t sig; uint64_t lam; uint8_t s[MAXB]; } pdata;
static int base_divisible(uint64_t p) { for (int i = 0; i < NB; i++) if (BASE[i] % p == 0) return 1; return 0; }
static void prime_data(uint64_t p, const uint64_t *fac, int nf, pdata *o) {   // p odd prime, p not dividing a base; fac = distinct primes of p-1
    mont_t m; mont_init(&m, p);
    int s = __builtin_ctzll(p - 1); uint64_t d = (p - 1) >> s, one = m.r1, mone = p - m.r1;   // (Montgomery 1 and -1)
    uint64_t sig = 0, lam = 1;
    for (int i = 0; i < NB; i++) {
        uint64_t am = to_m(&m, BASE[i]), x = mpow(&m, am, d); int e = 0;
        while (x != one) { x = mmul(&m, x, x); e++; if (e > s) { fprintf(stderr, "signature overflow p=%lu\n", p); exit(2); } }
        o->s[i] = e; sig |= (uint64_t)e << (6 * i);
        if (lam != p - 1) {
            uint64_t ord = p - 1;
            for (int j = 0; j < nf; j++) while (ord % fac[j] == 0 && mpow(&m, am, ord / fac[j]) == one) ord /= fac[j];
            lam = lam / gcd64(lam, ord) * ord;
        }
        (void)mone;
    }
    o->sig = sig; o->lam = lam;
}
static int factor_small(uint64_t n, uint64_t *fac) {   // distinct primes of n (n < 2^40): trial division by SMALLP
    int nf = 0;
    for (int i = 0; i < NSMALL && SMALLP[i] * SMALLP[i] <= n; i++) if (n % SMALLP[i] == 0) { fac[nf++] = SMALLP[i]; while (n % SMALLP[i] == 0) n /= SMALLP[i]; }
    if (n > 1) fac[nf++] = n;
    return nf;
}

// ---------------------------------------------------------------- Legendre filter
// For prime q with v2(q-1) = s and signature sigma: (a/q) = -1 iff sigma_a == s. (a/q) from the square-free kernel of a:
// (2/q) when 2 has an odd exponent, (r/q) = (q/r) * (-1)^((r-1)/2 (q-1)/2) for each odd r with an odd exponent.
static int NR; static uint64_t RPR[32]; static uint8_t *QNR[32];   // distinct odd kernel primes, nonresidue bitmaps
static int FUSE[MAXB], FTWO[MAXB], FR3[MAXB], FNR[MAXB], FRI[MAXB][16];
static void filter_setup(void) {
    for (int i = 0; i < NB; i++) {
        mpz_t a, r; mpz_inits(a, r, NULL); mpz_set_ui(a, BASE[i]);
        FUSE[i] = 1; FTWO[i] = 0; FR3[i] = 0; FNR[i] = 0;
        int e2 = mpz_scan1(a, 0); mpz_tdiv_q_2exp(a, a, e2); FTWO[i] = e2 & 1;
        for (uint64_t f = 3; mpz_cmp_ui(a, 1) > 0; f += 2) {   // bases < 2^64: trial division to 2^22, then the cofactor is 1, prime, or two primes > 2^22
            if (f > (1u << 22)) {
                if (mpz_probab_prime_p(a, 40)) { f = mpz_get_ui(a); } else { FUSE[i] = 0; break; }   // unfactored: no filter for this base
            }
            int e = 0; while (mpz_divisible_ui_p(a, f)) { mpz_divexact_ui(a, a, f); e++; }
            if (e & 1) {
                if (f > LEG_MAX) { FUSE[i] = 0; break; }
                int j; for (j = 0; j < NR; j++) if (RPR[j] == f) break;
                if (j == NR) { RPR[NR++] = f; }
                FRI[i][FNR[i]++] = j; if (f % 4 == 3) FR3[i] ^= 1;
            }
        }
        mpz_clears(a, r, NULL);
    }
    for (int j = 0; j < NR; j++) {
        uint64_t r = RPR[j]; uint8_t *bm = malloc(r / 8 + 1); memset(bm, 0xff, r / 8 + 1);
        for (uint64_t x = 1; x <= r / 2; x++) { uint64_t y = (uint64_t)((u128)x * x % r); bm[y >> 3] &= ~(1 << (y & 7)); }
        bm[0] &= ~1;   // residue 0: handled separately
        QNR[j] = bm;
    }
}
static inline int qnr(int j, uint64_t x) { return (QNR[j][x >> 3] >> (x & 7)) & 1; }

// ---------------------------------------------------------------- statistics and hits
typedef struct { uint64_t primes, gcd_k, gcd_resid, unresolved, sieve_k, steps, fpass, hpass, full, hits, kt[16], skip_ord, skip_inv, maxt, wskip; } stats_t;
static stats_t ST[256];
static void hit(int tid, mpz_t n, int t, const uint64_t *pr, int npr, uint64_t q, const char *br) {
    char buf[64]; mpz_get_str(buf, 10, n);
    #pragma omp critical(out)
    { printf("HIT %s t=%d %s factors", buf, t, br); for (int i = 0; i < npr; i++) printf(" %lu", pr[i]); printf(" %lu\n", q); fflush(stdout); }
    ST[tid].hits++;
}
// n = k q: the full strong test (GMP); records a hit
static void test_full(int tid, u128 k, uint64_t q, int t, const uint64_t *pr, int npr, const char *br) {
    mpz_t n; mpz_init(n); u128_to_mpz(n, k); mpz_mul_ui(n, n, q); ST[tid].full++;
    int ok = mpz_cmp(n, BOUNDZ) <= 0;
    if (ok) { mpz_t Q; mpz_init_set_ui(Q, q); ok = mpz_probab_prime_p(Q, 40) > 0; mpz_clear(Q); }   // q is the largest prime: n is found once, by its own factors
    for (int i = 0; ok && i < NB; i++) ok = strong_mpz(n, BASE[i]);
    if (ok) hit(tid, n, t, pr, npr, q, br);
    mpz_clear(n);
}


// x = a^e mod N with N = 2^E + 1 (plus = 1) or 2^E - 1 (plus = 0): squarings reduced by shifts (Fermat / Mersenne folding)
static void fold(mpz_t x, unsigned long E, int plus, mpz_t hi) {
    while (mpz_sizeinbase(x, 2) > E) { mpz_tdiv_q_2exp(hi, x, E); mpz_tdiv_r_2exp(x, x, E); if (plus) mpz_sub(x, x, hi); else mpz_add(x, x, hi); }
    if (mpz_sgn(x) < 0) { mpz_t N; mpz_init(N); mpz_ui_pow_ui(N, 2, E); if (plus) mpz_add_ui(N, N, 1); else mpz_sub_ui(N, N, 1); while (mpz_sgn(x) < 0) mpz_add(x, x, N); mpz_clear(N); }
}
static void powm_2e(mpz_t x, uint64_t a, const mpz_t e, unsigned long E, int plus, const mpz_t N) {
    mpz_t hi; mpz_init(hi); mpz_set_ui(x, 1);
    for (long i = (long)mpz_sizeinbase(e, 2) - 1; i >= 0; i--) {
        mpz_mul(x, x, x); fold(x, E, plus, hi);
        if (mpz_tstbit(e, i)) { mpz_mul_ui(x, x, a); fold(x, E, plus, hi); }
    }
    mpz_mod(x, x, N); mpz_clear(hi);
}
// ---------------------------------------------------------------- k <= X: q | gcd_a h(a, k)
static void gcd_k(int tid, u128 k, u128 lam, const pdata *sg, const uint64_t *pr, int npr, int t) {
    ST[tid].gcd_k++; uint64_t pmax = pr[npr - 1];
    u128 km1 = k - 1; int d = 0; while (!(km1 & 1)) { km1 >>= 1; d++; } uint64_t u = (uint64_t)km1;
    for (int i = 0; i < NB; i++) if (sg->s[i] > d) return;   // ord_q(a) | k - 1 has v2 = sigma_a: impossible
    int ord[MAXB]; double sz[MAXB];
    for (int i = 0; i < NB; i++) { ord[i] = i; sz[i] = log2((double)BASE[i]) * (double)u * ldexp(1.0, sg->s[i] > 0 ? sg->s[i] - 1 : 0); }
    for (int i = 1; i < NB; i++) for (int j = i; j > 0 && sz[ord[j]] < sz[ord[j - 1]]; j--) { int x = ord[j]; ord[j] = ord[j - 1]; ord[j - 1] = x; }
    mpz_t H, x, e; mpz_inits(H, x, e, NULL); unsigned long E2 = 0; int plus2 = 0;   // H = 2^E2 +- 1 while only base 2 is in
    for (int ii = 0; ii < NB; ii++) {
        int i = ord[ii]; mpz_set_ui(e, u); if (sg->s[i] > 0) mpz_mul_2exp(e, e, sg->s[i] - 1);
        if (ii == 0) { mpz_set_ui(H, BASE[i]); mpz_pow_ui(H, H, mpz_get_ui(e)); if (sg->s[i] > 0) mpz_add_ui(H, H, 1); else mpz_sub_ui(H, H, 1);
                       if (BASE[i] == 2) { E2 = mpz_get_ui(e); plus2 = sg->s[i] > 0; } }
        else {
            mpz_set_ui(x, BASE[i]);
            if (ii == 1 && E2) powm_2e(x, BASE[i], e, E2, plus2, H); else mpz_powm(x, x, e, H);
            if (sg->s[i] > 0) mpz_add_ui(x, x, 1); else mpz_sub_ui(x, x, 1);
            mpz_gcd(H, H, x);
        }
        for (int j = 0; j < npr; j++) while (mpz_divisible_ui_p(H, pr[j])) mpz_divexact_ui(H, H, pr[j]);   // k's own primes are never q
        if (mpz_cmp_ui(H, pmax) <= 0) goto done;   // every divisor <= p: no q > p
    }
    for (int j = 0; j < NSMALL && SMALLP[j] <= pmax && mpz_cmp_ui(H, 1) > 0; j++) while (mpz_divisible_ui_p(H, SMALLP[j])) mpz_divexact_ui(H, H, SMALLP[j]);
    if (mpz_cmp_ui(H, 1) == 0) goto done;
    ST[tid].gcd_resid++;
    {   // the cofactor H: its primes q with p < q <= B/k (q = k^-1 mod lambda_k) are the candidates
        u128 qmax = BOUND / k, q0 = 0; int inv_ok = gcd128(k, lam) == 1;
        if (inv_ok) { mpz_t K, Lz, I; mpz_inits(K, Lz, I, NULL); u128_to_mpz(K, k); u128_to_mpz(Lz, lam); mpz_invert(I, K, Lz); q0 = mpz_to_u128(I); mpz_clears(K, Lz, I, NULL);
                      if (q0 <= pmax) q0 += ((pmax - q0) / lam + 1) * lam; }
        if (!inv_ok || q0 > qmax) goto done;   // no term of the progression in (p, B/k]
        if ((qmax - q0) / lam < (1u << 26)) {   // short progression: test each term for division (exact, no factoring)
            for (u128 q = q0; q <= qmax; q += lam) if (mpz_fdiv_ui(H, (unsigned long)q) == 0) test_full(tid, k, (uint64_t)q, t, pr, npr, t == 2 ? "gcd" : "gcd-k");
            goto done;
        }
        // long progression: factor H (Brent rho, bounded); its primes in (p, B/k] are tested
        mpz_t lim, xx, yy, ys, c, g, qq, df; mpz_inits(lim, xx, yy, ys, c, g, qq, df, NULL); u128_to_mpz(lim, qmax);
        mpz_t stack[64]; int ns = 0; mpz_init_set(stack[ns++], H);
        while (ns) {
            mpz_t m; mpz_init_set(m, stack[--ns]); mpz_clear(stack[ns]);
            if (mpz_cmp_ui(m, 1) == 0) { mpz_clear(m); continue; }
            if (mpz_probab_prime_p(m, 40)) {
                if (mpz_cmp_ui(m, pmax) > 0 && mpz_cmp(m, lim) <= 0) test_full(tid, k, mpz_get_ui(m), t, pr, npr, t == 2 ? "gcd" : "gcd-k");
                mpz_clear(m); continue;
            }
            int found = 0;
            for (unsigned long cc = 1; cc < 8 && !found; cc++) {
                mpz_set_ui(yy, 2); mpz_set_ui(c, cc); mpz_set_ui(g, 1); mpz_set_ui(qq, 1); unsigned long r = 1, tot = 0;
                while (mpz_cmp_ui(g, 1) == 0 && tot < (1ul << 24)) {
                    mpz_set(xx, yy); for (unsigned long i = 0; i < r; i++) { mpz_mul(yy, yy, yy); mpz_add(yy, yy, c); mpz_mod(yy, yy, m); }
                    for (unsigned long kk = 0; kk < r && mpz_cmp_ui(g, 1) == 0; kk += 128) {
                        mpz_set(ys, yy);
                        for (unsigned long i = 0; i < 128 && i < r - kk; i++) { mpz_mul(yy, yy, yy); mpz_add(yy, yy, c); mpz_mod(yy, yy, m); mpz_sub(df, xx, yy); mpz_mul(qq, qq, df); mpz_mod(qq, qq, m); tot++; }
                        mpz_gcd(g, qq, m);
                    }
                    r *= 2;
                }
                if (mpz_cmp(g, m) == 0) {   // backtrack one step at a time
                    do { mpz_mul(ys, ys, ys); mpz_add(ys, ys, c); mpz_mod(ys, ys, m); mpz_sub(df, xx, ys); mpz_gcd(g, df, m); } while (mpz_cmp_ui(g, 1) == 0);
                }
                if (mpz_cmp_ui(g, 1) != 0 && mpz_cmp(g, m) != 0) found = 1;
            }
            if (!found || ns > 60) {
                char *s = mpz_get_str(NULL, 10, m), kb[64]; mpz_t K; mpz_init(K); u128_to_mpz(K, k); mpz_get_str(kb, 10, K); mpz_clear(K);
                #pragma omp critical(out)
                { printf("UNRESOLVED k=%s p=%lu cofactor=%s\n", kb, pmax, s); fflush(stdout); }
                free(s); ST[tid].unresolved++; mpz_clear(m); continue;
            }
            mpz_init_set(stack[ns++], g); mpz_divexact(g, m, g); mpz_init_set(stack[ns++], g); mpz_clear(m);
        }
        mpz_clears(lim, xx, yy, ys, c, g, qq, df, NULL);
    }
done: mpz_clears(H, x, e, NULL);
}


// the progression q, q + L, ... (n terms): Legendre filter, h test (q prime), full test
// q with a prime factor <= 67 (and q > 67) is composite: test_full would refuse it, so scan skips it before the h test.
// CPM[j]: bit r set iff gcd(r, CM[j]) = 1, for the products CM of the odd primes 3 .. 67 (5 groups)
static const uint32_t CM[5] = { 3u * 5 * 7 * 11 * 13, 17u * 19 * 23 * 29, 31u * 37 * 41, 43u * 47 * 53, 59u * 61 * 67 };
static uint8_t *CPM[5];
static void cpm_setup(void) {
    for (int j = 0; j < 5; j++) {
        CPM[j] = calloc(CM[j] / 8 + 1, 1);
        for (uint32_t r = 0; r < CM[j]; r++) { uint32_t a = r, b = CM[j]; while (b) { uint32_t c = a % b; a = b; b = c; } if (a == 1) CPM[j][r >> 3] |= 1 << (r & 7); }
    }
}
static void scan(int tid, u128 k, uint64_t q, uint64_t L, uint64_t n, const pdata *sg, int maxs, uint64_t u, const uint64_t *pr, int npr, int t) {
    uint64_t res[32], stp[32]; uint32_t cr[5], cs[5];
    for (int j = 0; j < NR; j++) { res[j] = q % RPR[j]; stp[j] = L % RPR[j]; }
    for (int j = 0; j < 5; j++) { cr[j] = q % CM[j]; cs[j] = L % CM[j]; }
    for (uint64_t it = 0; it < n; it++) {
        ST[tid].steps++;
        int s = __builtin_ctzll(q - 1), ok = s >= maxs;
        for (int j = 0; ok && j < 5; j++) ok = (CPM[j][cr[j] >> 3] >> (cr[j] & 7)) & 1;
        ok = ok || (s >= maxs && q <= 67);
        for (int i = 0; ok && i < NB && !NOFILTER; i++) {
            if (!FUSE[i]) continue;
            int chi = 0;
            if (FTWO[i]) { int m8 = q & 7; chi ^= (m8 == 3 || m8 == 5); }
            if (FR3[i] && (q & 3) == 3) chi ^= 1;
            for (int jj = 0; jj < FNR[i]; jj++) { int j = FRI[i][jj]; if (res[j] == 0) { ok = 0; break; } chi ^= qnr(j, res[j]); }
            if (ok && chi != (sg->s[i] == s)) ok = 0;
        }
        if (ok) {
            ST[tid].fpass++;
            mont_t m; mont_init(&m, q); uint64_t mone = q - m.r1;
            for (int i = 0; ok && i < NB; i++) {   // q prime: a^(u 2^(c-1)) = -1 (c > 0) or a^u = 1 (c = 0) mod q
                uint64_t x = mpow(&m, to_m(&m, BASE[i]), u);
                for (int c = 1; c < sg->s[i]; c++) x = mmul(&m, x, x);
                ok = sg->s[i] > 0 ? x == mone : x == m.r1;
            }
            if (ok) { ST[tid].hpass++; test_full(tid, k, q, t, pr, npr, t == 2 ? "sieve" : "sieve-k"); }
        }
        q += L;
        for (int j = 0; j < NR; j++) { res[j] += stp[j]; if (res[j] >= RPR[j]) res[j] -= RPR[j]; }
        for (int j = 0; j < 5; j++) { cr[j] += cs[j]; if (cr[j] >= CM[j]) cr[j] -= CM[j]; }
    }
}

// The wheel W = 32 * (odd kernel primes <= 13): the class c = q mod W decides v2(q-1) when it is < 5 and the Legendre symbols of the
// bases whose kernel primes all divide W. wheel_ok(c) = 0 only when every prime q = c mod W fails the filter (so skipping is exact).
static uint64_t WHEEL = 1; static int WDEC[MAXB];
static void wheel_setup(void) {
    WHEEL = 32;
    for (int j = 0; j < NR; j++) if (RPR[j] <= 13) WHEEL *= RPR[j];
    for (int i = 0; i < NB; i++) { WDEC[i] = FUSE[i]; for (int jj = 0; jj < FNR[i]; jj++) if (WHEEL % RPR[FRI[i][jj]]) WDEC[i] = 0; }
}
static int wheel_ok(uint64_t c, const pdata *sg, int maxs) {
    if (!(c & 1)) return 0;   // q odd
    int s = (c & 31) == 1 ? -1 : __builtin_ctzll(c - 1);   // -1: v2(q-1) >= 5, not decided by c
    if (s >= 0 && s < maxs) return 0;
    for (int i = 0; i < NB; i++) {
        if (!WDEC[i]) continue;
        int chi = 0;
        if (FTWO[i]) { int m8 = c & 7; chi ^= (m8 == 3 || m8 == 5); }
        if (FR3[i] && (c & 3) == 3) chi ^= 1;
        for (int jj = 0; jj < FNR[i]; jj++) { int j = FRI[i][jj]; uint64_t r = c % RPR[j]; if (r == 0) return 0; chi ^= qnr(j, r); }
        if (s >= 0) { if (chi != (sg->s[i] == s)) return 0; }
        else if (chi && sg->s[i] < 5) return 0;   // (a/q) = -1 needs sigma_a = v2(q-1) >= 5
    }
    return 1;
}

// ---------------------------------------------------------------- k > X: q = k^-1 mod lambda, q in (p, B/k]
static void sieve_k(int tid, u128 k, u128 lam, const pdata *sg, const uint64_t *pr, int npr, int t) {
    uint64_t pmax = pr[npr - 1]; u128 qmax128 = BOUND / k; if (qmax128 <= pmax) return;
    uint64_t qmax = (uint64_t)qmax128;   // < 2^62 (k >= 7)
    u128 km1 = k - 1; int d = 0; while (!(km1 & 1)) { km1 >>= 1; d++; }
    for (int i = 0; i < NB; i++) if (sg->s[i] > d) { ST[tid].skip_ord++; return; }
    u128 u128u = km1;
    if (gcd128(k, lam) != 1) { ST[tid].skip_inv++; return; }
    u128 q0;
    {   mpz_t K, L, I; mpz_inits(K, L, I, NULL); u128_to_mpz(K, k); u128_to_mpz(L, lam); mpz_invert(I, K, L); q0 = mpz_to_u128(I); mpz_clears(K, L, I, NULL); }
    if (q0 <= pmax) q0 += ((pmax - q0) / lam + 1) * lam;   // first term > p
    if (q0 > qmax) return;
    ST[tid].sieve_k++;
    uint64_t L = lam > qmax ? 0 : (uint64_t)lam;   // L = 0: one term only (lambda > B/k)
    int maxs = 0; for (int i = 0; i < NB; i++) if (sg->s[i] > maxs) maxs = sg->s[i];
    uint64_t q = (uint64_t)q0, terms = L ? (qmax - q) / L + 1 : 1;
    if (NOFILTER || WHEEL < 2 || terms < 4 * (uint64_t)WHEEL) { scan(tid, k, q, L, terms, sg, maxs, (uint64_t)u128u, pr, npr, t); return; }
    // wheel: q mod W runs through a cycle of P = W / gcd(L, W) classes; walk only the classes the W-decided checks allow
    uint64_t P = WHEEL / gcd64(L % WHEEL, WHEEL), LP = L * P;   // terms >= 4 W >= 4 P, so L P <= qmax / 4
    uint64_t c = q % WHEEL, step = L % WHEEL;
    for (uint64_t jj = 0; jj < P; jj++, c = (c + step) % WHEEL) {
        if (!wheel_ok(c, sg, maxs)) { ST[tid].wskip += (terms - jj + P - 1) / P; continue; }
        uint64_t qj = q + jj * L; if (qj > qmax) break;
        scan(tid, k, qj, LP, (qmax - qj) / LP + 1, sg, maxs, (uint64_t)u128u, pr, npr, t);
    }
}

// ---------------------------------------------------------------- signature table (primes <= B^(1/3)) and the k = r p loop
typedef struct { uint64_t sig, p, lam; } tent;
static tent *TAB; static size_t NTAB;
static int tcmp(const void *a, const void *b) { const tent *x = a, *y = b; return x->sig != y->sig ? (x->sig < y->sig ? -1 : 1) : (x->p < y->p ? -1 : x->p > y->p); }
static void rec(int tid, const tent *L, size_t nl, size_t start, u128 r, u128 lamr, uint64_t *pr, int npr, uint64_t p, uint64_t lamp, const pdata *sg) {
    for (size_t i = start; i < nl; i++) {
        u128 r2 = r * L[i].p;
        if (r2 * p > BOUND / (p + 1)) break;   // k q <= B with q > p
        pr[npr] = L[i].p;
        u128 lr = lamr / gcd128(lamr, L[i].lam) * L[i].lam;
        uint64_t prs[24]; for (int j = 0; j <= npr; j++) prs[j] = pr[j]; prs[npr + 1] = p;
        u128 k = r2 * p; int t = npr + 3;
        ST[tid].kt[t < 16 ? t : 15]++; if ((uint64_t)t > ST[tid].maxt) ST[tid].maxt = t;
        u128 lam = lr / gcd128(lr, lamp) * lamp;
        if (k <= XCUT) gcd_k(tid, k, lam, sg, prs, npr + 2, t); else sieve_k(tid, k, lam, sg, prs, npr + 2, t);
        rec(tid, L, nl, i + 1, r2, lr, pr, npr + 1, p, lamp, sg);
    }
}
static void do_prime(int tid, uint64_t p, const uint64_t *fac, int nf) {
    pdata sg; prime_data(p, fac, nf, &sg); ST[tid].primes++;
    uint64_t pr[24]; pr[0] = p;
    if (p <= XCUT) gcd_k(tid, p, sg.lam, &sg, pr, 1, 2); else sieve_k(tid, p, sg.lam, &sg, pr, 1, 2);
    // t >= 3: same-signature table primes < p
    tent key = { sg.sig, 0, 0 }; size_t lo = 0, hi = NTAB;
    while (lo < hi) { size_t mid = (lo + hi) / 2; if (tcmp(&TAB[mid], &key) < 0) lo = mid + 1; else hi = mid; }
    size_t e = lo; while (e < NTAB && TAB[e].sig == sg.sig && TAB[e].p < p) e++;
    if (e > lo) rec(tid, TAB + lo, e - lo, 0, 1, 1, pr, 0, p, sg.lam, &sg);
}

// ---------------------------------------------------------------- main: segmented sieve over p in [PMIN, PMAX] with p - 1 factored
// ---------------------------------------------------------------- the non-square-free path (Wieferich primes to every base)
static int strong64(uint64_t n, uint64_t a) {   // n odd > 1: strong probable prime to base a (a = 0 mod n passes)
    a %= n; if (!a) return 1;
    mont_t m; mont_init(&m, n); uint64_t d = n - 1; int s = __builtin_ctzll(d); d >>= s;
    uint64_t one = m.r1, mone = n - m.r1, x = mpow(&m, to_m(&m, a), d);
    if (x == one || x == mone) return 1;
    for (int i = 1; i < s; i++) { x = mmul(&m, x, x); if (x == mone) return 1; if (x == one) return 0; }
    return 0;
}
static uint64_t rho64(uint64_t n) {   // a nontrivial factor of an odd composite n (Pollard rho, Floyd)
    for (uint64_t c = 1;; c++) {
        uint64_t x = 2, y = 2, d = 1;
        while (d == 1) { x = ((u128)x * x + c) % n; y = ((u128)y * y + c) % n; y = ((u128)y * y + c) % n; d = gcd64(x > y ? x - y : y - x, n); }
        if (d != n) return d;
    }
}
static int prime64(uint64_t n) { mpz_t z; mpz_init_set_ui(z, n); int r = mpz_probab_prime_p(z, 40) > 0; mpz_clear(z); return r; }
static int prime_factors(uint64_t n, uint64_t *out) {   // ascending prime factors of n with multiplicity (their product is n)
    int k = 0; uint64_t stack[64]; int ns = 0;
    for (int i = 0; i < NSMALL && n > 1; i++) { uint64_t q = SMALLP[i]; if (q * q > n) break; while (n % q == 0) { out[k++] = q; n /= q; } }
    if (n > 1) stack[ns++] = n;
    while (ns) { uint64_t x = stack[--ns]; if (prime64(x)) out[k++] = x; else { uint64_t f = rho64(x); stack[ns++] = f; stack[ns++] = x / f; } }
    for (int i = 1; i < k; i++) for (int j = i; j > 0 && out[j - 1] > out[j]; j--) { uint64_t t = out[j]; out[j] = out[j - 1]; out[j - 1] = t; }
    return k;
}
static uint64_t wieferich_path(void) {   // every odd n = p^2 m <= B passing all bases, p in WP (reported under its smallest p)
    uint64_t total = 0;
    for (int w = 0; w < NWP; w++) {
        uint64_t p = WP[w], q = p * p, mmax = (uint64_t)(BOUND / q), J = mmax ? (mmax + 1) / 2 : 0, cnt = 0;
        #pragma omp parallel for schedule(dynamic, 1 << 16) reduction(+:cnt)
        for (uint64_t j = 0; j < J; j++) {
            uint64_t n = q * (2 * j + 1); int ok = 1;
            for (int v = 0; ok && v < w; v++) if (n % (WP[v] * WP[v]) == 0) ok = 0;
            for (int i = 0; ok && i < NB; i++) ok = strong64(n, BASE[i]);
            if (!ok) continue;
            uint64_t f[64]; int k = prime_factors(n, f); cnt++;
            #pragma omp critical(out)
            { printf("HIT %lu t=%d wieferich-p=%lu factors", n, k, p); for (int i = 0; i < k; i++) printf(" %lu", f[i]); printf("\n"); fflush(stdout); }
        }
        fprintf(stderr, "wieferich p=%lu: %lu odd multiples of p^2 <= B tested, %lu passers\n", p, J, cnt); total += cnt;
    }
    return total;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: sw B X base... [--pmin P] [--pmax P] [--nofilter]\n"); return 1; }
    mpz_init_set_str(BOUNDZ, argv[1], 10); BOUND = mpz_to_u128(BOUNDZ); XCUT = strtoull(argv[2], 0, 10);
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "--pmin")) PMIN = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "--pmax")) PMAX = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "--nofilter")) NOFILTER = 1;
        else { if (NB == MAXB) return 1; BASE[NB++] = strtoull(argv[i], 0, 10); }
    }
    uint64_t SQ = isqrt_u128(BOUND), CB = icbrt_u128(BOUND); if (!PMAX || PMAX > SQ) PMAX = SQ;
    {   // primes < 2^20
        static uint8_t comp[1 << 20]; for (uint64_t i = 2; i < (1 << 20); i++) if (!comp[i]) { SMALLP[NSMALL++] = i; for (uint64_t j = i * i; j < (1 << 20); j += i) comp[j] = 1; }
    }
    // square-free: a prime p with p^2 | n (p dividing no base) is Wieferich to every base. With base 2: p in {1093, 3511} (< 6.7e15).
    // Without base 2: every prime p <= sqrt(B) is checked directly (a^(p-1) mod p^2 for every
    // base); a prime dividing a base fails it (a = 0 mod p, a != 0 mod n) unless n | a, and those n are checked apart (checkers/sw divisors).
    {
        int has2 = 0; for (int i = 0; i < NB; i++) if (BASE[i] == 2) has2 = 1;
        uint64_t SQW = isqrt_u128(BOUND), nw = 0;
        if (SQW >= (1ull << 32)) { fprintf(stderr, "sqrt(B) >= 2^32: p^2 overflows the direct Wieferich check\n"); if (!has2) return 3; }
        for (uint64_t p = 3; !has2 && p <= SQW; p += 2) {
            int pr = 1; for (uint64_t f = 3; f * f <= p; f += 2) if (p % f == 0) { pr = 0; break; }
            if (!pr) continue;
            int all = 1; for (int i = 0; i < NB; i++) if (BASE[i] % p == 0 || powmod(BASE[i] % (p * p), p - 1, p * p) != 1) { all = 0; break; }
            nw++;
            if (all) { if (NWP == 64) return 3; WP[NWP++] = p; }
        }
        if (!has2) fprintf(stderr, "square-free: %lu primes <= %lu checked directly, %d Wieferich to every base (their p^2 multiples: brute force)\n", nw, SQW, NWP);
        for (int w = 0; has2 && w < 2; w++) {
            uint64_t p = w ? 3511 : 1093; int all = 1;
            for (int i = 0; i < NB; i++) if (BASE[i] % p && powmod(BASE[i] % (p * p), p - 1, p * p) != 1) all = 0;
            if (all && p <= SQW) WP[NWP++] = p;
        }
        if (NWP && BOUND >> 64) { fprintf(stderr, "a prime is Wieferich to every base and B >= 2^64: the p^2 brute force is 64-bit only\n"); return 3; }
    }
    filter_setup(); wheel_setup();   /* always on (the new tree reads no env here; it was a debug switch) */
    {   // the signature table: primes 3..B^(1/3) not dividing a base
        size_t cap = 1 << 20; TAB = malloc(cap * sizeof(tent)); uint64_t fac[16];
        for (uint64_t p = 3; p <= CB; p += 2) {
            int pr = 1; for (int i = 0; i < NSMALL && SMALLP[i] * SMALLP[i] <= p; i++) if (p % SMALLP[i] == 0) { pr = 0; break; }
            if (!pr || base_divisible(p)) continue;
            int nf = factor_small(p - 1, fac); pdata d; prime_data(p, fac, nf, &d);
            if (NTAB == cap) { cap *= 2; TAB = realloc(TAB, cap * sizeof(tent)); }
            TAB[NTAB].sig = d.sig; TAB[NTAB].p = p; TAB[NTAB].lam = d.lam; NTAB++;
        }
        qsort(TAB, NTAB, sizeof(tent), tcmp);
    }
    fprintf(stderr, "B=%s X=%lu sqrtB=%lu cbrtB=%lu bases=%d filter_primes=%d table=%zu threads=%d\n", argv[1], XCUT, SQ, CB, NB, NR, NTAB, omp_get_max_threads());
    for (int i = 0; i < NB; i++) fprintf(stderr, "  base %lu filter=%d two=%d r3=%d nr=%d\n", BASE[i], FUSE[i] && !NOFILTER, FTWO[i], FR3[i], FNR[i]);
    cpm_setup();
    // segments: short at small p (heavy per prime), long at large p
    size_t nseg = 0, segcap = 1 << 16; uint64_t (*seg)[2] = malloc(segcap * sizeof *seg);
    for (uint64_t L = PMIN; L <= PMAX;) {
        uint64_t S = L / 64; if (S < 16) S = 16; if (S > (1u << 22)) S = 1u << 22;
        uint64_t R = L + S - 1; if (R > PMAX || R < L) R = PMAX;
        if (nseg == segcap) { segcap *= 2; seg = realloc(seg, segcap * sizeof *seg); }
        seg[nseg][0] = L; seg[nseg][1] = R; nseg++; L = R + 1; if (L == 0) break;
    }
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint8_t *isp = malloc((1u << 22) + 8); uint64_t *rem = malloc(sizeof(uint64_t) * ((1u << 22) + 8)); uint8_t *nfa = malloc((1u << 22) + 8);
        uint64_t (*fa)[12] = malloc(sizeof(uint64_t[12]) * ((1u << 22) + 8));
        #pragma omp for schedule(dynamic, 1)
        for (size_t si = 0; si < nseg; si++) {
            uint64_t L = seg[si][0], R = seg[si][1], S = R - L + 1;
            memset(isp, 1, S);
            for (int i = 0; i < NSMALL && SMALLP[i] * SMALLP[i] <= R; i++) {
                uint64_t q = SMALLP[i], st = (L + q - 1) / q * q; if (st < q * q) st = q * q;
                for (uint64_t x = st; x <= R; x += q) isp[x - L] = 0;
            }
            for (uint64_t x = L; x <= R; x++) if (x < 2 || (x % 2 == 0 && x != 2)) isp[x - L] = 0;
            for (uint64_t i = 0; i < S; i++) if (isp[i]) { rem[i] = L + i - 1; nfa[i] = 0; }
            // p - 1 = x - 1: divide out the small primes (all primes <= sqrt(R) are in SMALLP)
            for (int i = 0; i < NSMALL && SMALLP[i] * SMALLP[i] <= R; i++) {
                uint64_t q = SMALLP[i], st = (L - 1 + q - 1) / q * q;   // first multiple of q >= L - 1
                for (uint64_t y = st; y <= R - 1; y += q) {
                    uint64_t idx = y + 1 - L; if (!isp[idx]) continue;
                    fa[idx][nfa[idx]++] = q; do rem[idx] /= q; while (rem[idx] % q == 0);
                }
            }
            for (uint64_t i = 0; i < S; i++) {
                uint64_t p = L + i; if (!isp[i] || p < 3 || base_divisible(p)) continue;
                if (rem[i] > 1) fa[i][nfa[i]++] = rem[i];
                do_prime(tid, p, fa[i], nfa[i]);
            }
        }
        free(isp); free(rem); free(nfa); free(fa);
    }
    uint64_t wief = wieferich_path();
    stats_t T = { 0 }; T.hits = wief;
    for (int i = 0; i < 256; i++) {
        T.primes += ST[i].primes; T.gcd_k += ST[i].gcd_k; T.gcd_resid += ST[i].gcd_resid; T.unresolved += ST[i].unresolved; T.sieve_k += ST[i].sieve_k;
        T.steps += ST[i].steps; T.fpass += ST[i].fpass; T.hpass += ST[i].hpass; T.full += ST[i].full; T.hits += ST[i].hits; T.skip_ord += ST[i].skip_ord; T.skip_inv += ST[i].skip_inv; T.wskip += ST[i].wskip;
        for (int j = 0; j < 16; j++) T.kt[j] += ST[i].kt[j];
        if (ST[i].maxt > T.maxt) T.maxt = ST[i].maxt;
    }
    printf("STATS wheel=%lu wskip=%lu pmin=%lu pmax=%lu primes=%lu gcd_k=%lu gcd_resid=%lu unresolved=%lu sieve_k=%lu steps=%lu fpass=%lu hpass=%lu full=%lu hits=%lu skip_ord=%lu skip_inv=%lu maxt=%lu kt3=%lu kt4=%lu kt5=%lu kt6=%lu kt7+=%lu\n",
           WHEEL, T.wskip, PMIN, PMAX, T.primes, T.gcd_k, T.gcd_resid, T.unresolved, T.sieve_k, T.steps, T.fpass, T.hpass, T.full, T.hits, T.skip_ord, T.skip_inv, T.maxt,
           T.kt[3], T.kt[4], T.kt[5], T.kt[6], T.kt[7] + T.kt[8] + T.kt[9] + T.kt[10] + T.kt[11] + T.kt[12] + T.kt[13] + T.kt[14] + T.kt[15]);
    return T.unresolved ? 4 : 0;
}
