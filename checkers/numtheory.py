"""Reference arithmetic of the checkers (Python big ints only).
sprp(n, a): the strong probable-prime test, base reduced mod n first, a reduced base of 0 passes (the record convention).
is_prime(n): deterministic below 3.3e24 (bases 2..41). factor(n): trial division, then Pollard rho."""
import math, random

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)


def sprp(n, a):
    a %= n
    if a == 0:
        return True
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    x = pow(a, d, n)
    if x == 1 or x == n - 1:
        return True
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1:
            return True
    return False


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    return all(sprp(n, p) for p in SMALL)


def _rho(n, rng):
    while True:
        x = y = rng.randrange(2, n); c = rng.randrange(1, n); d = 1
        while d == 1:
            x = (x * x + c) % n; y = (y * y + c) % n; y = (y * y + c) % n; d = math.gcd(abs(x - y), n)
        if d != n:
            return d


def factor(n):
    f, d, rng = [], 3, random.Random(12345)
    while n % 2 == 0:
        f.append(2); n //= 2
    while d * d <= n and d < 10 ** 5:
        while n % d == 0:
            f.append(d); n //= d
        d += 2
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if is_prime(m):
            f.append(m)
        else:
            q = _rho(m, rng); stack += [q, m // q]
    return sorted(f)
