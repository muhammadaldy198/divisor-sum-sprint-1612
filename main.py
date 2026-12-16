# Divisor-sum sprint: sigma(X) for up to 128 integers below 2^62.
#
# Pipeline per number, cheapest test first:
#   1. Strip small prime factors with C-speed gcd against primorial
#      chunks (primes up to 1000 packed into <2^62 products), so
#      smooth composites never reach the expensive machinery.
#   2. Deterministic Miller-Rabin for <2^64 (seven known bases,
#      built-in pow does the modular exponentiation in C): primes,
#      the likeliest hidden kind, finish here.
#   3. Perfect-power peel (square via isqrt, then prime exponents)
#      so p^k collapses to factoring p once.
#   4. Brent's Pollard rho with batched gcd for the hard remainder
#      (balanced semiprimes), seeded deterministically from X so
#      every run is byte-identical.
# Sigma is then assembled multiplicatively from the factorisation.
# Pure standard library, no imports beyond sys/math basics.

import sys
from math import gcd, isqrt


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(2, limit + 1) if sieve[i]]


_PRIMES = _small_primes()

# Pack the small primes into chunk products below 2^62; one gcd per
# chunk in C replaces up to a dozen Python-level trial divisions.
_CHUNKS = []
_cur = 1
_cur_primes = []
for _p in _PRIMES:
    if _cur * _p >= (1 << 62):
        _CHUNKS.append((_cur, _cur_primes))
        _cur, _cur_primes = 1, []
    _cur *= _p
    _cur_primes.append(_p)
if _cur_primes:
    _CHUNKS.append((_cur, _cur_primes))

_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _iroot(n, k):
    # Floor k-th root via float seed + Newton correction; n < 2^62
    # keeps the float seed within a few units of the true root.
    if k == 2:
        return isqrt(n)
    x = int(round(n ** (1.0 / k)))
    if x < 1:
        x = 1
    while pow(x + 1, k) <= n:
        x += 1
    while pow(x, k) > n:
        x -= 1
    return x


def _perfect_power(n):
    # Return (base, exp) with exp maximal-ish (prime exponents only,
    # recursion in the caller handles composite exponents), or None.
    r = isqrt(n)
    if r * r == n:
        return r, 2
    max_k = n.bit_length()
    for k in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61):
        if k > max_k:
            break
        r = _iroot(n, k)
        if r > 1 and pow(r, k) == n:
            return r, k
    return None


def _rho(n):
    # Brent's cycle search, gcd batched every 8 steps with the batch
    # product left unreduced (measured fastest on 31-bit semiprime
    # factors: the deferred product stays under ~500 bits, so C
    # bignum multiplication beats a Python-level mod per step).
    # The seed and polynomial constant derive from n alone: fully
    # deterministic, and a failed polynomial retries with the next
    # constant.
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = (n % 1000003) + 2
        m = 8
        g = 1
        r = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                q = 1
                for _ in range(lim):
                    y = (y * y + c) % n
                    q *= x - y
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _factor(n, out):
    # Multiply prime-power contributions of n into out (a list used
    # as a mutable sigma accumulator per prime power is awkward, so
    # collect (prime, exp) pairs instead).
    if n == 1:
        return
    if is_prime(n):
        out.append((n, 1))
        return
    pp = _perfect_power(n)
    if pp is not None:
        base, exp = pp
        sub = []
        _factor(base, sub)
        for p, e in sub:
            out.append((p, e * exp))
        return
    d = _rho(n)
    _factor(d, out)
    _factor(n // d, out)


_SIGMA_CACHE = {}


def sigma(x):
    if x <= 1:
        return 1
    hit = _SIGMA_CACHE.get(x)
    if hit is not None:
        return hit
    fac = {}
    n = x
    # Strip small factors chunk by chunk; stop early once the
    # remainder is 1 or provably prime-sized against the chunk.
    for prod, primes in _CHUNKS:
        if n == 1:
            break
        if gcd(n, prod) == 1:
            continue
        for p in primes:
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = fac.get(p, 0) + e
                if n == 1:
                    break
    if n > 1:
        rest = []
        _factor(n, rest)
        for p, e in rest:
            fac[p] = fac.get(p, 0) + e
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    _SIGMA_CACHE[x] = total
    return total


def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    nums = list(map(int, data))
    count = nums[0]
    values = nums[1 : 1 + count]
    if len(values) < count:  # tolerate a missing count line
        values = nums
    out = "\n".join(str(sigma(v)) for v in values)
    sys.stdout.write(out + "\n")


if __name__ == "__main__":
    main()
