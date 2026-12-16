"""Sum of divisors sigma(X) for up to 128 integers X < 2^62.

Reads the single file in /input/ (<id>.in) and writes answers to
/output/<id>.out.  Falls back to stdin/stdout when /input has no file,
which is handy for local testing.

Method, per number:
  * strip small prime factors with gcds against primorial chunks
    (products of consecutive small primes, each chunk below 2^62),
    so one C-level gcd tests many primes at once;
  * deterministic Miller-Rabin for 64-bit integers, with smaller
    base sets for smaller inputs;
  * exact integer square root for perfect squares (and a cube check),
    so prime powers never reach the rho search;
  * Pollard's rho with Brent cycle detection and batched gcd for
    whatever composite remains, retrying with other constants and
    starting points if a cycle closes without a factor.

sigma is then the product over prime powers p^e of
(p^(e+1) - 1) / (p - 1), computed with exact integers throughout.
"""

import os
import sys
from math import gcd, isqrt

# ---------------------------------------------------------------------------
# Small primes and primorial chunks.
#
# _CHUNKS holds (product, [primes]) pairs covering every prime up to
# _SMALL_LIMIT.  Each product stays below 2^62 so gcd(n, product) is a
# single fast C call that tells us whether n shares any of those primes.
# ---------------------------------------------------------------------------

_SMALL_LIMIT = 1000


def _build_chunks(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    chunks = []
    product = 1
    primes = []
    for p in range(2, limit + 1):
        if not sieve[p]:
            continue
        if product * p >= 1 << 62:
            chunks.append((product, primes))
            product = 1
            primes = []
        product *= p
        primes.append(p)
    if primes:
        chunks.append((product, primes))
    return chunks


_CHUNKS = _build_chunks(_SMALL_LIMIT)

# Product of every prime up to the limit, as one integer.  A single
# gcd against it (a C call on a ~1400-bit number) is far cheaper than
# walking the chunks, so numbers with no small factor -- most primes
# and hard semiprimes -- skip the chunk loop entirely.  Only when
# this gcd exceeds 1 do we walk the chunks to extract the factors.
_PRIMORIAL = 1
for _product, _primes in _CHUNKS:
    _PRIMORIAL *= _product

# ---------------------------------------------------------------------------
# Deterministic Miller-Rabin.
#
# Base sets are the published ones that decide every integer below the
# stated bound; the seven-base set decides everything below 2^64.
# ---------------------------------------------------------------------------


def is_prime(n):
    """Exact primality for n < 2^64.

    Callers only pass numbers already stripped of prime factors up to
    _SMALL_LIMIT (or roots/factors of such numbers, which inherit the
    property), so no trial division is repeated here.
    """
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        if a % n == 0:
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


# ---------------------------------------------------------------------------
# Pollard-Brent factor search.
# ---------------------------------------------------------------------------


def _pollard_brent(n):
    """Return a nontrivial factor of composite n.

    Tries polynomial x^2 + c from a fixed start, and moves on to the
    next constant/start whenever a cycle closes without a factor
    (which happens for x^2 + 1 on some inputs), so the search is
    fully deterministic.
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    batch = 256
    for c in (1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        y = 2 + c
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                take = batch if batch < r - k else r - k
                for _ in range(take):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += take
            r <<= 1
        if g == n:
            # The batch overshot: replay it one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                continue  # this polynomial failed; try the next one
        return g
    # Unreachable in practice for n < 2^62; keep a plain fallback.
    d = 2
    while n % d:
        d += 1
    return d


# ---------------------------------------------------------------------------
# Factorisation into a {prime: exponent} dict, then sigma.
# ---------------------------------------------------------------------------


def _factor_into(n, factors):
    """Add the prime factorisation of n (> 1, no small factors) to dict."""
    if n == 1:
        return
    if is_prime(n):
        factors[n] = factors.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n:
        # Factor the root once, then double its exponents.
        sub = {}
        _factor_into(root, sub)
        for p, e in sub.items():
            factors[p] = factors.get(p, 0) + 2 * e
        return
    # Cube check: float cube root is only a guess, verified exactly.
    guess = round(n ** (1.0 / 3.0))
    for cand in (guess - 1, guess, guess + 1):
        if cand > 1 and cand * cand * cand == n:
            sub = {}
            _factor_into(cand, sub)
            for p, e in sub.items():
                factors[p] = factors.get(p, 0) + 3 * e
            return
    # A short Fermat search: products of two close primes (which a
    # floating-point square root can mistake for a square) split in a
    # few steps here, while 128 steps cost little against a rho run.
    a = root + 1
    b2 = a * a - n
    for _ in range(128):
        b = isqrt(b2)
        if b * b == b2:
            _factor_into(a - b, factors)
            _factor_into(a + b, factors)
            return
        b2 += 2 * a + 1
        a += 1
    d = _pollard_brent(n)
    _factor_into(d, factors)
    _factor_into(n // d, factors)


def sigma(n):
    """Exact sum of all positive divisors of n."""
    factors = {}
    m = n
    if gcd(m, _PRIMORIAL) > 1:
        for product, primes in _CHUNKS:
            if m == 1:
                break
            if primes[0] * primes[0] > m:
                break  # all primes up to sqrt(m) stripped: m is prime
            if gcd(m, product) == 1:
                continue
            for p in primes:
                if m % p == 0:
                    e = 0
                    while m % p == 0:
                        m //= p
                        e += 1
                    factors[p] = e
                    if m == 1:
                        break
    if m > 1:
        if m <= _SMALL_LIMIT * _SMALL_LIMIT and factors:
            # Every prime up to sqrt(m) was stripped above, so the
            # leftover can only be prime.  (With no small factor at
            # all, m <= limit^2 would itself be a small prime power
            # or product the gcd would have caught, so this branch
            # is only reached after real stripping.)
            factors[m] = factors.get(m, 0) + 1
        else:
            _factor_into(m, factors)
    result = 1
    for p, e in factors.items():
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def solve(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return b""
    count = numbers[0]
    cache = {}
    out = []
    for x in numbers[1:1 + count]:
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        out.append(str(ans))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = "/input"
    name = None
    if os.path.isdir(in_dir):
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
