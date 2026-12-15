"""Fastest Python factorer for up to 128 integers below 2^62.

Pipeline per number:
  1. Batch-GCD sweep against the primorial of the primes below 2000
     (one big-integer gcd in C finds every small prime factor at once).
  2. Perfect square / cube checks via integer roots.
  3. Deterministic Miller-Rabin: small-base sets below their proven
     strong-pseudoprime thresholds, otherwise the seven bases proven
     to decide every integer below 2^64.
  4. Hart's one-line factoring for small multipliers, which catches
     factor pairs whose ratio is near a small rational (close primes,
     q near 3p or 4p, ...) in a handful of integer square roots.
  5. Pollard-Brent rho with batched gcd, an unrolled advance phase and
     deferred product reduction in the batch phase.
"""

import os
from math import cbrt, gcd, isqrt, prod


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit) if sieve[i]]


_SMALL_PRIMES = _primes_below(2000)
_PRIMORIAL = prod(_SMALL_PRIMES)
# A leftover with no prime factor below 2000 and below 2000**2 is prime.
_PRIME_BELOW = 2000 * 2000

# Deterministic Miller-Rabin base sets.  The first three are the first
# prime bases, valid strictly below the smallest strong pseudoprime to
# them; the last set is proven for every integer below 2**64.
_BASES_SMALL = (2, 3, 5)
_BASES_MEDIUM = (2, 3, 5, 7)
_BASES_LARGE = (2, 3, 5, 7, 11)
_BASES_64BIT = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic primality for odd n with no factor below 2000."""
    if n < 25326001:
        bases = _BASES_SMALL
    elif n < 3215031751:
        bases = _BASES_MEDIUM
    elif n < 2152302898747:
        bases = _BASES_LARGE
    else:
        bases = _BASES_64BIT
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _hart_factor(n):
    """Hart's one-line factoring with small multipliers.

    For each k, if ceil(sqrt(k*n))**2 - k*n is a perfect square b**2,
    then gcd(ceil(sqrt(k*n)) - b, n) splits n.  This fires when two
    factors of n have a ratio near a small rational u/v with u*v = k.
    Multipliers k = 2 (mod 4) can never work by parity, so skip them.
    """
    for k in range(1, 17):
        if k % 4 == 2:
            continue
        a = isqrt(k * n)
        if a * a < k * n:
            a += 1
        b2 = a * a - k * n
        b = isqrt(b2)
        if b * b == b2:
            g = gcd(a - b, n)
            if 1 < g < n:
                return g
    return None


def _rho_factor(n):
    """Pollard-Brent rho: return a nontrivial factor of composite n."""
    y0 = 2
    while True:
        split = _rho_attempt(n, y0)
        if split is not None:
            return split
        # The batch caught every factor at the same step, so no single
        # factor could be isolated; retry from another starting point.
        y0 += 1


def _rho_attempt(n, y0):
    y = y0
    g = 1
    r = 1
    q = 1
    ys = y
    x = y
    while g == 1:
        x = y
        # Advance phase, unrolled by eight: y walks r steps ahead of x.
        rr = r
        while rr >= 8:
            y = (y * y + 1) % n
            y = (y * y + 1) % n
            y = (y * y + 1) % n
            y = (y * y + 1) % n
            y = (y * y + 1) % n
            y = (y * y + 1) % n
            y = (y * y + 1) % n
            y = (y * y + 1) % n
            rr -= 8
        for _ in range(rr):
            y = (y * y + 1) % n
        # Batch phase: another r steps, accumulating the product of
        # differences (x - y) and taking one gcd per 128 steps.  The
        # product is reduced modulo n only every four steps.
        k = 0
        while k < r and g == 1:
            ys = y
            lim = 128 if r - k > 128 else r - k
            full = lim // 4 * 4
            for _ in range(0, full, 4):
                y = (y * y + 1) % n
                d1 = x - y
                y = (y * y + 1) % n
                d2 = x - y
                y = (y * y + 1) % n
                d3 = x - y
                y = (y * y + 1) % n
                q = q * d1 * d2 * d3 * (x - y) % n
            for _ in range(lim - full):
                y = (y * y + 1) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += 128
        r *= 2
    if g == n:
        # The batch product caught every factor at once; replay the
        # last batch one step at a time to isolate a single factor.
        while True:
            ys = (ys * ys + 1) % n
            g = gcd(x - ys, n)
            if g > 1:
                return g if g < n else None
    return g


def _factor(n, out):
    """Append the prime factors of n (unsorted) to out."""
    # Batch-GCD sweep: one gcd against the primorial reveals every
    # prime factor below 2000 (the gcd itself is squarefree).
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        rest = g
        for p in _SMALL_PRIMES:
            if rest == 1:
                break
            if p * p > rest:
                # What remains of the gcd is a single prime factor.
                while n % rest == 0:
                    out.append(rest)
                    n //= rest
                break
            if rest % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                rest //= p
        if n == 1:
            return
    # Every prime factor of what is left exceeds 2000; that invariant
    # also holds for every piece split off below.
    stack = [n]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        if n < _PRIME_BELOW:
            out.append(n)
            continue
        root = isqrt(n)
        if root * root == n:
            stack.append(root)
            stack.append(root)
            continue
        # Perfect cubes: a float cube root lands within a step or two
        # of the true root at this size, so check the neighbourhood.
        approx = int(cbrt(n))
        cube_root = 0
        for cand in (approx - 1, approx, approx + 1, approx + 2):
            if cand > 1 and cand * cand * cand == n:
                cube_root = cand
                break
        if cube_root:
            stack.append(cube_root)
            stack.append(cube_root)
            stack.append(cube_root)
            continue
        if _is_prime(n):
            out.append(n)
            continue
        split = _hart_factor(n)
        if split is None:
            split = _rho_factor(n)
        stack.append(split)
        stack.append(n // split)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as handle:
        tokens = handle.read().split()
    count = int(tokens[0])
    cache = {}
    lines = []
    for token in tokens[1 : 1 + count]:
        n = int(token)
        line = cache.get(n)
        if line is None:
            factors = []
            _factor(n, factors)
            factors.sort()
            line = " ".join(map(str, factors))
            cache[n] = line
        lines.append(line)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as handle:
        handle.write("\n".join(lines))
        handle.write("\n")


if __name__ == "__main__":
    main()
