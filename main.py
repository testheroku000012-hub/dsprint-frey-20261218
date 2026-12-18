"""Sigma(X) for up to 128 integers below 2^62, as fast as Python allows.

Strategy, in the order a hard number meets it:

1. One gcd against the primorial of the primes up to 1000 decides whether
   any small factor exists; only then is trial division done, to strip
   those factors with their exponents.  Primes and balanced semiprimes
   skip the trial loop entirely.
2. Perfect squares are split by isqrt, so prime squares and fourth
   powers never reach a rho walk.
3. Primality is Baillie-PSW shaped: strong Miller-Rabin to bases 2 and
   325, then a strong Lucas test with Q = 1 and the smallest P >= 3 with
   Jacobi(P^2 - 4, n) = -1.  No BPSW pseudoprime is known below 2^64,
   and the extra Miller-Rabin base is cheap insurance.  The Lucas chain
   needs two modular multiplications per bit, which beats the five
   extra pow() calls of a seven-base deterministic Miller-Rabin set.
4. A composite rest first meets Pollard's p-1 method in stages
   (bounds 2000, 5000, 10000).  Each stage is a single built-in pow()
   with a huge exponent, so the exponentiation runs in C: when p - 1
   is smooth for either prime factor, the factor falls out for the
   price of a few thousand C multiplications instead of tens of
   thousands of Python rho steps.
5. Between the first and the deeper p-1 stages, a Brent rho walk runs
   with a phase cap, so a small factor is found by rho before paying
   for deeper p-1 stages.  The walk is resumable: if p-1 also fails,
   Brent continues from the exact state where it paused instead of
   restarting, with the polynomial constant bumped whenever a walk
   closes without a factor (the x^2 + 1 traps in the brief).
"""

import os
from math import gcd, isqrt


def _primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, ok in enumerate(sieve) if ok]


SMALL = _primes(1000)
SMALL_SET = frozenset(SMALL)
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p


def _jacobi(a, n):
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def is_prime(n):
    """Primality for odd n coprime to the primes up to 1000 (n > 1000
    in every call from factor()); small n is answered from the sieve."""
    if n < 1000:
        return n in SMALL_SET
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 325):
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    # Strong Lucas test, Q = 1, D = P^2 - 4, Jacobi(D, n) = -1.
    p = 3
    while True:
        disc = p * p - 4
        g = gcd(disc, n)
        if 1 < g < n:
            return False
        j = _jacobi(disc, n)
        if j == -1:
            break
        if j == 0:
            return False
        p += 1
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Lucas chain for (V_k, V_{k+1}) with V_0 = 2, V_1 = p, Q = 1:
    # V_2k = V_k^2 - 2 and V_{2k+1} = V_k * V_{k+1} - p.
    vk = p
    vk1 = (p * p - 2) % n
    for bit in bin(d)[3:]:
        if bit == "0":
            vk, vk1 = (vk * vk - 2) % n, (vk * vk1 - p) % n
        else:
            vk, vk1 = (vk * vk1 - p) % n, (vk1 * vk1 - 2) % n
    if vk == 0:
        return True
    if vk == 2 or vk == n - 2:
        # V_d = +/-2 only gives D * U_d^2 = 0 (mod n); check U_d itself
        # via 2 * V_{d+1} = p * V_d + D * U_d, so a squared prime
        # factor cannot slip through as a false prime.
        return (2 * vk1 - p * vk) * pow(disc, -1, n) % n == 0
    for _ in range(s - 1):
        vk = (vk * vk - 2) % n
        if vk == 0:
            return True
    return False


_STAGES = None


def _pm1_stages():
    """Exponent ratios between lcm(1..B) for B = 2000, 5000, 10000,
    built once, only when a composite actually needs factoring."""
    global _STAGES
    if _STAGES is None:
        stages = []
        prev = 1
        primes = _primes(10000)
        for bound in (2000, 5000, 10000):
            ratio = 1
            for prime in primes:
                if prime > bound:
                    break
                power = prime
                while power * prime <= bound:
                    power *= prime
                if prime <= prev:
                    old = prime
                    while old * prime <= prev:
                        old *= prime
                    power //= old
                if power > 1:
                    ratio *= power
            stages.append(ratio)
            prev = bound
        _STAGES = stages
    return _STAGES


def _pm1(n, ratios, base):
    """Pollard p-1: raise base through each stage ratio, checking
    gcd(base - 1, n) after every stage.  Returns (factor, base);
    factor is None when no stage split n (including gcd == n, where
    both prime factors were smooth at once and Brent must separate)."""
    for ratio in ratios:
        base = pow(base, ratio, n)
        g = gcd(base - 1, n)
        if 1 < g < n:
            return g, base
        if g == n:
            return None, base
    return None, base


def _brent(n, state=None, cap_r=None):
    """One nontrivial factor by Pollard-Brent, or (None, state) when
    the phase cap is hit, so the walk can resume later unchanged."""
    if state is None:
        c, y, r = 1, 2, 1
    else:
        c, y, r = state
    while True:
        g = 1
        q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                block = 128 if r - k > 128 else r - k
                for _ in range(block):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += block
            r <<= 1
            if g == 1 and cap_r is not None and r > cap_r:
                return None, (c, y, r)
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g, None
        # This polynomial closed without a factor; try the next one.
        c += 1
        y, r = 2, 1
        if cap_r is not None:
            return None, (c, y, r)


def _find_factor(n):
    """A nontrivial factor of composite n, coprime to small primes
    and not a perfect square."""
    stages = _pm1_stages()
    factor, base = _pm1(n, stages[:1], 2)
    if factor:
        return factor
    factor, state = _brent(n, cap_r=2048)
    if factor:
        return factor
    # Deeper p-1 stages cost milliseconds of pow(); they only pay when
    # the remaining Brent walk is expected to be long, which needs a
    # large n.  For n below 2^44 the capped walk already showed the
    # small factor is not tiny, so the other factor is bounded and
    # resuming Brent is the cheaper finish.
    if n > 1 << 44:
        factor, base = _pm1(n, stages[1:], base)
        if factor:
            return factor
    factor, _ = _brent(n, state=state)
    return factor


def _factor(n, out):
    if n == 1:
        return
    root = isqrt(n)
    if root * root == n:
        _factor(root, out)
        _factor(root, out)
        return
    if is_prime(n):
        out.append(n)
        return
    d = _find_factor(n)
    _factor(d, out)
    _factor(n // d, out)


def sigma(x):
    """Sum of all positive divisors of x, from its prime factorisation."""
    result, rest = 1, x
    if gcd(rest, PRIMORIAL) != 1:
        for p in SMALL:
            if p * p > rest:
                break
            if rest % p == 0:
                term = 1
                while rest % p == 0:
                    rest //= p
                    term = term * p + 1
                result *= term
            if rest == 1:
                return result
    if rest > 1:
        primes = []
        _factor(rest, primes)
        primes.sort()
        i = 0
        while i < len(primes):
            p, term = primes[i], 1
            while i < len(primes) and primes[i] == p:
                term = term * p + 1
                i += 1
            result *= term
    return result


def main():
    cache = {}
    for name in os.listdir("/input"):
        if not name.endswith(".in"):
            continue
        with open("/input/" + name, "rb") as fh:
            data = fh.read().split()
        count = int(data[0])
        lines = []
        for token in data[1 : 1 + count]:
            x = int(token)
            value = cache.get(x)
            if value is None:
                value = cache[x] = sigma(x)
            lines.append(str(value))
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
