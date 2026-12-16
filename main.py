#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Sigma Kilat: exact divisor sums for up to 128 integers below 2**62.

sigma is multiplicative, so the job is fast exact factorisation.  The
pipeline, cheapest test first:

* the power of two comes off via the lowbit;
* a primorial gate -- one C-speed gcd against the product of the odd
  primes below 1000 -- replaces 167 trial divisions and strips every
  small factor (smooth numbers finish here);
* perfect squares peel off with isqrt, primality is decided by
  deterministic Miller-Rabin (bases 2, 7, 61 below 4,759,123,141; the
  7-base set proven for all n < 2**64 above that), and perfect cubes
  peel off with a float cube root corrected by exact integer checks;
* a second primorial gate (primes 1000..10000, built lazily) clears
  medium factors of known composites, and a short Fermat search catches
  products of two close primes;
* what remains is split by Pollard's rho in Brent's form (the advance
  half of each round accumulates no product, so it is cheap), with the
  gcd batched every 128 steps and the difference product accumulated
  in unrolled chunks of eight.  If rho runs long -- the signature of a
  genuinely hard semiprime -- it pauses once for a
  Pollard p-1 stage (one C-speed modular exponentiation, which splits
  the number whenever a prime factor p has 3000-smooth p - 1) before
  resuming.  Polynomial constants are hashed deterministically from n,
  so runs are byte-identical and the x**2 + 1 from 2 failure mode of
  the brief cannot occur; a collapsed gcd backtracks, and an over-long
  walk restarts with the next constant.

sigma is the product of (p**(e+1) - 1) // (p - 1) over prime powers, in
exact Python integers, so sums past 2**64 are fine.  No randomness, no
network, standard library only.
"""

import os
from math import gcd, isqrt, prod


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i:limit + 1:i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(3, limit + 1, 2) if sieve[i]]


def _prod_tree(values):
    """Product of many ints by pairwise multiplication (faster than prod
    once the running product is thousands of bits)."""
    vals = list(values)
    while len(vals) > 1:
        nxt = [vals[i] * vals[i + 1] for i in range(0, len(vals) - 1, 2)]
        if len(vals) & 1:
            nxt.append(vals[-1])
        vals = nxt
    return vals[0] if vals else 1


_SMALL = _primes_upto(1000)          # odd primes below 1000
_PRIMORIAL = prod(_SMALL)            # their product, for the gcd gate
_EXT = None                          # lazy: (primes 1000..10000, primorial)
_P1_EXP = None                       # lazy: lcm(1..3000) for Pollard p-1
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # exact < 2**64


def _is_prime(n):
    """Deterministic Miller-Rabin; n odd, no prime factor below 1000."""
    if n < 1000000:
        return True  # a composite would have a factor below 1000
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Bases 2, 7, 61 decide every n < 4,759,123,141.
    for a in (2, 7, 61) if n < 4759123141 else _BASES:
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


def _ext_gate():
    global _EXT
    if _EXT is None:
        primes = [p for p in _primes_upto(10000) if p > 1000]
        _EXT = (primes, _prod_tree(primes))
    return _EXT


def _p1_factor(n):
    """One Pollard p-1 stage: split n if some prime factor p has
    3000-smooth p - 1.  Returns a nontrivial factor or None."""
    global _P1_EXP
    if _P1_EXP is None:
        powers = []
        for p in _primes_upto(3000):
            q = p
            while q * p <= 3000:
                q *= p
            powers.append(q)
        # _primes_upto omits 2; its largest power <= 3000 is 2**11.
        _P1_EXP = _prod_tree([2048] + powers)
    g = gcd(pow(2, _P1_EXP, n) - 1, n)
    return g if 1 < g < n else None


_P1_AT_R = 2048  # rho block size at which the p-1 stage is tried once


def _rho(n):
    """A nontrivial factor of composite n, by Pollard's rho.

    Brent's cycle search: each power-of-two round first advances y by r
    cheap steps (no product accumulation), then steps another r while
    accumulating differences into q in unrolled chunks of eight between
    reductions, with one gcd per 128 steps.  At the _P1_AT_R round a
    p-1 stage is tried once.  Constants come from a splitmix64 hash
    of n, so the walk is deterministic.
    """
    seed = n ^ 0x9E3779B97F4A7C15
    while True:
        seed = (seed + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = seed
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        z ^= z >> 31
        y = z % n
        c = (z >> 17) % (n - 3) + 1
        if c == n - 2:  # x**2 - 2 is degenerate for rho
            c = 1
        q = 1
        r = 1
        p1_tried = False
        while r <= 262144:
            if r == _P1_AT_R and not p1_tried:
                p1_tried = True
                g = _p1_factor(n)
                if g is not None:
                    return g
            x = y
            rem = r
            while rem >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rem -= 8
            while rem:
                y = (y * y + c) % n
                rem -= 1
            done = 0
            while done < r:
                ys = y
                lim = 128 if r - done > 128 else r - done
                rem = lim
                while rem >= 8:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    rem -= 8
                while rem:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    rem -= 1
                g = gcd(q, n)
                done += lim
                if g > 1:
                    if g == n:
                        # Both factors landed in this block; replay it
                        # one step at a time to isolate one of them.
                        g = 1
                        while g == 1:
                            ys = (ys * ys + c) % n
                            g = gcd(x - ys, n)
                    if g != n:
                        return g
                    break  # collapsed outright: next polynomial
            else:
                r <<= 1
                continue
            break
        # Over-long walk or collapsed gcd: retry with the next constant.


def _sigma(n):
    """Exact sum of all positive divisors of n (2 <= n < 2**62)."""
    factors = {}
    low = n & -n
    if low > 1:
        factors[2] = low.bit_length() - 1
        n //= low
    if n > 1:
        g = gcd(n, _PRIMORIAL)
        if g > 1:
            # g is the squarefree product of the small primes dividing n.
            for p in _SMALL:
                if g == 1:
                    break
                if p * p > g:
                    p = g  # what is left of g is itself prime
                if g % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    factors[p] = e
                    g //= p
    # Stack of (leftover, exponent multiplier, extended-gate-checked).
    # Every leftover is coprime to the primorial below 1000.
    stack = [(n, 1, False)] if n > 1 else []
    while stack:
        m, mult, ext = stack.pop()
        if m == 1:
            continue
        if m < 1000000:
            factors[m] = factors.get(m, 0) + mult
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append((r, mult * 2, ext))
            continue
        if _is_prime(m):
            factors[m] = factors.get(m, 0) + mult
            continue
        # Perfect cube?  Float root, corrected and checked exactly.
        r = int(round(m ** (1.0 / 3.0)))
        while (r + 1) ** 3 <= m:
            r += 1
        while r ** 3 > m:
            r -= 1
        if r ** 3 == m:
            stack.append((r, mult * 3, ext))
            continue
        if not ext:
            primes, primorial = _ext_gate()
            g = gcd(m, primorial)
            if g > 1:
                for p in primes:
                    if g == 1:
                        break
                    if p * p > g:
                        p = g
                    if g % p == 0:
                        e = 0
                        while m % p == 0:
                            m //= p
                            e += 1
                        factors[p] = factors.get(p, 0) + mult * e
                        g //= p
                stack.append((m, mult, True))
                continue
            ext = True
        if m > 1 << 40:
            # Short Fermat search for a product of two close primes.
            a = isqrt(m) + 1
            for _ in range(64):
                b2 = a * a - m
                b = isqrt(b2)
                if b * b == b2:
                    stack.append((a - b, mult, True))
                    stack.append((a + b, mult, True))
                    break
                a += 1
            else:
                d = _rho(m)
                stack.append((d, mult, True))
                stack.append((m // d, mult, True))
        else:
            d = _rho(m)
            stack.append((d, mult, True))
            stack.append((m // d, mult, True))
    result = 1
    for p, e in factors.items():
        result *= p + 1 if e == 1 else (pow(p, e + 1) - 1) // (p - 1)
    return result


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
    else:  # local fallback; the grader always provides /input/<id>.in
        import sys
        data = sys.stdin.buffer.read()
        name = None
    nums = data.split()
    count = int(nums[0])
    cache = {}
    out = []
    for tok in nums[1:count + 1]:
        x = int(tok)
        hit = cache.get(x)
        if hit is None:
            hit = _sigma(x)
            cache[x] = hit
        out.append(str(hit))
    payload = ("\n".join(out) + "\n").encode()
    if name is not None:
        stem = name[:-3] if name.endswith(".in") else name
        try:
            fh = open("/output/" + stem + ".out", "wb")
        except OSError:
            os.makedirs("/output", exist_ok=True)
            fh = open("/output/" + stem + ".out", "wb")
        with fh:
            fh.write(payload)
    else:
        import sys
        sys.stdout.buffer.write(payload)


if __name__ == "__main__":
    main()
