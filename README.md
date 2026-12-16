# Sigma Kilat — Primorial Gate, p−1 Pause, Brent Rho

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Oksidasi13/divisor-sprint-01/rank.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Oksidasi13/divisor-sprint-01/reward.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard)

Entry for the make.fun bounty
[Divisor Sum Sprint: Fastest Python](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
([leaderboard](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard)):
given `N` (1–128) and `N` integers `X` with `2 <= X <= 2^62 - 1`, print the
exact sum of all positive divisors `sigma(X)`, one per line.

## Approach

`sigma` is multiplicative, so the whole job is fast exact factorisation of
62-bit integers, cheapest test first:

1. **Primorial gate.** The power of two comes off via the lowbit, then one
   C-speed `gcd` against the product of the odd primes below 1000 replaces
   167 trial divisions (~1.8 µs vs ~15 µs per number locally) and strips
   every small factor — smooth numbers and repeated small factors finish
   here. A leftover below `1000^2` with no small factor is prime outright.
2. **Squares and cubes** peel off with `math.isqrt` and a float cube root
   corrected by exact integer checks, so a squared prime near `2^31` never
   reaches Pollard's rho; the root is factored once with multiplied
   exponent.
3. **Primality** is deterministic Miller–Rabin: bases `{2, 7, 61}` below
   4,759,123,141, and the 7-base set
   `{2, 325, 9375, 28178, 450775, 9780504, 1795265022}` proven for every
   `n < 2^64` above that — strong pseudoprimes to small prime bases and
   Carmichael numbers are judged correctly. The modular exponentiation is
   the C-implemented built-in `pow`.
4. **Medium factors**: a second primorial gate (primes 1000–10000, built
   lazily only when a composite needs it) clears them in one gcd, and a
   short Fermat search (64 steps) catches products of two close primes.
5. **Hard composites** are split by Pollard's rho in Brent's power-of-two
   form — the advance half of each round accumulates no product, so it
   is cheap — with the gcd batched every 128 steps and the difference
   product accumulated in unrolled chunks of eight between reductions.
   If rho runs long, the signature of a genuinely hard semiprime, it
   pauses once for a **Pollard p−1 stage**: a single C-speed modular
   exponentiation that splits the number whenever a prime factor `p` has
   3000-smooth `p − 1` (roughly a fifth of random 31-bit semiprimes,
   locally), then resumes where it left off. Polynomial constants are
   hashed deterministically from `n` (splitmix64), so output is
   byte-identical across runs and the `x^2 + 1` from 2 failure mode cannot
   occur; a collapsed gcd backtracks step by step, and an over-long walk
   restarts with the next constant.
6. **Sigma** is the product of `(p^(e+1) − 1) / (p − 1)` over prime
   powers, in exact Python integers — sums past `2^64` are fine.

Repeated inputs are memoised. No randomness, no network, standard library
only, single file.

## Running

The grader runs `python3 -P -s main.py`; the program reads the single file
in `/input/` (`<id>.in`: `N`, then `N` lines each holding one `X`) and
writes the answers to `/output/<id>.out`, one per line.

Locally, without `/input`, it falls back to standard input/output:

```sh
printf '3\n12\n999999937\n4611686018427387903\n' | python3 main.py
# 28
# 999999938
# 6148914702689763328
```

## License

MIT — see [LICENSE](LICENSE).
