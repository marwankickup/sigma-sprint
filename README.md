# Sigma Sprint — Divisor Sum Sprint

[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/marwankickup/sigma-sprint/rank.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/marwankickup/sigma-sprint/reward.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty [Divisor Sum Sprint](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3): given up to 128 integers up to 2^62 − 1, write the sum of all positive divisors (sigma) of each, as fast as possible in pure Python 3.13 standard library.

## Approach

Sigma is multiplicative, so the work is exact factorisation of 62-bit integers:

- Trial division by every prime below 1000 strips small factors (and settles small inputs outright once the trial prime passes the square root of what is left).
- A perfect-square shortcut via `math.isqrt` factors the root once and doubles its exponents.
- Deterministic Miller–Rabin with base sets tiered by size (the top tier decides every value below 2^64) recognises prime remainders, including strong pseudoprimes that fool small base sets.
- Pollard's rho with Brent's cycle search and a gcd batched every 128 steps splits what is left; the polynomial constant walks 1, 2, 3, … so a cycle that closes without a factor is retried with the next constant. The walk is fully deterministic, so repeated runs write identical bytes.
- Factorisations are cached per value, so repeated inputs and repeated subproblems are factored once.
- Sigma is accumulated as the product of `1 + p + … + p^e` per prime power, in exact Python integers.

The program reads the case from the input directory (`MAKEFUN_INPUT_DIR`, falling back to `/input`) and writes one answer per line to the output directory (`MAKEFUN_OUTPUT_DIR`, falling back to `/output`).

## Verification

- All four public examples pass byte-for-byte at line level.
- Fuzzed against a brute-force divisor sum on thousands of random values up to 10^12, plus construction-checked edge cases: the largest prime below 2^62, 2^61, 3^39, squares of large primes, 62-bit semiprimes, Carmichael numbers and published strong pseudoprimes.
- A synthetic worst-case batch matching the hidden-test bounds (7 semiprimes with both factors near 2^31, 11 further hard semiprimes, 110 mixed values) runs in roughly a fifth of the 1.4 s per-case cap.

## License

MIT — see `LICENSE`.
