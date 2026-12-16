# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/theo1603/makefun-divisor-sprint-1216/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/theo1603/makefun-divisor-sprint-1216/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Prints the exact sum of divisors sigma(X) for up to 128 integers
X < 2^62, as fast as plain Python 3.13 allows. It reads the single
file in `/input/` (`<id>.in`: a count N, then N lines each holding
one X) and writes one answer per line to `/output/<id>.out`. When
`/input` has no file it falls back to stdin/stdout, which is handy
for local testing.

## How it works

Each number is factored, and sigma is the product over prime powers
p^e of (p^(e+1) - 1) / (p - 1), in exact integer arithmetic
throughout, so answers past 2^64 are fine.

- Small factors are stripped with gcds against primorial chunks
  (products of consecutive primes up to 1000). One gcd against the
  full primorial first lets numbers with no small factor skip the
  chunk loop entirely.
- Primality is deterministic Miller-Rabin for 64-bit integers, with
  smaller published base sets for smaller inputs, so strong
  pseudoprimes and Carmichael numbers are judged correctly.
- Perfect squares and cubes are caught with exact integer roots, so
  prime powers never reach the factor search; a short Fermat search
  then splits products of two close primes.
- Anything composite left goes to Pollard's rho with Brent cycle
  detection and batched gcd, retrying with other constants and
  starting points if a cycle closes without a factor (as x^2 + 1
  does on some inputs). The search is fully deterministic, and
  repeated inputs are answered from a cache.

## Run

```
python3 -P -s main.py < input.txt
```

with `input.txt` holding N on the first line and one X per line
after it. Standard library only, no network.
