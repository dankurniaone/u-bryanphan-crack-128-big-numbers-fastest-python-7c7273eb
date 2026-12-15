# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/dankurniaone/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/dankurniaone/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

[Bounty page](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty above. `main.py` reads the one file in
`/input`, factors up to 128 integers (each up to 2^62 − 1), and writes
one line of prime factors per number to `/output`.

How it stays fast:

- Small factors up to 1000 come out through batched gcd against
  chunked products of primes, so most smooth numbers never reach the
  heavy machinery.
- Primality is deterministic Miller-Rabin with the seven bases that
  settle every n below 2^64. `pow` does the work in C.
- Squares split through `isqrt` instead of a rho walk.
- Everything else goes to Pollard rho with Brent's cycle search and a
  gcd every 128 steps. The batched product is what makes Python
  viable here: one gcd covers a whole batch of differences.
- Repeated inputs hit a cache. The brief allows duplicates.

Standard library only, single file, no network.
