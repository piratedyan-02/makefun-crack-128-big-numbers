[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![Rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/piratedyan-02/makefun-crack-128-big-numbers/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![Reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/piratedyan-02/makefun-crack-128-big-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# Crack 128 Big Numbers: Fastest Python Factorer

Entry for the make.fun bounty **"Crack 128 Big Numbers: Fastest Python
Factorer"** ($2,
https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb),
by @piratedyan-02.

Reads `N` (1 <= N <= 128) then `N` integers `X` (2 <= X <= 2^62 - 1) from
`/input/<id>.in` (`MAKEFUN_INPUT_DIR`, default `/input`) and writes one
line per number to `/output/<id>.out` (`MAKEFUN_OUTPUT_DIR`, default
`/output`): its prime factors with multiplicity, non-decreasing,
space-separated. With no `*.in` file present it reads stdin and writes
stdout, matching the bounty's public sample. Python 3.13, standard
library only, deterministic.

Cheapest test first, per number:

- **Primorial-GCD stripping**: `gcd(X, product of primes <= 1000)` in C
  decides whether any small factor exists; the Python trial-division loop
  runs only when one does.
- **Perfect-square check** via `math.isqrt`, so a prime square near 2^62
  splits instantly instead of costing Pollard rho ~sqrt(p) iterations.
- **Deterministic Miller-Rabin** for < 2^64 (7 known bases, C-speed
  modular exponentiation): 128 large primes factor in ~14 ms locally.
- **Limited Fermat search** (256 steps) for close factor pairs — the
  sample `1000000016000000063 = 1000000007 x 1000000009` splits in step 0.
- **Brent's Pollard rho** with batched GCD (every 128 steps, product
  accumulator reduced every 16 steps) and parameters derived
  deterministically from the number being factored: ~26 ms locally for a
  semiprime with two 31-bit factors.

Verified: public sample passes; 3,000 random values below 10^7 match
trial division exactly; constructed cases (2^62 - 1 =
`3 715827883 2147483647`, a prime near 2^62, a Mersenne prime and its
square, close pairs, three-factor products) re-multiply to the input
with every factor prime; a unique 128-number mixed batch (large primes,
close pairs, three-factor products, small-factor composites) completes
in ~0.54 s locally; two runs are byte-identical (same md5); the file
contract was exercised via `MAKEFUN_INPUT_DIR`/`MAKEFUN_OUTPUT_DIR`.

## Run

```sh
python3 main.py < sample.txt   # stdin/stdout, as in the bounty brief
python3 main.py                # reads /input/<id>.in, writes /output/<id>.out
```
