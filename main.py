"""Factor up to 128 integers below 2^62 into primes, fastest first.

Pipeline per number, cheapest test first: primorial-GCD stripping of
prime factors <= 1000, perfect-square check, deterministic Miller-Rabin
for < 2^64, a short Fermat search for close factor pairs, then Brent's
Pollard rho with batched GCD.  Standard library only, deterministic.
"""
import os
import sys
from math import gcd, isqrt
from pathlib import Path


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, v in enumerate(sieve) if v]


_SMALL = _primes_upto(1000)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p

# Deterministic Miller-Rabin bases for n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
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


def _splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return x ^ (x >> 31)


def _rho(n):
    """Return a nontrivial factor of composite n (Brent's Pollard rho)."""
    if n % 2 == 0:
        return 2
    seed = n
    while True:
        seed = _splitmix64(seed)
        y = seed % n
        c = _splitmix64(seed) % (n - 3) + 1  # avoid c = 0 and c = n - 2
        g = r = q = 1
        x = ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                # Reduce the product accumulator every 16 steps: the
                # intermediate stays below ~1000 bits, so the multiply
                # is C-speed and we skip most modular reductions.
                while lim >= 16:
                    for _ in range(16):
                        y = (y * y + c) % n
                        q *= x - y
                    q %= n
                    lim -= 16
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # Backtrack through the last batch one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Degenerate parameters for this n; retry with the next seed.


def _fermat(n, steps=256):
    """Split n if it has a factor pair close to sqrt(n), else None."""
    a = isqrt(n)
    if a * a == n:
        return a
    a += 1
    b2 = a * a - n
    for _ in range(steps):
        b = isqrt(b2)
        if b * b == b2:
            if a - b > 1:
                return a - b
            return None
        b2 += 2 * a + 1
        a += 1
    return None


def _factor_into(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    stack = [n]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        if gcd(n, _PRIMORIAL) > 1:
            for p in _SMALL:
                if p * p > n:
                    break
                while n % p == 0:
                    out.append(p)
                    n //= p
                if n == 1:
                    break
            if n == 1:
                continue
        r = isqrt(n)
        if r * r == n:
            stack.append(r)
            stack.append(r)
            continue
        if is_prime(n):
            out.append(n)
            continue
        d = _fermat(n) if n > 10**12 else None
        if d is None:
            d = _rho(n)
        stack.append(d)
        stack.append(n // d)


_CACHE = {}


def factor_line(n):
    line = _CACHE.get(n)
    if line is None:
        out = []
        _factor_into(n, out)
        out.sort()
        line = " ".join(map(str, out))
        _CACHE[n] = line
    return line


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    if len(nums) > 1 and nums[0] == len(nums) - 1:
        nums = nums[1:]
    elif len(nums) > 1 and 0 < nums[0] < len(nums) - 1:
        nums = nums[1 : 1 + nums[0]]
    return "\n".join(factor_line(n) for n in nums) + "\n"


def main():
    inp = Path(os.environ.get("MAKEFUN_INPUT_DIR", "/input"))
    files = sorted(inp.glob("*.in")) if inp.is_dir() else []
    if files:
        outd = Path(os.environ.get("MAKEFUN_OUTPUT_DIR", "/output"))
        outd.mkdir(parents=True, exist_ok=True)
        for f in files:
            (outd / (f.stem + ".out")).write_text(run(f.read_text()))
    elif len(sys.argv) > 1:
        sys.stdout.write(run(Path(sys.argv[1]).read_text()))
    else:
        sys.stdout.write(run(sys.stdin.read()))


if __name__ == "__main__":
    main()
