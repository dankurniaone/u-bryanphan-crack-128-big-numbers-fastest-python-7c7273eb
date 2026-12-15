import os
from math import gcd, isqrt

# Products of the odd primes up to 1000, chunked so each chunk stays
# under 2^62. One gcd against a chunk tells whether any prime in it
# divides n; the individual primes are only walked on a hit.
_CHUNKS = []
_PRIMES = []
_sieve = bytearray(b"\x01") * 1000
for _i in range(2, 1000):
    if _sieve[_i]:
        _PRIMES.append(_i)
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
_prod = 1
_group = []
for _p in _PRIMES[1:]:
    if _prod * _p >= 1 << 62:
        _CHUNKS.append((_prod, _group))
        _prod = 1
        _group = []
    _prod *= _p
    _group.append(_p)
_CHUNKS.append((_prod, _group))
del _sieve, _prod, _group, _i, _p

# Deterministic Miller-Rabin bases for n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
        a %= n
        if a < 2:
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


def _rho(n):
    # Brent's cycle search with batched gcd: one gcd per 128 steps
    # instead of one per step. The product q folds every difference
    # in the batch, so a collision modulo either factor shows up in
    # the same gcd. On the rare g == n, walk the last batch again
    # one step at a time to isolate the factor; if even that gives
    # n, retry with the next polynomial constant.
    _gcd = gcd
    c = 1
    while True:
        y = (n % 1000003) + 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                step = 128 if r - k > 128 else r - k
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = _gcd(q, n)
                if g != 1:
                    break
                k += step
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _factor(n, out):
    # n is odd, > 1, and has no prime factor <= 1000.
    if _is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _factor(r, out)
        _factor(r, out)
        return
    d = _rho(n)
    _factor(d, out)
    _factor(n // d, out)


def factor_line(n):
    out = []
    while not n & 1:
        out.append(2)
        n >>= 1
    if n > 1:
        for prod, group in _CHUNKS:
            if gcd(n, prod) > 1:
                for p in group:
                    while n % p == 0:
                        out.append(p)
                        n //= p
                if n == 1:
                    break
    if n > 1:
        _factor(n, out)
    out.sort()
    return " ".join(map(str, out))


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        import sys

        data = sys.stdin.buffer.read()
        name = None
    nums = list(map(int, data.split()))
    cache = {}
    lines = []
    for n in nums[1:]:
        line = cache.get(n)
        if line is None:
            line = factor_line(n)
            cache[n] = line
        lines.append(line)
    text = "\n".join(lines) + "\n"
    if name is not None:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)
    else:
        import sys

        sys.stdout.write(text)


main()
