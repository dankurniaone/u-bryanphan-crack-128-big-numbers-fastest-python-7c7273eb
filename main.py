import os
from math import gcd, isqrt

# Odd primes up to 1000 and their product. One gcd against the
# primorial tells whether any of them divides n; the individual
# primes are only walked on a hit. That is one C gcd instead of
# trial-dividing by 167 primes or gcd-ing against two dozen chunks.
_PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)
_PRIMORIAL = 9795170322499541715631254099103190523061986195294684111941302664484333158189935330925975824394741160798114779557718009574594764862607633364146141495426324511681365696202008969571005479130696817479735741878598360836121705033559258113830566567596244424494957446078594154339948437568719759669451984047452774875193203553016918293330341769600505817958950019952247532601649874771492996567334907402659237040290603945562955

# Deterministic Miller-Rabin bases for n < 2^64. Below the smallest
# strong pseudoprime to the first few prime bases, fewer bases do:
# 25326001 is the first to bases 2, 3, 5 and 3215031751 the first
# to bases 2, 3, 5, 7, so under those bounds the short sets decide.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_BASES_4 = (2, 3, 5, 7)
_BASES_3 = (2, 3, 5)


def _is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 3215031751:
        bases = _BASES_4 if n >= 25326001 else _BASES_3
    else:
        bases = _BASES
    for a in bases:
        if a >= n:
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
    # Brent's cycle search with batched gcd: one gcd per 192 steps
    # instead of one per step. The product q folds every difference
    # in the batch, reduced mod n only every fourth step so most
    # steps pay one modular squaring and one plain multiply. On
    # the rare g == n, walk the last batch again one step at a
    # time to isolate the factor; if even that gives n, retry
    # with the next polynomial constant.
    _gcd = gcd
    c = 1
    while True:
        y = (n % 1000003) + 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            i = r
            while i >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                i -= 8
            while i:
                y = (y * y + c) % n
                i -= 1
            k = 0
            while k < r:
                ys = y
                step = 192 if r - k > 192 else r - k
                i = step
                while i >= 4:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    i -= 4
                while i:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i -= 1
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
    if n < 1000000:
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _factor(r, out)
        _factor(r, out)
        return
    if _is_prime(n):
        out.append(n)
        return
    if n > 1000000000000000:
        # A prime cube would cost rho about sqrt(p) steps; the
        # float cube root lands within one of the true root at
        # this size, and the exact check decides.
        c = round(n ** (1 / 3))
        if c * c * c == n:
            _factor(c, out)
            _factor(c, out)
            _factor(c, out)
            return
        c -= 1
        if c * c * c == n:
            _factor(c, out)
            _factor(c, out)
            _factor(c, out)
            return
        c += 2
        if c * c * c == n:
            _factor(c, out)
            _factor(c, out)
            _factor(c, out)
            return
    d = _rho(n)
    _factor(d, out)
    _factor(n // d, out)


def factor_line(n):
    out = []
    while not n & 1:
        out.append(2)
        n >>= 1
    if n > 1 and gcd(n, _PRIMORIAL) > 1:
        for p in _PRIMES:
            if p * p > n:
                break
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
    get = cache.get
    lines = []
    append = lines.append
    for n in nums[1:]:
        line = get(n)
        if line is None:
            line = factor_line(n)
            cache[n] = line
        append(line)
    text = "\n".join(lines) + "\n"
    if name is not None:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)
    else:
        import sys

        sys.stdout.write(text)


main()
