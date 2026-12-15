# Sigma(X) for up to 128 62-bit integers: factor each X (primorial gcd
# for small factors, deterministic Miller-Rabin < 2^64, Pollard-Brent
# for hard composites), then sigma = prod((p^(e+1)-1)/(p-1)).
import os
from math import gcd, isqrt

_sieve = bytearray(b"\x01") * 1001
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
_SMALL = [i for i in range(1001) if _sieve[i]]
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p


def is_prime(n):
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard(n):
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(160, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 160
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def factor(n, counts):
    if n == 1:
        return
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL:
            if g % p == 0:
                while n % p == 0:
                    counts[p] = counts.get(p, 0) + 1
                    n //= p
                while g % p == 0:
                    g //= p
                if g == 1 or n == 1:
                    break
        if n == 1:
            return
    if is_prime(n):
        counts[n] = counts.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, counts)
        factor(r, counts)
        return
    d = pollard(n)
    factor(d, counts)
    factor(n // d, counts)


def sigma(x):
    counts = {}
    factor(x, counts)
    total = 1
    for p, e in counts.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(indir)[0]
    with open(os.path.join(indir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    cache, lines = {}, []
    for x in nums[1 : 1 + nums[0]]:
        if x not in cache:
            cache[x] = str(sigma(x))
        lines.append(cache[x])
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, name.rsplit(".", 1)[0] + ".out"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
