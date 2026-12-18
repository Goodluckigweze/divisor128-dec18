import os
import sys
from math import gcd

# Deterministic Miller-Rabin bases for n < 2**64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    for p in SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard(n):
    """Brent's variant; n is composite and not divisible by a small prime."""
    if n % 2 == 0:
        return 2
    seed = 1
    while True:
        seed += 1
        y = seed
        c = seed * 2654435761 % n
        m = 128
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    fac = {}
    n = x
    # Strip tiny factors, then let Miller-Rabin clear primes before any
    # longer trial division; Pollard-Brent handles the rest, prime
    # powers included.
    for p in SMALL:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
            if n == 1:
                break
    if n > 1:
        if is_prime(n):
            fac[n] = fac.get(n, 0) + 1
        else:
            factor(n, fac)
    total = 1
    for prime, e in fac.items():
        total *= (pow(prime, e + 1) - 1) // (prime - 1)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    cache = {}
    out = []
    for x in nums[1:1 + nums[0]]:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        out.append(str(v))
    return "\n".join(out) + "\n"


def main():
    try:
        name = os.listdir("/input")[0]
    except (FileNotFoundError, IndexError):
        sys.stdout.write(solve(sys.stdin.buffer.read()))
        return
    with open("/input/" + name, "rb") as f:
        result = solve(f.read())
    stem = name[:-3] if name.endswith(".in") else name
    with open("/output/" + stem + ".out", "w") as f:
        f.write(result)


main()
