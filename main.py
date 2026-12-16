import os
from math import gcd, isqrt
P = 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97
C = {}


def prime(n):  # deterministic Miller-Rabin for n < 2^64
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in 2, 325, 9375, 28178, 450775, 9780504, 1795265022:
        a %= n
        if a:
            x = pow(a, d, n)
            if x not in (1, n - 1):
                for _ in range(r - 1):
                    x = x * x % n
                    if x == n - 1:
                        break
                else:
                    return 0
    return 1


def rho(n):  # Brent Pollard rho, next constant if a walk collapses
    c = 1
    while 1:
        y = 2
        r = g = 1
        while g == 1 and r < 1 << 21:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                s = y
                q = 1
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                s = (s * s + c) % n
                g = gcd(x - s, n)
        if 1 < g < n:
            return g
        c += 1


def fac(n, m, o):
    for p in P:
        if p * p > n:
            break
        while n % p < 1:
            n //= p
            o[p] = o.get(p, 0) + m
        if n < 2:
            return
    s = isqrt(n)
    if s * s == n:
        fac(s, m * 2, o)
    elif (r := round(n ** (1 / 3))) > 1 and r ** 3 == n:
        fac(r, m * 3, o)
    elif prime(n):
        o[n] = o.get(n, 0) + m
    else:
        d = rho(n)
        fac(d, m, o)
        fac(n // d, m, o)


def sig(n):
    if n not in C:
        o = {}
        fac(n, 1, o)
        v = 1
        for p, e in o.items():
            v *= (p ** (e + 1) - 1) // (p - 1)
        C[n] = v
    return C[n]


i = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
o = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
f = os.listdir(i)[0]
d = open(os.path.join(i, f), "rb").read().split()
open(os.path.join(o, f.rsplit(".", 1)[0] + ".out"), "w").write(
    "\n".join(str(sig(int(x))) for x in d[1:]) + "\n")
