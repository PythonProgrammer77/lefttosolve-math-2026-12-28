"""Exact integer numerators and Arb certificates. Requires python-flint 0.9.0."""
from fractions import Fraction
from math import gcd
import sys
from flint import fmpz_poly as Z, arb_poly as A, arb, ctx


def numerator(k, m, n):
    """Compute the queue backwards. Keep a common integer denominator per row."""
    assert 1 <= k <= m <= n
    p = [Z([1]) for _ in range(k + 2)]
    scales = []
    den0 = 1
    for i in range(k, 0, -1):
        g = gcd(k * (m - k + i), m * n)
        c, b = k * (m - k + i) // g, m * n // g
        prefix, factors, q = Z([1]), [None], [p[1]]
        for r in range(1, i + 1):
            q.append(c * ((n-i) * p[r+1] * prefix + r * q[-1]))
            factors.append(Z([c * (n-i+r), -b*r]))
            prefix *= factors[-1]
            den0 *= c * (n-i+r)
            if r < i:
                scales.append(Fraction(b*r, c * (n-i+r)))
        p, suffix = q, Z([1])
        for r in range(i, 0, -1):
            p[r] *= suffix
            suffix *= factors[r]
        p[0] *= suffix
    assert p[1][0] == den0 and p[1].degree() == len(scales) == k*(k-1)//2
    return p[1], sorted(scales, reverse=True)


def certificate(k, m, n):
    p, scales = numerator(k, m, n)
    d = len(scales)
    L = (6*k*k).bit_length() + (0 if k == n else 5)
    T = 1 << L
    ctx.prec = 4*d + 180
    v = A(p) * (1 / arb(p[0]))
    for i in range(L):
        if i == 5:
            ctx.prec = 2*d + 160
        if i == 8:
            ctx.prec = d + 160
        if i == 11:
            ctx.prec = d//2 + 160
        c = v.coeffs()
        even, odd = A(c[::2]), A(c[1::2])
        v = even*even - (odd*odd).left_shift(1)
        assert v.degree() == d
    ctx.prec = 120
    prod, total = arb(1), arb(0)
    for j, x in enumerate(scales, 1):
        prod *= 2 * (arb(x.denominator) / x.numerator)**T
        total += prod * abs(v[j])
    assert total < 1, (k, m, n, total)
    return (k, m, n, d, T, total.str(8))


def cases():
    for k in range(2, 65):
        yield k, k, k
        if k <= 30:
            for n in (k+1, k+2):
                for m in range(k, n+1):
                    yield k, m, n


if __name__ == '__main__':
    if len(sys.argv) == 4:
        print(*certificate(*map(int, sys.argv[1:])))
    else:
        for case in cases():
            print(*certificate(*case), flush=True)
