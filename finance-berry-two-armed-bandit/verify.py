"""Reproduce finite checks for the manuscript. Only Python's standard library."""
from functools import cache
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial
from collections import Counter

counts = Counter()


def arm(p, u):
    return (p*u, (1-p)*u)


def mean(A):
    return Q(A[0])/sum(A)


def plus(A):
    return A[0]+1, A[1]


def minus(A):
    return A[0], A[1]+1


def avg(A, f):
    return mean(A)*f(plus(A)) + (1-mean(A))*f(minus(A))


def pos(x):
    return max(Q(0), x)


@cache
def value(h, A, B):
    return max(actions(h-1, A, B)) if h else Q(0)


def actions(j, A, B):
    return (mean(A)+avg(A, lambda C: value(j, C, B)),
            mean(B)+avg(B, lambda C: value(j, A, C)))


@cache
def gap(j, A, B):
    if not j:
        return mean(A)-mean(B)
    return (avg(A, lambda C: pos(gap(j-1, C, B))) -
            avg(B, lambda C: pos(-gap(j-1, A, C))))


@cache
def ylaw(k, B):
    if not k:
        return ((mean(B), Q(1)),)
    out = Counter()
    for C, w in [(plus(B), mean(B)), (minus(B), 1-mean(B))]:
        for y, p in ylaw(k-1, C):
            out[y] += w*p
    assert sum(out.values()) == 1
    assert sum(y*p for y, p in out.items()) == mean(B)
    return tuple(out.items())


@cache
def tail(i, B, L):
    # Integrate the beta polynomial exactly for positive integer parameters.
    c, d = map(int, B)
    assert B == (c,d)
    scale = d*comb(c+d-1,c-1)
    def simple(k):
        return (1-L**(k+1))/(k+1)
    return scale*sum((-1)**j * comb(d-1,j) *
                     (simple(c+i+j)-L*simple(c+i+j-1)) for j in range(d))


def basics(A, B, h):
    x, y, z = mean(A), mean(B), mean(plus(A))
    p, q = actions(h, A, B)
    g = gap(h, A, B)
    assert p-q == g and g == -gap(h,B,A)
    counts["gaps vs direct dynamic programming"] += 1
    assert g <= x-y+h*x*z
    for k in range(h+1):
        L = x+h*x*z
        if L < 1:
            rhs = sum(pos(y0-L)*w for y0,w in ylaw(k,B))-x-k*x*z
            assert pos(-g) >= rhs
            counts["block bound"] += 1
            counts["strictly positive block tests"] += (rhs > 0)
    assert pos(gap(h+1,A,B)) >= pos(gap(h,minus(A),B))-tail(1,B,x)
    counts["weighted tail comparison"] += 1
    for L in (y, (1+y)/2):
        assert pos(g) >= x-L-h*tail(1,B,L)
        counts["stopped lower bound"] += 1
        counts["positive stopped bounds"] += (x-L-h*tail(1,B,L) > 0)
    if sum(B) >= sum(A)+h:
        assert gap(h+1,A,B) >= gap(h,minus(A),B)
        counts["large mass comparison"] += 1


def rare(n, p, u, v):
    A = arm(p,u)
    B = arm(p,v)
    assert u <= v and 16*n*p <= 1
    assert gap(n,A,B) >= 0
    assert gap(n,arm((1+p)/2,u),B) >= gap(n,A,B)
    counts["rare mean instances with equal and unequal means"] += 1
    for j in range(1,n+1):
        for k in range(1,j+1):
            C = B[0]+k,B[1]+j-k
            lo, hi = gap(n-j,A,C), gap(n-j,B,C)
            assert pos(-lo) <= pos(-hi)
            counts["posterior shortfall comparisons"] += 1
            if n>j and lo<0:
                assert gap(n-j-1,minus(A),C) <= 0
                counts["failure comparisons"] += 1


def constants():
    assert Q(181,420) - Q(1,10) > Q(8,25)
    assert sum(Q(12,5)**j/factorial(j) for j in range(7)) > 10
    assert sum(Q(7,10)**j/factorial(j) for j in range(5)) > 2
    assert Q(15,224)*(1+Q(15,224)) < Q(1,8)
    assert Q(1,4)-Q(1,100)-Q(1,8) > 0
    assert Q(5,32)*15/10 < Q(1,4)
    # Verify (12) in the integer examples with a rational upper
    # bound on exp(-4V/25) obtained by Taylor's formula.
    for w,c,rho in product([2,3,5],[1,2],[15,18]):
        B = c,c*(rho*w-1)
        V = Q(sum(B),w)
        L = Q(1,2*w)
        U = tail(0,B,L/2)
        assert 0 < U <= mean(B)
        for i in (1,2):
            approx = sum((4*V/25)**k/factorial(k) for k in range(30))
            assert 0 < tail(i,B,L) * approx <= 2 * L**i * U
            counts["rational density tail checks"] += 1


if __name__ == '__main__':
    constants()
    for A, B, h in product([arm(p,u) for p in [Q(1,50),Q(1,5),Q(1,2),Q(4,5)]
                            for u in [Q(1,2),Q(2),Q(8)]],
                           [(1,1),(1,4),(2,6),(1,14),(3,2),(6,2)], range(7)):
        basics(A,B,h)
    for n in [1,2,4,7,10]:
        for u, v in [(Q(1,4),Q(1,3)), (Q(3),Q(3001,1000)), (Q(1),Q(1)),
                     (Q(2),Q(3)), (Q(9),Q(100)), (Q(100),Q(101))]:
            for p in [Q(1,16*n), Q(1,35*n)]:
                rare(n, p, u, v)
        gap.cache_clear()
        value.cache_clear()
    for s, val in sorted(counts.items()):
        print(s, val)


@cache
def commit(h, A, B):
    """Play A through its first failure, and then optimize."""
    if h == 0:
        return Q(0)
    return (mean(A)*(1+commit(h-1, plus(A), B)) +
            (1-mean(A))*value(h-1, minus(A), B))


if __name__ == '__main__':
    A = arm(Q(453,10000),Q(1,1000))
    def loss(t):
        B = arm(Q(16,35),Q(t))
        return value(18,A,B)-commit(18,B,A)
    a, b = loss(48), loss(49)
    assert a*10**12//1 == 5533145016 and b*10**12//1 == 5533142931
    assert a > b > 0
    print("Commitment loss scaled by 10^12 and rounded down", a*10**12//1,b*10**12//1)
