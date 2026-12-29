"""Exact finite checks for the walk separation estimates of Lemma 1.
No external modules. Lengths are measured along unit rays at 120 degrees.
On each interval below the walks are affine. Minimize the exact
squared distance, a quadratic in the interval parameter, on [0,1].
"""
from fractions import Fraction as Q
from itertools import product


def squared(i, x, j, y):
    return (x-y)**2 if i%3 == j%3 else x*x + y*y + x*y


def minquad(f):
    d0, d1, d2 = f(0), f(1), f(2)
    a = (d2-2*d1+d0)/2
    b = d1-d0-a
    assert a >= 0
    assert f(Q(1,3)) == a/9+b/3+d0
    candidates = [d0,d1]
    if a:
        t = -b/(2*a)
        if 0 < t < 1:
            candidates.append(f(t))
    return min(candidates)


def bounds():
    gap, mismatch = [], []
    lengths = (Q(1,2), Q(1))
    for i, parity, x, y in product(range(3),range(2),lengths,lengths):
        # exc. i, then the exc. 1.5 time units later
        if parity == 0:
            f = lambda s: squared(i,x*s,i+1,y*(1-s))
        else:
            f = lambda s: squared(i,x*(1-s),i+2,y*s)
        gap.append(minquad(f))
    # The larger peak is centered at time i+.5. In its window of
    # radius 1.5, the other walk uses excursions i-1, i and i+1.
    for i, delta, y in product(range(3),(-1,0,1),lengths):
        if delta == 0 and y != Q(1,2):
            continue
        mismatch.append(minquad(lambda s: squared(i,Q(1),i+delta,y*s)))
    print("Parameter gap 3/2:",len(gap),"pieces, minimum squared distance",min(gap))
    print("Different peak:",len(mismatch),"pieces, minimum squared distance",min(mismatch))
    assert min(gap) >= Q(1,4)**2
    assert min(mismatch) >= Q(1,2)**2
    assert 1/(1+Q(1,7)) == Q(7,8)


def common_excursions():
    # Every three even-indexed excursions give all arms.
    for i in range(3):
        assert {(2*j)%3 for j in range(i,i+3)} == {0,1,2}
    print("All residues give common full excursions on all three arms.")


if __name__ == '__main__':
    bounds()
    common_excursions()
