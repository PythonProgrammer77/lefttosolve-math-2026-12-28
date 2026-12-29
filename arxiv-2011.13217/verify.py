"""Finite checks for the path game and the weight argument. No dependencies."""
from functools import cache
from itertools import combinations, combinations_with_replacement
from fractions import Fraction
from math import log2


def minimax(m, b, lengths, extras=0):
    # Preclaimed endpoints are omitted. Each edge in extras is a disjoint
    # designated set. No assumption is made on either player's moves.
    n, edges = 0, []
    for length in lengths:
        joints = [0] + [1 << (n+i) for i in range(length-1)] + [0]
        n += length-1
        for j in range(length):
            leaves = ((1 << m)-1) << n
            n += m
            edges.append(leaves | joints[j] | joints[j+1])
    for _ in range(extras):
        edges.append(((1 << (m+1))-1) << n)
        n += m+1
    def moves(free, quota):
        indices = [1 << i for i in range(n) if (free >> i) & 1]
        return map(sum, combinations(indices, min(quota, len(indices))))
    @cache
    def wins(free, mine):
        live = tuple(e for e in edges if e & (free | mine) == e)
        if not live:
            return False
        if any((e & free).bit_count() <= m for e in live):
            return True
        for take in moves(free, m):
            rest = free ^ take
            if all(wins(rest ^ hit, mine | take) for hit in moves(rest, b)):
                return True
        return False
    result = wins((1 << n)-1, 0)
    return result, wins.cache_info().misses


def games():
    cases = states = 0
    for m in range(1, 5):
        for b in range(m, 2*m):
            a = log2(m/(2*m-b))
            for k in range(1, 4):
                for ds in combinations_with_replacement(range(1, 7), k):
                    for extras in [0, 1]:
                        size = (m+1)*(sum(ds)+extras)-k
                        if size > 13 and not (m == 3 and k == 3 and ds == (2,2,2) and not extras):
                            continue
                        defend = sum(d**(-a) for d in ds) < 1-1e-10
                        attack = min(ds) == 1 or (k >= m and (m == b or max(ds) <= 2))
                        if not (defend or attack):
                            continue
                        assert defend != attack
                        w, cnt = minimax(m, b, ds, extras)
                        assert w == attack, (m, b, ds, extras, w)
                        cases += 1
                        states += cnt
    print("Exact play with preclaimed ends:", cases, "boards,", states, "distinct game states")


def weight_tests():
    # Enumerate every multiset of positive integer lengths after a split
    # with at most 6 selected joints and individual lengths at most 9.
    # For each test check all cap breakpoints. Between them the expression
    # is linear. Exponents 1 and 2 are also checked by exact arithmetic.
    tests = exact = 0
    for m in range(2, 7):
        for b in range(m+1, 2*m):
            a = log2(m/(2*m-b))
            for t in range(1, m+1):
                for ds in combinations_with_replacement(range(1,10), t+1):
                    w = [x**(-a) for x in ds]
                    for h in set(w):
                        assert sum(min(x,h) for x in w) <= sum(ds)**(-a)+h*t*b/m+1e-10
                        tests += 1
                    if a in (1, 2):
                        wq = [Fraction(1,x**int(a)) for x in ds]
                        for h in set(wq):
                            assert sum(min(x,h) for x in wq) <= Fraction(1,sum(ds)**int(a))+h*t*b/m
                            exact += 1
    print("Capped weight checks:", tests, "including", exact, "exact rational checks")


def simultaneous():
    # Three parents, all split locations, including splits on the same
    # parent. Any unused marks are conservatively costed at one reply each.
    tests = 0
    for m in range(2,6):
        for b in range(m+1,2*m):
            a = log2(m/(2*m-b))
            for ds in combinations_with_replacement(range(2,8), 3):
                points = [(i,j) for i,d in enumerate(ds) for j in range(1,d)]
                before = sum(x**(-a) for x in ds)
                for k in range(1,m+1):
                    for splits in combinations(points,k):
                        cuts = [[0] for _ in ds]
                        for i,j in splits:
                            cuts[i].append(j)
                        children = []
                        for c,d in zip(cuts,ds):
                            c.append(d)
                            children.extend(y-x for x,y in zip(c,c[1:]))
                        after = sum(x**(-a) for x in sorted(children)[b-m+k:])
                        assert after <= before + 1e-10
                        tests += 1
    print("Joint partition and deletion checks:", tests)


if __name__ == "__main__":
    games()
    weight_tests()
    simultaneous()
