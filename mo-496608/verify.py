"""Exact supplementary tests for the binary-column construction, Python 3."""
import sys
from itertools import combinations
from math import prod

# Polynomial basis, low bit first in the integer representation.
MOD = {1: 0b11, 2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101,
       6: 0b1000011, 7: 0b10000011, 8: 0x11B}

def make(s):
    q = 1 << s
    def mul(a, b):
        c = 0
        while b:
            if b & 1:
                c ^= a
            b >>= 1
            a <<= 1
            if a & q:
                a ^= MOD[s]
        return c
    U = range(1, q)
    assert all({mul(a,b) for b in U} == set(U) for a in U)
    def h(x):
        return s - x.bit_length()
    H = sum(map(h, U))
    C = max(3*H+2*s, (q-1)*s+(2*q-1)*H)
    # Each column records two linear forms by coefficients, then A,B,D.
    cols = []
    for c in range(q):
        extra = C - (3*H+2*s-s*(c in (0,1)))
        for k in (0,1):
            if k != c:
                cols.append((1,c,1,k,1,extra,1))
                extra = 0
    extra = C - ((q-1)*s+(2*q-1)*H)
    for b in U:
        cols.append((0,b,b,0,1,extra,1 if b==1 else 2*q-1))
        extra = 0
    assert len(cols)==3*q-3
    def pairs(x, y):
        for a,b,c,d,A,B,D in cols:
            u = mul(a,x)^mul(b,y)
            v = mul(c,x)^mul(d,y)
            yield u,v,A,B,D
    def total(x,y):
        return sum(A*h(u) + (B+D*h(v) if not u else 0)
                   for u,v,A,B,D in pairs(x,y))
    def row(x,y,t):
        def expand(u,A):
            return sum(((u>>(s-1-i))&1)*t**(A*i) for i in range(s))
        return tuple(expand(u,A)+t**(A*s+B)*expand(v,D)
                     for u,v,A,B,D in pairs(x,y))
    return q,C,total,row

def test(s):
    q,C,total,row = make(s)
    assert all(total(x,y)==C for x in range(q) for y in range(q) if x or y)
    print('q', q, 'rows',q*q,'columns',3*q-3,'common exponent',C,flush=True)
    if q<=16:
        # Test the actual integer coordinates, independently of h.
        for t in (2, 3*5*7):
            rows = [row(x,y,t) for x in range(q) for y in range(q)]
            for v,w in combinations(rows,2):
                P = prod(x-y for x,y in zip(v,w))
                z,r = divmod(P,t**C)
                assert r==0 and z%t in (1,t-1)
                assert (z*z-1)%t == 0
        print('  integer products checked for',q*q*(q*q-1)//2,'pairs per base')
    if q<=8:
        # Exact real error test before duplicating, with t=1/T.
        from fractions import Fraction
        T = 10**6
        rows = [row(x,y,Fraction(1,T)) for x in range(q) for y in range(q)]
        worst = max(abs(abs(prod(x-y for x,y in zip(v,w)))*T**C-1)
                    for v,w in combinations(rows,2))
        assert 0 < worst < Fraction(1,1000)
        print('  largest absolute error for t=1/1000000',float(worst))
if __name__=='__main__':
    for s in range(1,1+int(sys.argv[1] if len(sys.argv)>1 else 6)):
        test(s)
