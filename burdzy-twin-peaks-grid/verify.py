"""Finite tests of the three combinatorial maps in the paper. Python 3.10+."""
from itertools import permutations,combinations
from collections import Counter
from math import comb
import random

def square(n):
    return [[i*n+j for i,j in ((r-1,c),(r+1,c),(r,c-1),(r,c+1))
             if 0<=i<n and 0<=j<n] for r in range(n) for c in range(n)]

def peaks(G,P):
    seen=set()
    a=[]
    for x in P:
        if seen.isdisjoint(G[x]):
            a.append(x)
        seen.add(x)
    return a

def weave(A,B,pos):
    a,b=iter(A),iter(B)
    return tuple(next(a if i in pos else b) for i in range(1,len(A)+len(B)+1))

def cut(P,S):
    return tuple(x for x in P if x not in S)

def restore(Q,path,old):
    return weave([x for i,x in sorted(zip(old,path))],cut(Q,path),set(old))

def connector(n,p,q):
    out=[p]
    while p//n!=q//n:
        p+=n if p//n<q//n else -n
        out.append(p)
    while p!=q:
        p+=1 if p<q else -1
        out.append(p)
    return out

def test_connectors():
    G=square(3)
    c=Counter()
    checked=0
    for P in permutations(range(9)):
        A=peaks(G,P)
        c[len(A)]+=1
        if len(A)<2:
            continue
        path=connector(3,A[0],A[1])
        Q=tuple(path)+cut(P,path)
        assert len(peaks(G,Q))<len(A)
        assert restore(Q,path,[P.index(x)+1 for x in path])==P
        checked+=1
    print('3 by 3 counts by number of peaks',sorted(c.items()))
    print('Short connector inversions',checked)

def test_window():
    n=13
    G=square(n)
    P=tuple(i*n+(j if i%2==0 else n-1-j) for i in range(n) for j in range(n))
    assert peaks(G,P)==[0]
    path=P[69:73]
    assert all(v in G[u] for u,v in zip(path,path[1:]))
    base=cut(P,path)
    checked=0
    for pos in combinations(range(3,70),3):
        Q=weave(path,base,{2,*pos})
        assert peaks(G,Q)==[0,path[0]]
        assert tuple(Q[r-1] for r in (2,*pos))==path
        assert restore(Q,path,[70,71,72,73])==P
        checked+=1
    assert checked==comb(67,3)
    print('Window moves and inversions',checked)

def test_perimeter():
    rng=random.Random(265431)
    G=square(5)
    p=0
    S=(1,6,7,8,13,18,17,16,11)
    I=(12,)
    assert peaks(G,(p,)+S)==[p]
    outside=cut(range(25),(p,)+S+I)
    count=0
    for _ in range(200):
        rest=list(range(1,25))
        rng.shuffle(rest)
        P=(0,*rest)
        A=peaks(G,P)
        B=tuple(x for x in P if x in outside)
        Q=(p,)+S+cut(P,(p,)+S)
        C=peaks(G,Q)
        assert set(C)<=set(A)
        assert restore(Q,S,[P.index(x)+1 for x in S])==P
        for i in range(1,len(B)+2):
            R=(p,)+S+weave(I,B,{i})
            assert set(peaks(G,R))==set(C)
            count+=1
    print('Perimeter shuffles',count)

if __name__=='__main__':
    test_connectors()
    test_window()
    test_perimeter()
