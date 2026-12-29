"""Independent full minimax and finite checks for the paper."""
from draft import solve
from functools import lru_cache
from fractions import Fraction as Q
from random import Random
from math import comb

def full(items,turns):
    @lru_cache(None)
    def boards(S):
        t=turns-len(items)+len(S)
        if t==0:return 0
        return (min if t%2 else max)(moves(S,t))
    def moves(S,t):
        return [boards(S[:j]+S[j+1:]) + (-items[i][1] if t%2 else items[i][0])
                for j,i in enumerate(S)]
    S=tuple(range(len(items)))
    result=(boards(S),moves(S,turns) if turns else [])
    boards.cache_clear()
    return result

def fib(n):
    x,y=0,1
    for _ in range(n):x,y=y,x+y
    return x

if __name__=='__main__':
    one=[(1,23),(14,8),(13,9),(21,0),(7,13),(0,20),(2,14)]
    two=[(8795,4900),(8249,5400),(8129,5500),(6128,7500),(5927,7700),(7107,6500),
         (9430,255),(9243,433),(7965,1709),(7630,2023),(9612,27)]
    for board,t,expected in [(one,6,[-11,-9,-9,-10,-15,-15,-19]),
                            (two,7,[1685,1408,1428,1408,1408,1428,5695,5704,4876,4562,5741])]:
        v,options=full(board,t)
        assert options==expected
        assert solve(board,t)[0]==v
        print('opening values',options)
    assert Q(7,8)>Q(13,15) and Q(8,9)>Q(12,14)
    highest=sorted(range(len(two)),key=lambda i:-two[i][1])[:4]
    assert max(highest,key=lambda i:sum(two[i]))==2
    assert max(range(len(two)),key=lambda i:sum(two[i]))==0
    assert full(two+[(10**6,10**6)],8)[0]==10**6+1408
    rng=Random(423115)
    tests=0
    for n in range(1,11):
        for mode in (0,1):
            for _ in range(80):
                t=rng.randrange(n+1)
                def number():
                    if mode:return Q(rng.randrange(-18,19),rng.randrange(1,8))
                    return rng.randrange(-3,4)
                P=[(number(),number()) for _ in range(n)]
                v,_=full(P,t)
                for prune in [False,True]:
                    u,path,count=solve(P,t,prune=prune)
                    assert u==v and len(path)==len(set(path))==t
                    assert sum((-P[j][1] if (t-i)%2 else P[j][0]) for i,j in enumerate(path))==v
                    for r,h in enumerate(count):assert h<=comb(t+r,2*r)
                tests+=1
    print('signed and rational boards checked with and without Pareto pruning',tests)
    for k in range(51):
        assert sum(comb(2*k+t,2*t) for t in range(2*k+1))==fib(4*k+1)
    for k in range(1,6):
        P=[(20*k-2*i,3*i) for i in range(1,2*k+1)]
        P=P+[(b,a) for a,b in P]
        v,path,count=solve(P,2*k)
        for j in range(k+1):
            assert count[2*k-2*j]>=comb(2*k-j,j)**2
        print('worst-case family',k,'states',sum(count),'bound',fib(4*k+1))
    print('All finite checks passed.')
