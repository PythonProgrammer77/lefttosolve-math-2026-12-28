"""Exact alternating draft solver. Scores can be ints or fractions.Fraction."""
from functools import lru_cache

def solve(items, turns, reduce=True, prune=True):
    """Return A's value, optimal path (zero-based indices), and distinct state counts by turns left.

    B moves last, so odd lengths mean B opens. For k full rounds supply turns=2*k.
    No float conversion is used. In the reduced solver the order on equal scores is by input label.
    """
    from heapq import nsmallest
    n=len(items)
    if not 0<=turns<=n: raise ValueError('Need 0 <= turns <= item count')
    if not turns: return 0,(),[1]
    if reduce:
        orders=[nsmallest(turns,range(n),key=lambda i:(-items[i][j],i)) for j in (0,1)]
        active=sorted(set(orders[0]+orders[1]))
    else:
        active=list(range(n))
    ix={v:i for i,v in enumerate(active)}
    P=[items[v] for v in active]
    c=[a+b for a,b in P]
    if reduce:
        orders=[[ix[v] for v in order] for order in orders]

    def trim(t,mask):
        if not t:return 0
        if not reduce:return mask
        keep=0
        for order in orders:
            need=t
            for i in order:
                if (mask>>i)&1:
                    keep|=1<<i
                    need-=1
                    if not need:break
            assert need==0
        return keep

    count=[0]*(turns+1)
    @lru_cache(None)
    def rec(t,mask):
        count[t]+=1
        if t==0:return 0,()
        y=t%2
        choices=[i for i in range(len(P)) if (mask>>i)&1]
        best=None
        for i in choices:
            if prune and any(P[j][y]>=P[i][y] and c[j]>=c[i] and
                             (P[j][y]>P[i][y] or c[j]>c[i]) for j in choices):
                continue
            val,path=rec(t-1,trim(t-1,mask^(1<<i)))
            val+=(-1 if y else 1)*P[i][y]
            if best is None or (val<best if y else val>best):
                best=val
                play=(active[i],)+path
        return best,play
    val,path=rec(turns,(1<<len(P))-1)
    rec.cache_clear()
    return val,path,count
