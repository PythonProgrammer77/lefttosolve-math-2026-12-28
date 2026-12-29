from itertools import combinations
from weights import survivors
import sys
def parity(order):
    return (-1)**sum(a>b for a,b in combinations(order,2))
def orientations(S):
    S=list(map(frozenset,S)); sig={S[0]:1}
    todo=[S[0]]
    for s in todo:
        for t in S:
            if len(s&t)!=4:continue
            b,=t-s
            value=sig[s]*parity([i if i in t else b for i in sorted(s)])
            if t not in sig:sig[t]=value;todo.append(t)
            else:assert sig[t]==value
    assert len(sig)==len(S)
    return sig
def maps(H):
    n=len(H); d=[len(h) for h in H]
    def extend(p):
        i=len(p)
        if i==n:yield p;return
        for j in range(n):
            if j in p or d[i]!=d[j]:continue
            if all((r in H[i])==(k in H[j]) for r,k in enumerate(p)):
                yield from extend(p+[j])
    yield from extend([])
def count(H,S):
    sig=orientations(S)
    c=next(iter(sig)); same=rev=0
    for p in maps(H):
        assert all(frozenset(p[i] for i in s) in sig for s in sig)
        target=[p[i] for i in sorted(c)]
        if sig[frozenset(target)]*parity(target)==1:same+=1
        else:rev+=1
    assert same>=1 and rev in [0,same]
    return same,rev
if __name__=='__main__':
 for fn in sys.argv[1:]:
    for g,H,S in survivors(fn):
        print(g,len(S),*count(H,S))
