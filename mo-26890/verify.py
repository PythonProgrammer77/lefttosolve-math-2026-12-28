"""Exhaustive small checks of two-leg deletion and the sharpness example."""
from itertools import combinations, product, permutations
from functools import lru_cache
from random import Random


def pairs(n):
    return list(combinations(range(n),2))


def sp(n,edges):
    # Enumerate all four disjoint nonempty connected branch sets.
    if n<4:
        return True
    # n <= 5. Branch sets are singletons, except possibly one doubled set.
    assert n<=5
    def clique(parts):
        return all(any((a in X and b in Y) or (b in X and a in Y)
                       for a,b in edges) for X,Y in combinations(parts,2))
    for t in combinations(range(n),4):
        if clique([{a} for a in t]):
            return False
    if n==5:
        for a,b in edges:
            if clique([{a,b}]+[{v} for v in range(n) if v not in (a,b)]):
                return False
    return True


def representatives(n):
    # One connected simple support per isomorphism class.
    E=pairs(n)
    seen=set()
    for mask in range(1<<len(E)):
        if mask in seen:
            continue
        F=[e for i,e in enumerate(E) if mask>>i&1]
        if len(F)<n-1:
            continue
        if any(not any((s>>x^s>>y)&1 for x,y in F)
               for s in range(1,1<<(n-1))):
            continue
        for p in permutations(range(n)):
            seen.add(sum(1<<E.index(tuple(sorted((p[x],p[y])))) for x,y in F))
        if sp(n,F):
            yield F


def paths(n,E,a,b,seen=0):
    if a==b:
        yield (0,)*len(E)
        return
    seen |= 1<<a
    for i,(x,y) in enumerate(E):
        if a in (x,y):
            c=x^y^a
            if not seen>>c&1:
                for v in paths(n,E,c,b,seen):
                    yield v[:i]+(1,)+v[i+1:]


def test(n,E,weights):
    cuts=[tuple(i for i,(a,b) in enumerate(E) if (s>>a^s>>b)&1)
          for s in range(1,1<<(n-1))]
    def sizes(w):
        return tuple(sum(w[j] for j in c) for c in cuts)
    P={(a,b):list(paths(n,E,a,b)) for a,b in product(range(n),repeat=2)}
    offers={}
    for a,x,b in product(range(n),repeat=3):
        if a==x or x==b:
            continue
        v={tuple(l+r for l,r in zip(f,g)) for f in P[a,x] for g in P[x,b]}
        offers[a,x,b]=[(w,sizes(w)) for w in sorted(v,key=sum)]
    count={};cases=0
    for w in weights:
        d=sizes(w)
        k=min(d)
        if k<2:
            continue
        count[k]=count.get(k,0)+1
        for abc,V in offers.items():
            assert any(all(x<=y for x,y in zip(v,w)) and
                       all(a-b>=k-2 for a,b in zip(d,h)) for v,h in V),(n,E,w,k,abc)
            cases+=1
    return sum(count.values()),cases,count


def obstruction(l):
    # cycle a,x,b,c,y,d in order, and a single chord x-y
    E=[(i,(i+1)%6) for i in range(6)]+[(1,4)]
    w=(l,)*6+(1,)
    t=[0,3]+[2,5]*l
    k=len(t)-1
    D=list(zip(t,t[1:]))
    tight=set()
    low=sum(w)
    for s in range(1,32):
        F={i for i,(a,b) in enumerate(E) if (s>>a^s>>b)&1}
        cap=sum(w[i] for i in F)
        need=sum((s>>a^s>>b)&1 for a,b in D)
        assert cap>=need
        low=min(low,cap)
        if cap==need:
            tight.update(F)
    assert low==k-1
    assert all(i in tight for i,e in enumerate(E) if 0 in e)
    assert sum(w[i] for i,e in enumerate(E) if 0 in e)%2==0 and t[0]!=t[-1]
    if l<=7:
        P=[list(paths(6,E,a,b)) for a,b in D]
        @lru_cache(None)
        def exists(j,z):
            if j==k:
                return True
            for p in P[j]:
                if all(u>=v for u,v in zip(z,p)):
                    if exists(j+1,tuple(u-v for u,v in zip(z,p))):
                        return True
            return False
        assert not exists(0,w)
        print('sharpness k',k,'failed routing states',exists.cache_info().currsize)


if __name__=='__main__':
    rng=Random(26890)
    for n in range(2,6):
        t=c=h=0
        counts={}
        for E in representatives(n):
            h+=1
            for weights in [product(range(1,4),repeat=len(E)),
                            (tuple(rng.randrange(1,11) for e in E) for _ in range(200))]:
                v,j,ks=test(n,E,weights)
                c+=v;t+=j
                for k,m in ks.items():
                    counts[k]=m+counts.get(k,0)
        print('vertices',n,'supports',h,'instances',c,'triples',t,sorted(counts.items()),flush=True)
    for l in range(1,101):
        obstruction(l)
    print('cut and parity checks through k=201')
