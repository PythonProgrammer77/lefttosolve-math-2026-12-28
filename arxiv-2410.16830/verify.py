"""Finite exact checks of two steps in the diameter manuscript (standard Python)."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import prod

def tree(n,edges,indices):
    labels=list(range(n))
    if len(indices)!=n-1:
        return False
    for i in indices:
        a,b=edges[i]
        x,y=labels[a],labels[b]
        if x==y:
            return False
        labels=[x if j==y else j for j in labels]
    return True

def path_entries(n,E,T):
    adj=[[] for _ in range(n)]
    for i in T:
        a,b=E[i]
        adj[a].append((b,i,1))
        adj[b].append((a,i,-1))
    def row(x,y):
        v=[0]*len(E)
        def dfs(a,parent):
            if a==y:
                return True
            for b,i,sign in adj[a]:
                if b!=parent and dfs(b,a):
                    v[i]=sign
                    return True
            return False
        assert dfs(x,-1)
        return v
    return [row(a,b) for a,b in E]

def det(rows,cols):
    i,j=cols[:2]
    x,y=rows[:2]
    p=x[i]*y[j]-x[j]*y[i]
    if len(rows)==2:
        return p
    k=cols[2]
    z=rows[2]
    return p*z[k]+(x[j]*y[k]-x[k]*y[j])*z[i]+(x[k]*y[i]-x[i]*y[k])*z[j]

def exchange():
    n=5
    E=list(combinations(range(n),2))
    I=list(range(len(E)))
    c=[1,9,2,20,1,8,4,7,5,3]
    Z=0
    W=[0]*len(E)
    sums=defaultdict(int)
    total=0
    for T in combinations(I,n-1):
        if not tree(n,E,T):
            continue
        total+=1
        mass=prod(c[i] for i in T)
        Z+=mass
        for i in T:
            W[i]+=mass
        L=path_entries(n,E,T)
        for k in (2,3):
            for X in combinations(I,k):
                rows=[L[i] for i in X]
                for F in combinations(T,k):
                    d=det(rows,F)
                    assert d in (-1,0,1)
                    # Virtual edges have their own identities even on parallel pairs.
                    out=[e for e in T if e not in F]+list(X)
                    assert tree(n,E,out)==bool(d)
                    if d:
                        sums[X,F]+=mass
    assert total==125
    # Effective resistance by the one-edge formula, with integer weights.
    R=[Fraction(w,Z*ci) for w,ci in zip(W,c)]
    for k in (2,3):
        tests=positive=0
        worst=0
        for X in combinations(I,k):
            for F in combinations(I,k):
                prob=Fraction(sums[X,F],Z)
                bound=prod(R[i] for i in X)*prod(c[i] for i in F)
                assert prob<=bound
                tests+=1
                positive+=int(prob>0)
                worst=max(worst,prob/bound)
        print('K5 exchange',k,'pairs,',tests,'events,',positive,'positive, max ratio',worst)

def series():
    # Base K4 on 0..3 with chains. Two exterior vertices, plus a terminal pair
    # with a second exterior path, allow multiple possible wirings and loops.
    base=list(combinations(range(4),2))
    inside=[(0,4),(4,1),(0,2),(0,3),(1,5),(5,6),(6,2),(1,3),(2,3)]
    chain=[(0,1),(2,),(3,),(4,5,6),(7,),(8,)]
    E=inside+[(0,7),(7,1),(7,8),(8,2),(8,3)]
    c=[4,3,1,3,4,9,2,1,8,7,3,5,6,2]
    n=9
    samples=defaultdict(lambda:defaultdict(int))
    for T in combinations(range(len(E)),n-1):
        if tree(n,E,T):
            ext=tuple(i for i in T if i>=len(inside))
            used=tuple(j for j,edges in enumerate(chain) if all(i in T for i in edges))
            samples[ext][used]+=prod(c[i] for i in T)
    g=[1/sum(Fraction(1,c[i]) for i in edges) for edges in chain]
    for ext,obs in samples.items():
        parent=list(range(n))
        for e in ext:
            x,y=(parent[v] for v in E[e])
            parent=[x if z==y else z for z in parent]
        ids=sorted(set(parent[:4]))
        Q=[(ids.index(parent[i]),ids.index(parent[j])) for i,j in base]
        exp={T:prod(g[i] for i in T) for T in combinations(range(len(base)),len(ids)-1)
             if tree(len(ids),Q,T)}
        assert set(obs)==set(exp)
        for T in obs:
            assert obs[T]*sum(exp.values())==exp[T]*sum(obs.values())
    print('Series reduction verified for',len(samples),'exterior forests,',
          sum(map(len,samples.values())),'conditional outcomes')

if __name__=='__main__':
    exchange()
    series()
