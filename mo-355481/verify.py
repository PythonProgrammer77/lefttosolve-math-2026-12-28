"""Exact finite checks of ordered rounding and the feedback application."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product, permutations, combinations
from random import Random
from functools import lru_cache
from collections import Counter

# Vectors have entries integer / ((2*d+1)*s).  Indices in the program start at 0.
# The joint distribution is summarized by the probability of a strict rise
# and the individual probabilities of tying at each label.
def make_rounding(d,s):
    m=2*d+1
    @lru_cache(maxsize=30000)
    def compare(x,y,h):
        if h==d:
            a,b=max(0,min(s,x[0]-h*s)),max(0,min(s,y[0]-h*s))
            return Q(max(0,a-b),s),(Q(min(a,b),s),Q(s-max(a,b),s))
        B=2**(2**(d-1-h))
        assert len(x)==len(y)==B*B-1
        def blocks(v):return v[B-1::B]
        def block(v,j):return v[B*j:B*j+B-1]
        def branch(v,a,b):
            if v[0]>=a:return 0
            if v[-1]<b:return 2
            return 1
        def choose(x,y):
            pair=Counter((branch(x,a,b),branch(y,a,b))
                         for a in range(h*s+1,(h+1)*s+1)
                         for b in range((m-h-1)*s+1,(m-h)*s+1))
            up=Q(sum(w for (a,b),w in pair.items() if a<b),s*s)
            tie=[Q(0)]*B
            tie[0]=Q(pair[0,0],s*s)
            tie[-1]=Q(pair[2,2],s*s)
            if pair[1,1]:
                # If both recurse, neither can get a first or last label.
                u,t=compare(x,y,h+1)
                assert not t[0] and not t[-1]
                p=Q(pair[1,1],s*s)
                up+=p*u
                for j,z in enumerate(t):tie[j]+=p*z
            return up,tie
        up,tie=choose(blocks(x),blocks(y))
        totals=[Q(0)]*(B*B)
        for j,p in enumerate(tie):
            if not p:continue
            u,t=choose(block(x,j),block(y,j))
            up+=p*u
            totals[j*B:(j+1)*B]=[p*z for z in t]
        return up,tuple(totals)
    return compare

def check(d,s,number=None):
    n=2**(2**d)
    M=(2*d+1)*s
    rnd=Random(77+d)
    compare=make_rounding(d,s)
    if number is None:
        vectors=list(combinations_with_replacement(range(M+1),n-1))
        pairs=product(vectors,repeat=2)
    else:
        def draw():
            x=tuple(sorted(rnd.choices(range(M+1),k=n-1)))
            y=tuple(sorted(max(0,min(M,t+rnd.randrange(-2,3))) for t in x))
            return x,y
        pairs=(draw() for _ in range(number))
    top=0
    for z,(x,y) in enumerate(pairs,1):
        p,tie=compare(x,y,0)
        r,rev=compare(y,x,0)
        assert rev==tie and p+r+sum(tie)==1
        gap=max(0,max(a-b for a,b in zip(x,y)))
        assert p*M<=(4*d+1)*(2*d+1)*gap
        if gap:top=max(top,p*M/gap)
    for i in range(n):
        x=(0,)*i+(M,)*(n-1-i)
        assert compare(x,x,0)[1][i]==1
    print('labels',n,'grid denominator',M,'pairs',z,'max ratio',top,flush=True)
    compare.cache_clear()

if __name__=='__main__':
    check(0,10)
    check(1,3)
    check(2,6,4000)
    check(3,7,500)

def graph_checks():
    n=4; V=range(n)
    arcs=[(i,j) for i in V for j in V if i!=j]
    orders=list(permutations(V))
    examples=0
    for mask in range(1<<len(arcs)):
        A={e for k,e in enumerate(arcs) if mask>>k&1}
        B=min(({(i,j) for i,j in A if p[i]>p[j]} for p in orders),key=len)
        if not B:continue
        D=A-B
        dist=[[0 if i==j else 1 if (i,j) in D else n+1 for j in V] for i in V]
        for k,i,j in product(V,repeat=3):
            dist[i][j]=min(dist[i][j],dist[i][k]+dist[k][j])
        for size in range(1,len(B)+1):
            for S in combinations(sorted(B),size):
                for r in range(1,n+1):
                    R={(i,j) for i,j in product(range(size),repeat=2)
                       if dist[S[i][1]][S[j][0]]<r}
                    level=[1]*size
                    for _ in range(size):
                        for i,j in R:level[j]=max(level[j],level[i]+1)
                    h=max(level)
                    if h>size:continue
                    first=[h+1-t for t in level]
                    # CDF entries multiplied by r.
                    M=1
                    while 2**M<h+1:M*=2
                    N=2**M
                    p=[tuple(max([0]+[r-dist[u][w] for i,(v,u) in enumerate(S)
                                            if first[i]<=a]) for a in range(1,N))
                       for w in V]
                    for i,(v,u) in enumerate(S):
                        assert p[u][first[i]-1]==r and p[v][first[i]-1]==0
                    for u,v in D:
                        assert max(a-b for a,b in zip(p[u],p[v]))<=1
                    # All supported output labels for each vertex.
                    def labels(x):
                        return range(1+x.count(0),N+1-x.count(r))
                    for f in product(*(labels(x) for x in p)):
                        assert all(f[v]>f[u] for v,u in S)
                        X={(u,v) for u,v in D if f[u]<f[v]}
                        assert len(X)>=size
                    examples+=1
    print('loopless labelled digraphs',1<<len(arcs),'ordered subfamilies and radii',examples)

if __name__=='__main__':graph_checks()
