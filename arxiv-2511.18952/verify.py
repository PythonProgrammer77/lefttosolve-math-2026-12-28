"""Exact small checks. A link is (x,y,t), t=0 undirected and t=1 directed x to y."""
from itertools import combinations, combinations_with_replacement as multisets, product
from functools import lru_cache
from random import Random
from collections import Counter
random = Random(251118952)

@lru_cache(None)
def rows(n):
    if not n:
        return [()]
    a = 1 << (n-1)
    out = []
    for P in rows(n-1):
        out.extend([P, P+(a,)])
        out.extend(P[:i]+(b+a,)+P[i+1:] for i,b in enumerate(P))
    return out

@lru_cache(None)
def column(n,e):
    x,y,t = e
    return tuple(int(any((not b>>x&1 and b>>y&1) or
                         (not t and b>>x&1 and not b>>y&1) for b in P))
                 for P in rows(n))

def fits(n,k,E,d):
    c = (n-2)//d+1
    candidate = []
    for P,m in zip(rows(n),map(sum,zip(*(column(n,e) for e in E)))):
        if len(P)>1 and d*m <= (d*(k+1)-1)*(len(P)-1):
            return None
        if P and m==(k+1)*len(P)-k-c:
            candidate.append(P)
    return min(candidate,key=lambda P:(len(P),-sum(P).bit_count())) if candidate else None

# Check F directly as a forest, allowing both directions for each edge.
def forest(n,E):
    par = list(range(n))
    def root(x):
        while par[x]!=x:
            x=par[x]
        return x
    for x,y,t in E:
        u,v=root(x),root(y)
        if u==v:
            return None
        par[u]=v
    def orient(i,heads):
        if i==len(E):
            return True
        x,y,t=E[i]
        return ((not heads>>y&1 and orient(i+1,heads|1<<y)) or
                (not t and not heads>>x&1 and orient(i+1,heads|1<<x)))
    if orient(0,0):
        return [root(i) for i in range(n)]

def witnesses(n,k,d,E,p):
    # Criterion (4) for the remaining k trees, without an extra branching.
    c=(n-2)//d+1
    need=set()
    if p==n and c==2:
        need={v for v in range(n) if sum(v in e[:2] for e in E)<=2*k}
    for I in combinations(range(len(E)),n-c):
        F=[E[i] for i in I]
        C=forest(n,F)
        if not C or max(Counter(C).values())<=d:
            continue
        solo={x for x in range(n) if C.count(C[x])==1}
        if need and not need.intersection(solo):
            continue
        if p==n and k==1 and not solo:
            continue
        D=[column(n,e) for i,e in enumerate(E) if i not in I]
        if all(sum(a)>=k*(len(P)-1) for a,P in zip(zip(*D),rows(n))):
            need.difference_update(solo)
            if not need:
                return True
    return False

def exhaustive(n,k,d):
    count=0
    c=(n-2)//d+1
    m=(k+1)*n-k-c
    pairs=list(combinations(range(n),2))
    # In these cases (6) forces all singleton parts and at most k parallels.
    assert n==(c-1)*d+2
    for N in product(range(k+1),repeat=len(pairs)):
        if sum(N)!=m:
            continue
        if any(sum(r for r,e in zip(N,pairs) if v in e)<k+1 for v in range(n)):
            continue
        opts=[list(multisets(((x,y,0),(x,y,1),(y,x,1)),r)) for r,(x,y) in zip(N,pairs) if r]
        for a in product(*opts):
            E=sum(a,())
            if any(v>k for v in Counter(y for x,y,t in E if t).values()):
                continue
            P=fits(n,k,E,d)
            if P:
                assert len(P)==n and witnesses(n,k,d,E,n),E
                count+=1
    print('exhaustive critical',n,k,d,count,flush=True)
    return count

# Compute the exact projection of all feasible root choices independently of (11).
def projection(n,k,d,E,P):
    m=len(P)
    c=(n-2)//d+1
    vals=[(Q,(k+1)*len(Q)-sum(C)) for Q,C in zip(rows(n),zip(*(column(n,e) for e in E)))]
    block={v:i for i,A in enumerate(P) for v in range(n) if A>>v&1}
    attainable={}
    for Z in combinations(block,c):
        z=tuple(sorted(block[v] for v in Z))
        if len(set(z))!=c:
            continue
        zm=sum(1<<v for v in Z)
        for T in multisets(block,k):
            if all(sum(bool(A&zm) for A in Q)+sum(sum(Q)>>v&1 for v in T)>=b for Q,b in vals if b>0):
                attainable.setdefault(z,set()).add(tuple(sorted(block[v] for v in T)))
    assert attainable
    L=[0]*(1<<m)
    for Q,b in vals:
        if b<=0:
            continue
        mask=0
        for A in Q:
            candidates=[i for i,B in enumerate(P) if A&B==A]
            if not candidates:
                break
            mask |= 1<<candidates[0]
        else:
            for B in range(1<<m):
                if B&mask==mask:
                    L[B]=max(L[B],b)
    assert all(L[A]+L[B]<=L[A&B]+L[A|B] for A in range(1<<m) for B in range(1<<m))
    for z,choices in attainable.items():
        pred={T for T in multisets(range(m),k)
              if all(sum(B>>v&1 for v in T+z)>=b for B,b in enumerate(L))}
        assert pred==choices,(P,E,z,pred,choices)
        assert any(set(T)-set(z) for T in choices) or (len(choices)==1 and len(set(next(iter(choices))))==1)
    return len(attainable)

def expanded(n,k,d,mode,target):
    # Generate critical examples by replacing a vertex or by adding an omitted vertex.
    a=n-(mode!='singleton')
    c=(n-2)//d+1
    count=zc=0
    for _ in range(80000):
        pairs=list(combinations(range(a),2))*k
        E=[]
        for x,y in random.sample(pairs,(k+1)*a-k-c):
            E.append(random.choice([(x,y,0),(x,y,0),(x,y,1),(y,x,1)]))
        if mode=='block':
            E=[(a if x==0 and random.randrange(2) else x,
                a if y==0 and random.randrange(2) else y,t) for x,y,t in E]
            E += [(0,a,0)]*(k+1)
        if mode=='omitted':
            u=random.randrange(a)
            choices=[i for i,(x,y,t) in enumerate(E) if y==u or (x==u and not t)]
            if not choices:
                continue
            E[random.choice(choices)]=(a,u,1)
            E += [(v,a,1) for v in random.sample([v for v in range(a) if v!=u],k+1)]
        P=fits(n,k,E,d)
        if P and len(P)==a and (n-sum(P).bit_count()==int(mode=='omitted')):
            assert witnesses(n,k,d,E,len(P)),E
            zc+=projection(n,k,d,E,P)
            count+=1
            if count==target:
                break
    print('sample',n,k,d,mode,count,'feasible block sets',zc,flush=True)
    assert count==target

if __name__=='__main__':
    assert exhaustive(4,1,2)==534
    assert exhaustive(5,1,3)>0
    assert exhaustive(4,2,2)>0
    for k in (1,2):
        expanded(6,k,3,'block',40)
        expanded(6,k,3,'omitted',40)
        expanded(6,k,2,'singleton',20)
    print('All assertions passed.')
