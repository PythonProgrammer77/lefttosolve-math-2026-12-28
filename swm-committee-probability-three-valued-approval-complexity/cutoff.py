"""Experimental exact search. The sufficient triple condition is OPEN."""
from committee import R, tails, probability, combinations, prod
from functools import lru_cache

@lru_cache(None)
def law(n,T):
    a,b=T
    return tails([1]*a+[R(1,2)]*b+[0]*(n-a-b))

def prefix_sets(types,k):
    n=max(a+b for a,b in types)
    s=[law(n,T)[0]+(R(0),) for T in types]
    for t in range(n+1):
        breaks={R(0),R(1)}
        for i,j in combinations(range(len(types)),2):
            u=s[i][t]-s[j][t]
            v=s[i][t+1]-s[j][t+1]
            if u*v<0:
                breaks.add(u/(u-v))
        pts=sorted(breaks)
        for l,r in zip(pts,pts[1:]):
            d=(l+r)/2
            def key(i):
                z=(1-d)*s[i][t]+d*s[i][t+1]
                a,b=types[i]
                return z, ((a,a+b) if z else (a+b,a)), -i
            yield tuple(sorted(sorted(range(len(types)),key=key,reverse=True)[:k]))

def proposed_search(types,k):
    n=max(a+b for a,b in types)
    data=[law(n,T) for T in types]
    return max((probability(data,w),w) for w in set(prefix_sets(types,k)))

def conditional(types,v,u):
    n=max(a+b for a,b in types)
    L=[law(n,T) for T in types]
    return tuple(sum((S[t]-(S[t+1] if t<u else 0))*
                     prod(f[t] for j,(_,f) in enumerate(L) if j!=i)
                     for t in range(v,u+1)) for i,(S,_) in enumerate(L))

def check_squares(N):
    checks=0
    for n in range(2,N+1):
        s,f=law(n,(0,n))
        for a in range(1,n):
            for b in range(n-a):
                t,g=law(n,(a,b))
                D=[x-y for x,y in zip(s,t)]
                Q=[x*v-y*u for x,y,u,v in zip(s,t,f,g)]
                assert all(not(D[i+1]<0) or Q[i]<=D[i+1] for i in range(n))
                assert all(not(D[i]>0) or Q[i]>=D[i] for i in range(n+1))
                for v in range(n+1):
                    diff=0
                    for u in range(v,n+1):
                        diff+=Q[u]**2-(D[u]**2 if u>v else 0)
                        assert diff>=0
                        checks+=1
    print('Conditional square tests',checks)

if __name__=='__main__':
    T=((0,13),(2,10),(8,2))
    assert (1,) not in set(prefix_sets(T,1))
    A=conditional(T,0,10)
    B=conditional(T,11,11)
    assert [v*2**25 for v in A]==[4699392,6118230,29353156]
    assert [v*2**25 for v in B]==[376464,359832,0]
    upper=(A[2]-A[1])/(A[2]-A[0])
    lower=(B[1]-B[2])/(B[0]-B[2])
    print('Fixed-mixture obstruction',lower,'>',upper)
    assert lower>upper
    print('Prior benchmark',proposed_search([(0,10),(1,9),(3,5),(4,2),(5,0)],3))
    check_squares(16)
