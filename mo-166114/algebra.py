"""Exact reconstruction tests for a proposed noncontact graph."""
from itertools import combinations,permutations
from functools import reduce
from sympy import Poly,symbols,Rational
from weights import survivors,edges,deficits
from reflect import run
import sys
q=symbols('q')
one=Poly(1,q); zero=Poly(0,q); Q=Poly(q,q)
e=[one]*5
def dot(x,y):
    return sum((a*b for a,b in zip(x[:4],y[:4])),zero)+Q*x[4]*y[4]
def primitive(x):
    g=reduce(Poly.gcd,x)
    return [t.exquo(g) for t in x]
def normal(a,b,c):
    # Orthogonal in diag(1,1,1,1,q) to e,a,b,c.
    # Eliminate the last coordinate by e, then take four signed minors.
    R=[[x[i]-x[4] for i in range(4)] for x in [a,b,c]]
    def det(i,j,k):
        a,b,c=R
        return (a[i]*(b[j]*c[k]-b[k]*c[j])+
                a[j]*(b[k]*c[i]-b[i]*c[k])+
                a[k]*(b[i]*c[j]-b[j]*c[i]))
    v=[det(1,2,3),-det(0,2,3),det(0,1,3),-det(0,1,2)]
    return primitive([Q*t for t in v]+[-sum(v,zero)])
def reflect(x,v):
    d=dot(v,v); s=2*dot(v,x)
    return primitive([d*a-s*b for a,b in zip(x,v)])
def interval(p,l,h):
    # Range enclosure by interval Horner, for 0 <= l <= h.
    a=b=0
    for k in p.all_coeffs():
        a=min(a*l,a*h)+k
        b=max(b*l,b*h)+k
    return a,b
def check(H,S):
    score,(I,rows,left)=run(H)
    assert score==0 and not left
    X={i:[one if r==j else zero for r in range(5)] for j,i in enumerate(I)}
    for a,i,B in rows:
        v=normal(*(X[b] for b in B))
        X[a]=reflect(X[i],v)
    for x in X.values():assert dot(x,x)==dot(e,x)**2
    num={(i,j):dot(X[i],X[j]) for i,j in combinations(sorted(X),2)}
    cond=[v for (i,j),v in num.items() if j not in H[i] and not v.is_zero]
    assert cond
    p=reduce(Poly.gcd,cond).sqf_part()
    signs=[]
    for i,j in edges(H):
        t=num[i,j]
        d=dot(e,X[i])*dot(e,X[j])
        for a in [t,d-t]:
            # a/d must be strictly positive
            p=p.exquo(p.gcd(a))
            signs.append((a,d))
    for x in X.values():p=p.exquo(p.gcd(dot(e,x)))
    roots=[]
    intervals=p.intervals(eps=Rational(1,10**24),inf=0,sup=1)
    for (l,h),m in intervals:
        if h<=0 or l>=1:continue
        assert m==1
        for a,b in signs:
            lo,hi=interval(a,l,h)
            u,v=interval(b,l,h)
            if hi<0<u or v<0<lo:break
        else:roots.append((l,h))
    if len(roots)==1:
        verify_root(H,S,X,num,*roots[0])
    return p,roots
def verify_root(H,S,X,num,l,h):
    assert 0<l<=h<1
    # Regardless of the sign of each projective representative.
    scales={i:interval(dot(e,x),l,h) for i,x in X.items()}
    assert all(a*b>0 for a,b in scales.values())
    upper={}
    for i,j in edges(H):
        a,b=interval(num[i,j],l,h)
        r,s=scales[i];t,u=scales[j]
        bounds=[x/(y*z) for x in [a,b] for y in [r,s] for z in [t,u]]
        assert min(bounds)>0 and max(bounds)<1
        upper[i,j]=max(bounds)
    for C in S:
        assert sum(x for (i,j),x in upper.items() if i in C and j in C)<1
if __name__=='__main__':
 for fn in sys.argv[1:]:
    for g,H,S in survivors(fn):
        E={tuple(sorted(x^y)) for x,y in combinations(map(frozenset,S),2) if len(x^y)==2}
        assert not any(deficits(H)) and E==set(edges(H))
        p,r=check(H,S)
        print(g,len(S),len(r),p.degree(),r,p.all_coeffs()[::-1],flush=True)
