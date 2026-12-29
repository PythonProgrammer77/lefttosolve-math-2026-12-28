"""Independent checks for selected finite ranges. Python 3, no dependencies."""
from collections import Counter
from math import comb, isqrt
import sys

def falling(n,a):
    f=[1]
    for j in range(n):
        f=[(a-j)*x+y for x,y in zip(f+[0],[0]+f)]
    return f

def shift(n,k,D):
    return sum(comb(k,l)*falling(n-k,2*D+l)[D] for l in range(k+1))

def prime(p):
    return p>=2 and all(p%j for j in range(2,isqrt(p)+1))

def test(limit=160):
    f={(0,0):1}
    tests=zeros=ident=local=0
    for n in range(limit+1):
        cuts=Counter()
        for m in range(n+1):
            d=n-m
            for D in range(m+1):
                k=m-D
                a=f.get((2*m-n,k),0)
                if n<=16:
                    assert a==comb(n,k)*shift(n,k,D)
                    ident+=1
                if 2*m>=n:assert a>0
                if 2*m<n and D==0:assert a==0
                if a==0 and D:
                    cuts[D]+=1
                    zeros+=1
                tests+=1
        assert all(t<=7*D for D,t in cuts.items())
        expected=n*n//2+n+1-(n%2)*((n+1)//8)
        assert sum(x!=0 for x in f.values())==expected
        for p in range(3,min(n,75)+1):
            if not prime(p) or p*p<=n:continue
            # Check residual formula when b>=h. The Lucas factor for n choose k
            # can vanish, so test the actual shifted polynomials independently.
            if n>18:continue
            for d in range(n//2+1,n):
                j,h=divmod(d,p-1)
                if not 1<=h<p-1:continue
                roots=set()
                for D in range(max(j,1),n-d+1):
                    k=n-d-D
                    A,b=divmod(d+D,p)
                    actual=shift(n,k,D)%p
                    if b>=h:
                        rhs=(-1)**j*comb(A,j)*sum(comb(k,l)*falling(b,2*D+l)[b-h] for l in range(k+1))
                        assert actual==rhs%p
                    if actual==0:roots.add(D%p)
                    local+=1
                assert len(roots)<=2*h
        g=Counter()
        for (i,k),x in f.items():
            g[i+1,k]+=x
            g[i-1,k]+=x*i
            if k:g[i-1,k-1]+=x*k
            g[i+1,k+1]+=2*x
        f={idx:x for idx,x in g.items() if x}
    print('maximum order',limit,'cells',tests,'zeros with D positive',zeros)
    print('shift identity checks',ident,'local tests',local)
if __name__=='__main__':
    test(int(sys.argv[1]) if len(sys.argv)>1 else 160)
