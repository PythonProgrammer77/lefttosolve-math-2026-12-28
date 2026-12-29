"""Finite checks for the marked-witness paper. Run with Python 3.10+."""
from decimal import Decimal as D, getcontext
from collections import defaultdict
from fractions import Fraction as Q
getcontext().prec=55
one=D(1)
e=one.exp()
tol=D('1e-44')

def masks(n, maxpart):
    dist={1:one}
    for j in range(1,maxpart+1):
        p=(-one/j).exp()
        rem=one
        probs=[]
        for i in range(n//j):
            probs.append(p)
            rem-=p
            p/=j*(i+1)
        probs.append(rem)
        acc=defaultdict(D)
        for m,w in dist.items():
            for v in probs:
                acc[m]+=v*w
                m=(m | m<<j)&((1<<(n+1))-1)
        dist=acc
    assert abs(sum(dist.values())-1)<tol
    return dist

def test():
    a=[one]
    P=[D(0)]
    M=[D(0)]
    H=[one]
    for j in range(1,25):
        h=(j+1)//2
        u=v=w=D(0)
        dist=masks(j,j)
        for m,z in dist.items():
            s=(m & ((1<<j)-1)).bit_count()
            u+=z*(m>>j)
            v+=z*s
            w+=z*s*s
        assert abs(v-sum(a))<tol
        a.append(u); P.append(v); M.append(w)
        if j>1:
            assert M[j]<=(1+3*one/(j-1))*M[j-1]+tol
        excess=v-j*u
        assert excess>=M[h]/(e*j)-tol
        mark=hit=D(0)
        for m,z in masks(j,j//2).items():
            small=sum(1 for r in range(h) if m>>r&1)
            rate=sum((one/(j-r) for r in range(h) if m>>r&1),D(0))
            assert D(small)/j<=rate+tol and rate<=1+tol
            hit+=z*(one if m>>j else one-(-rate).exp())
            R=sum((one-D(2*r)/j for r in range(h) if m>>r&1),D(0))
            marked_rate=sum((D(j-r)/j*(D(2*(j-r))/j-1)/2/(j-r)
                              for r in range(h) if m>>r&1),D(0))
            assert abs(marked_rate-R/(2*j))<tol
            mark+=z*(one-(-marked_rate).exp())
        assert abs(hit-u)<tol
        assert mark<H[-1] and (1-(-one/4).exp())*u/2<=mark<=u
        H.append(mark)
        print(f'{j:2d} {len(dist):7d} {u:.10f} {mark:.10f} {mark/u:.8f} {excess:.10f}')
    for r in range(9,8*23):
        if r%8==0:continue
        t=D(r)/8; n=int(t)
        W=sum(P[j]-j*a[j] for j in range(1,n+1))+(t-n)*P[n+1]
        assert abs(W-sum((t-2*j)*a[j] for j in range(n+1)))<tol
    K=Q(0)
    for n in range(1,10001):
        h=(n+1)//2
        f=Q(n*(n+1)*(n+2),h*(h+1)*(h+2))
        K+=n*f
        test=Q(n*(n+1),2*n**4)*K
        assert test<=2
        if n<=3:assert test==[1,Q(27,16),Q(11,9)][n-1]
        else:assert test<=Q(2*(n+1)**3,n*n*(n+4))<=2
    print('All finite checks passed.')
if __name__=='__main__':
    print(' k  states      p(k)         H(k)          H/p         D_k')
    test()
