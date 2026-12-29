"""Exact certificates for n=7,8. Requires Python 3 and python-flint."""
import json
from math import comb, factorial, lcm
from pathlib import Path
from flint import fmpq_poly as Poly, fmpq as Q
if not __debug__:
    raise SystemExit("Use Python with assertions enabled")

def dual(n):
    rows = json.loads(Path(f'dual{n}.json').read_text())
    assert all(type(t) is int for row in rows for t in row)
    assert all(2 <= i <= n and j >= i for i,j,d in rows)
    return [(i,j,Q(d,10**10)) for i,j,d in rows]

def pure(i,j):
    return Q(i,comb(i+j-1,j))

def polynomial(n,k,lam):
    # Coefficients of X^r, polynomials in Y.
    p = [Poly() for _ in range(max(j for _,j,_ in lam)+n+1)]
    for i,j,d in [(n,n,k-Q(n,2))]+[(i,j,-v) for i,j,v in lam]:
        if i < k: continue
        w = d*comb(i,k)*comb(j,k)/(2**(i+j))
        for h,l in [(i-k,j-k),(j-k,i-k)]:
            for r in range(h+1):
                coef = w*comb(h,r)*((-1)**r)/2
                # Even total degree survives negation.
                p[r] += coef*Poly([comb(l,s) if (r+s)%2==0 else 0
                                    for s in range(l+1)])
    while len(p)>1 and not p[-1]: p.pop()
    return p

def pieces(k):
    # Subintervals for the positive parts in F_k.
    cuts = sorted({Q(0)} | {1-Q(2*i,k) for i in range(k//2+1)})
    assert cuts[0]==0 and cuts[-1]==1
    for lo,hi in zip(cuts,cuts[1:]):
        Y = Poly([lo,hi-lo])
        F = Poly([1])
        for i in range(k+1):
            if 2*i<k*(1-lo):
                assert 2*i <= k*(1-hi)
                F -= Q(2*(-1)**i*comb(k,i),factorial(k))*(k*(1-Y)/2-i)**k
        yield Y,F

def bernstein(p,Y,F):
    # Substitute X=Y+t*(F-Y). Power coefficients in t are polynomials in u.
    g = [sum(comb(i,r)*p[i](Y)*Y**(i-r) for i in range(r,len(p)))*(F-Y)**r
         for r in range(len(p))]
    m = len(g)-1
    d = max(0,max(f.degree() for f in g))
    # Bernstein transform in t, then in u. Clear positive common denominators.
    z = [sum(Q(comb(i,r),comb(m,r))*g[r] for r in range(i+1))
         for i in range(m+1)]
    scale = lcm(*(int(f.denom()) for f in z))*lcm(*(comb(d,r) for r in range(d+1)))
    grid = []
    for f in z:
        row = [scale*f[r]/comb(d,r) for r in range(d+1)]
        assert all(w.denom()==1 for w in row)
        a = [int(w.numer()) for w in row]
        grid.append([sum(comb(i,r)*a[r] for r in range(i+1)) for i in range(d+1)])
    return grid

def split(A):
    # Bisect each row by de Casteljau, retaining a common factor 2^degree.
    left,right=[],[]
    for row in A:
        L,R=[],[]
        while row:
            L.append(row[0] << (len(row)-1))
            R.append(row[-1] << (len(row)-1))
            row=[x+y for x,y in zip(row,row[1:])]
        left.append(L)
        right.append(R[::-1])
    return left,right

def check(A,depth=0):
    if min(map(min,A))>=0: return 1
    assert depth<60 and all(A[i][j]>=0 for i in [0,-1] for j in [0,-1]),depth
    return sum(check(list(zip(*B)),depth+1) for B in split(A))

def certify(n):
    lam = dual(n)
    gap = (1-Q(n,2))*pure(n,n)+sum(d*(1-pure(i,j)) for i,j,d in lam)
    print('n',n,'bound above n/2',gap)
    assert gap > {7:Q(397,10000),8:Q(17,10000)}[n]
    for k in range(2,n+1):
        p=polynomial(n,k,lam)
        counts=[check(bernstein(p,Y,F)) for Y,F in pieces(k)]
        print('k',k,'leaf counts',counts,flush=True)

if __name__=='__main__':
    certify(7)
    certify(8)
    print('Exact certificates passed')
