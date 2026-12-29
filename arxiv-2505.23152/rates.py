"""Rational Bernstein certificates for the scalar comparison."""
from math import comb, prod, lcm
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
class Poly(dict):
    def __init__(self,z):
        super().__init__(z if isinstance(z,dict) else {(0,0,0):z})
    def __add__(self,z):
        r=defaultdict(int,self)
        for a,v in Poly(z).items():r[a]+=v
        return Poly({a:v for a,v in r.items() if v})
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,z):return self+(-z)
    def __rsub__(self,z):return (-self)+z
    def __mul__(self,z):
        r=defaultdict(int)
        for (a,b,c),v in Poly(z).items():
            for (i,j,k),w in self.items():r[i+a,j+b,k+c]+=v*w
        return Poly({a:v for a,v in r.items() if v})
    __rmul__=__mul__
    def __pow__(self,k):
        assert k>=0
        if k==0:return Poly(1)
        return self*(self**(k-1))
    def __truediv__(self,k):return self*Q(1,k)

def comparison(n,c,lo,hi,high):
    t,u,v=(Poly({tuple(int(i==j) for i in range(3)):1}) for j in range(3))
    s=lo+(hi-lo)*t
    p=1-s
    L=1+(n-1)*p
    def data(z):
        x=1+p*z
        q={k:1+Q(k,n-1)*(z+1) for k in range(3,n)}
        D=prod(q.values(),start=Poly(1))
        F=0
        for k in range(n):
            if k<=2:
                b=1-Q(k,2*(n-1))*z
                if k==2:b+=Q(1,3*(n-1)*(n-2))*(z*z-(n-1))
                h=b*D
            else:
                h=Q((k+1)*n-1,(k+1)*(n-1))*prod((r for j,r in q.items() if j!=k),start=Poly(1))
            F+=comb(n-1,k)*s**(n-1-k)*p**k*h
        return x,D,F,1-c+(1-1/c)*x*x
    x,D,F,H=data(n*u-1)
    y,E,G,I=data(n*v-1)
    a,b=1+x,1+y
    d=1-(Q(n-1,n)**n if high else (1-s/n)**(2*n))
    base=x*F*E*a*a*b+y*G*D*b*b*a-d*D*E*a*a*b*b
    correction=x*y*D*E*((b*H+a*I)*(1+s)*(1+L)/(2*n)
                            -2*(x-y)**2*(1+L-p)/(n*(n-1)))
    return base*(1+L-p)+correction

def coefficients(f):
    ds=[max(a[i] for a in f) for i in range(3)]
    den=lcm(*(v.denominator for v in f.values()))
    g={a:int(v*den) for a,v in f.items()}
    for i,d in enumerate(ds):
        s=lcm(*(comb(d,h) for h in range(d+1)))
        z=defaultdict(int)
        for a,v in g.items():
            h=a[i]
            for k in range(h,d+1):
                z[a[:i]+(k,)+a[i+1:]]+=v*comb(k,h)*(s//comb(d,h))
        g=z
    return ds,g

def check(ds,g,t=0):
    if all(x>=0 for x in g.values()):return 1
    if t>=24:raise ValueError("subdivision depth")
    i=t%3
    d=ds[i]
    r=defaultdict(int);l=defaultdict(int)
    for a in product(*(range(x+1) if j!=i else range(1) for j,x in enumerate(ds))):
        def idx(k):return a[:i]+(k,)+a[i+1:]
        row=[g.get(idx(k),0) for k in range(d+1)]
        for k in range(d+1):
            l[idx(k)]=row[0]<<(d-k)
            r[idx(d-k)]=row[-1]<<(d-k)
            row=[x+y for x,y in zip(row,row[1:])]
    return check(ds,l,t+1)+check(ds,r,t+1)

if __name__=='__main__':
    for n in range(3,9):
        for a,b,c in [(0,40,Q(2)),(40,52,Q(3)),(52,100,Q(3))]:
            R=comparison(n,c,Q(a,100),Q(b,100),a>=52)
            ds,g=coefficients(R)
            print('n',n,'interval',a,b,'/100','degrees',ds,'boxes',check(ds,g),flush=True)
