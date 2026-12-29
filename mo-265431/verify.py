"""Exact rational bounds for the constants. Optional finite circle diagnostics."""
from fractions import Fraction as F
import sys

def atan_bounds(z):
    xs = [(-1)**j*z**(2*j+1)/(2*j+1) for j in range(12)]
    return sum(xs),sum(xs[:-1])
a,b = atan_bounds(F(1,5))
h,i = atan_bounds(F(1,239))
lo,hi = F('3.14159'),F('3.14160')
assert lo < 16*a-4*i < 16*b-4*h < hi  # Machin's identity
s,c = F(1,40),F(2,3)
w = 1-3*s
k = 3*s/w
A = (1+c)*(1-s)-(1+c*k)*(4/lo+2*s)
C = (1+c)*(4/hi**2-2*s)-(1+c*k)*4*s-c*(k*(1+2/lo)+4/(lo**2*w))
lip = 1+c+2+c*(3+4/lo)/w
assert A>F('.230') and C>F('.106')>F('.230')*4/lo**2
assert lip<F('6.75') and F('.230')-F('6.98')/100>F('.155')
bad = (1-c*k)-(1+c*k)*4/lo
good = (1-c*k)-(1+c*k)*F(3,4)
assert bad>F('-.397') and good>F('.155')
assert F(155,552)>F('.28')
assert 14*hi**2 < 16*9
for label,x in zip(('A lower','C lower','Lipschitz upper','bad lower','good lower'),(A,C,lip,bad,good)):
    print(label,round(float(x),8))
print('All rational checks passed.')
if '--circle' not in sys.argv:
    sys.exit()

import numpy as np
rng=np.random.default_rng(265431)
# Finite cyclic diagnostics only. Constants in the paper concern the circle.
n=240
t=np.arange(n)*(2*np.pi/n)
u=np.c_[np.cos(t),np.sin(t)]
j=(np.arange(n)[None,:]-np.arange(n)[:,None])%n
def trim(f):
    return np.sort(f,axis=-1)[...,n//40:-n//20].mean(axis=-1)
def step(f):
    g=np.maximum(f,f[j])
    a=np.abs(f-f[j])@u/n
    Q=np.linalg.norm(a,axis=1).mean()
    H=g-a@u.T
    d=(g-f).mean()
    return d,Q,(1+float(c))*d-Q-float(c)*(trim(H).mean()-trim(f))
counts=[0,0,0]
mins=[100.]*3
for trial in range(400):
    e=np.zeros(n)
    ix=rng.choice(n,n//40,replace=False)
    e[ix]=rng.normal(size=len(ix))
    B=rng.normal(size=2)*np.mean(np.abs(e))*rng.uniform(0,8)
    for typ,f in enumerate((e+u@B,e-2*u@(u.T@e/n),rng.normal(size=n))):
        d,Q,D=step(f)
        counts[typ]+=1
        if typ<2:
            assert D>=.230*d
        if Q<=.75*d:
            assert D>=.155*d
        assert D>=-.397*d
        mins[typ]=min(mins[typ],D/d)
print('Finite diagnostics at',n,'angles')
for typ,num,r in zip(('harmonic plus defects','centered defects','Gaussian'),counts,mins):
    print(typ,num,'minimum observed D/d',round(r,6))
