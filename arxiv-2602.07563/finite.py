"""Certification for individual boards. Omitting the k smallest scales."""
from verify import *
from multiprocessing import Pool
def one(c):
 k,m,n=c
 p,scales=numerator(*c)
 scales+= [Fraction(i*m,(m-k+i)*k) for i in range(1,k+1)]
 d=p.degree();scales=sorted(scales,reverse=True)[:d]
 L=(6*k*k).bit_length();T=1<<L
 ctx.prec=4*d+180
 v=A(p)*(1/arb(p[0]))
 for i in range(L):
  if i==5:ctx.prec=2*d+160
  if i==8:ctx.prec=d+160
  c=v.coeffs();a=A(c[::2]);b=A(c[1::2]);v=a*a-(b*b).left_shift(1)
  assert v.degree()==d
 ctx.prec=100;prod=arb(1);s=arb(0)
 for j,x in enumerate(scales,1):
  prod *= 2*(arb(x.denominator)/x.numerator)**T
  s+=prod*abs(v[j])
 assert s<1, (k,m,n,s)
 return float(s)
def boards(k):
 for n in range(k,3*k):
  for m in range(k,n+1):
   yield k,m,n
if __name__=='__main__':
 with Pool(3) as pool:
  for k in range(2,26):
   v=pool.map(one,boards(k),chunksize=6)
   print(k,len(v),max(v),flush=True)
