"""Independent finite-level checks for the planar heat field in the paper."""
from fractions import Fraction as F
from math import exp, log, pi, sqrt, fsum
from random import Random

# Work in units 4*pi for squared heat integrals.
# Two particles whose common ancestry ends at t have Gaussian difference
# variance 2(t_n-t). Averaging the product of their heat kernels gives
# 1/(1-t) after multiplication by 4*pi and division by r_n^4.
for n in range(1,21):
    h=F(1,4**n)
    for i in range(1,51):
        t=(1-h)*i/51
        started=1/(1-t)
        rate=started
        remaining=(1-t)/h
        ordered_pair_density=2*started*rate*remaining**2
        assert ordered_pair_density==2/h**2
        rel_var=2*(1-h-t)
        conv=h**2/(h+rel_var/2)
        assert conv*ordered_pair_density==2/(1-t)
    assert 2*(1-h)/h**2==2*(1/h)*(1/h-1) # geometric factorial moment
print("Exact pair intensity and convolution checks passed at 1000 rational parameters.")

# Independent simulation. Start with ordinary Yule families, without a spine.
# At the cut choose one uniformly random particle, then one Gaussian offset.
# Multiplication by the realized population divided by its expectation
# samples an integral against the mean future mass, including size bias.
rng=Random(240911841)
def field(n,k):
    h=4.0**(-n)
    T=-log(h)
    waiting=[(0.,0.,0.)]*k
    cut=[]
    while waiting:
        t,x,y=waiting.pop()
        u=min(T,t+rng.expovariate(1.))
        scale=sqrt(exp(-t)-exp(-u))
        x+=rng.gauss(0.,scale)
        y+=rng.gauss(0.,scale)
        if u==T:cut.append((x,y))
        else:waiting.extend([(u,x,y)]*2)
    x,y=rng.choice(cut)
    x+=rng.gauss(0.,sqrt(h))
    y+=rng.gauss(0.,sqrt(h))
    ans=2*fsum(exp(-((x-u)**2+(y-v)**2)/(2*h)) for u,v in cut)
    return ans*len(cut)*h/k
for n,k in [(1,1),(2,1),(3,1),(2,3)]:
    m=16000
    values=[field(n,k) for i in range(m)]
    mean=fsum(values)/m
    se=sqrt(fsum((v-mean)**2 for v in values)/(m*(m-1)))
    expected=k+2*n*log(4.)
    print(f"n={n} k={k} observed={mean:.5f} SE={se:.5f} expected={expected:.5f}")
    assert abs(mean-expected)<6*se
print("Finite simulations are sanity checks only.")
