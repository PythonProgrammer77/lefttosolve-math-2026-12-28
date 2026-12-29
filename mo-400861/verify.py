"""Interval certificate for the expected support comparison. Python 3 + python-flint.
Use ordinary Python with assertions enabled. No random input or floating point constants.
"""
from math import comb
from flint import arb, ctx
if not __debug__:
    raise SystemExit("Assertions must be enabled")
ctx.prec = 144
pi = arb.pi()
a = (2 / pi).sqrt()
one = arb(1)
b = arb(2)/3
M = 600
N = 96

def moment(q):
    # W = abs(G) - a (G^2 + 1)/2
    h = [one, a]
    for p in range(2,2*q+1):
        h.append((p-1)*h[p-2])
    return sum(comb(q,i)*comb(q-i,j)*(-a/2)**(q-i)*h[i+2*j]
               for i in range(q+1) for j in range(q+1-i))

def mgf(t):
    h = 1+t*a
    return (t*t/(2*h)-a*t/2).exp()*(1+ (t/(2*h).sqrt()).erf())/h.sqrt()

def central():
    mu = [moment(i) for i in range(7)]
    v,w,r = [sum((-1)**i*comb(q,i)*mu[i]*mu[q-i] for i in range(q+1))
             for q in [2,4,6]]
    h = arb(39)/40
    assert v < arb('0.091')
    assert v/h < arb('0.094')
    assert (w/40+3*v*v)/h**2 < arb('0.029')
    assert (r/1600+15*w*v/40+15*v**3)/h**3 < arb('0.017')
    t = arb('1.2')
    assert mgf(t)*mgf(-t) < 1+arb('0.052')*t*t
    d = arb('2.8')
    assert 3*t*h.sqrt() - (3*t)**2*arb('0.052') > d
    c = arb('1.02')
    assert (arb(16)/9+one/40)/(4*b**2) < c
    E = (arb('0.094')+c*arb('0.029')/2+c*c*arb('0.017')/6
         +2*c**3/d**4/(1-c/d))
    assert E < arb('0.167')
    A = b*b*(2-b*b)
    assert 1+3*(1-A)/(39*A) < arb("1.04")
    assert arb('0.167')*arb('1.04') < arb('0.175')
    print("Central estimates passed. Moment bounds use",v,w,r)

def L(x):
    return 2*(1-x) if 3*x < 1 else (1+x)**2/(4*x)

def H(k,x):
    A = x*x*(2-x*x)
    return (one.max(1/(x*(2-x*x)**arb('1.5'))) *
            (1+3*(1-A)/((k-1)*(A+2*x*x/k))) / (1+2*x*x/k)**arb('1.5'))

def asymptotic():
    p = arb('0.36')
    assert arb('2.01')*arb(2).sqrt()/pi/p**arb('1.5')*arb('0.175') < arb('0.74')
    # Tilting the binomial by this factor puts its mode near pm.
    tilt = p*L(b).sqrt()/(1-p)
    assert tilt < 1
    small = ((tilt+L(b).sqrt())/2)**2 / tilt**(2*p)
    assert small < arb('0.949')
    rho = arb('0.963')
    for i in range(24):
        # The two formulas for L coincide at 1/3
        t = (i+1)*one/36
        assert (((t*a*one.exp().sqrt()).sqrt()+L(i*one/36).sqrt())/2)**2 < rho
    assert (1+one/M)**2*rho < 1
    assert arb('2.01')*M*M*(3*arb('0.949')**M+24*14*rho**M) < arb('0.04')
    print("All large-m bounds passed for m >=",M)

def bins(k,end):
    # Left endpoints for the integrand, right endpoints for the CDF
    root = arb(k).sqrt()
    lo = 1/root
    mean = k*(arb(k)/2).gamma()/pi.sqrt()/((arb(k)+1)/2).gamma()
    var = 1+2*(k-1)/pi-mean**2
    assert var > 0
    scale = (2*root/pi.sqrt())**k * (1+arb(k)/2).gamma() / arb(k+1).gamma()
    cumulative = arb(0)
    data = []
    for i in range(N):
        x = lo+(end-lo)*i/N
        s = lo+(end-lo)*(i+1)/N
        y = s*root
        old = cumulative
        if y < mean:
            e = mean-y
            mass = 2*scale*s**k*(var+e*e+2*e*y/(k+1)+2*y*y/((k+1)*(k+2)))
            cumulative = old.max(mass.min(2*var))
        else:
            cumulative = 2*var
        U = L(x)
        assert U > 1
        data.append((U,H(k,x)*(cumulative-old)/(U-1)))
        if y >= mean:
            break
    return data

def finite():
    bounds = [arb(0) for _ in range(M)]
    for k in range(2,M):
        data = bins(k,one)
        part = bins(k,b) if k >= 40 else []
        weight = a/(k*arb(k).sqrt())/(4**k)
        for m in range(k,M):
            j = m-k
            split = k >= 40 and 25*k >= 9*m
            grid = part if split else data
            B = sum(delta*(U**(j+1)-1) for U,delta in grid)/(j+1)
            if split:
                B += arb('0.175')
            bounds[m] += weight*B
            weight *= (m+1)**2
            weight /= 4*(j+1)**2
    for m in range(2,M):
        bounds[m] *= (m+1)*(2*m+1)
        assert bounds[m] < arb('0.95'), (m,bounds[m])
    for lo,hi in [(2,39),(40,99),(100,199),(200,399),(400,599)]:
        U = arb(0)
        for m in range(lo,hi+1):
            U = U.max(bounds[m])
        print(lo,hi,U)
    print("All finite bounds passed.")

if __name__ == "__main__":
    central()
    asymptotic()
    finite()
