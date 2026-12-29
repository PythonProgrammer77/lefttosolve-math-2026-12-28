"""All decimal inequalities for the 0.29 bound. Python 3, python-flint 0.9.0."""
from flint import arb, ctx
if not __debug__:
    raise SystemExit('Use Python with assertions enabled')
ctx.prec=144
p=arb.pi()
a=arb('0.2899')
t=arb('1.04')
h=arb('0.915')
d=arb('1.59')
lo=arb('0.52')
hi=arb('0.60')

def U(r,z):
    q=(p/(4*z))**2
    coeff=[(2,3*t*t-2*t**3),(4,z*q*t**5/5),
           (6,3*z*q**2*t**7/140),(8,z*q**3*t**9/168)]
    return (r-p**2/12*sum(c*r**i for i,c in coeff),
            1-p**2/12*sum(i*c*r**(i-1) for i,c in coeff))
def check():
    # First localization.
    for r,sgn in [(arb('0.47'),1),(arb('0.74'),-1)]:
        assert r-p*p*r**2/12<a and sgn*(1-p*p*r/6)>0
    # Diameter estimate.
    b=arb('0.75')
    D=arb('1.24')
    c=arb('1.13')
    assert D*b.cos()>1/c and 4*D/p<d
    val=3*c*c-2*c**3+2/p*(b.tan()/D**2-3*c*c*b+2*c**3*D*b.sin())
    assert val>arb("1.0544")>3/(p*p*a)
    print("Diameter threshold",val,3/(p*p*a))
    # Projection strip admissibility.
    for r,z in [(arb('0.74'),arb(1)),(hi,h)]:
        assert p*r*t/(4*z)<1
        assert p*r*t*t/(4*z)<2/p
    for r,sgn in [(lo,1),(hi,-1)]:
        u,v=U(r,arb(1))
        assert u<a and sgn*v>0
        assert u < (arb("0.28950") if sgn==1 else arb("0.28894"))
        print("Hull localization",u,v)
    x=arb('0.55284')
    u,v=U(x,h)
    assert u < arb("0.289753") and abs(v) < arb("0.000018")
    assert u+abs(v)*arb('0.05')<a
    assert x-lo<arb('0.05') and hi-x<arb('0.05')
    print("Supporting tangent",u,v)
    err=2*t**3*(1/(1-(p*hi*t/(4*h))**2).sqrt()-1)
    assert err<arb('0.50')
    print("Error multiplier",err)
    # Pointwise cost for invisible pairs.
    assert d/hi>2*t*arb('0.75') and d>2*t*hi
    assert 42*t-2*d/lo>0
    C=arb('1.35')
    assert 4*d**3/(27*lo)<C
    cap=(2*t*t*(d*hi-t*hi*hi)
         +t*t*(4*d-6*t*lo)**2/(4*(42*t-2*d/lo)))
    assert cap<arb("1.324")<C
    print("Two component constant",cap)
    assert 6*arb('0.50')*hi**2<C
    assert C*(1-h)<arb("0.1174")<4*a/p**2
    print("Final contradiction",C*(1-h),4*a/p**2)
if __name__=='__main__':
    check()
    print("All constant checks passed")
