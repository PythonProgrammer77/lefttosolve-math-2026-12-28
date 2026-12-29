"""Rational checks for the scale choices, radial maps and diameter margins in Lemma 3."""
from fractions import Fraction as Q
from itertools import product
def norm(v):
    return max(map(abs,v))
def sub(v,w):
    return tuple(i-j for i,j in zip(v,w))
def add(v,w):
    return tuple(i+j for i,j in zip(v,w))
def dil(v,r):
    return tuple(i*r for i in v)
def radial(v,r):
    return dil(v,r/norm(v))

def margins():
    # Normalize b to 1. Largest admissible movement of each perturbation.
    a=Q(1,8)
    assert 2*a+a/4 < 1
    assert a-a/4-Q(1,32)==a/2
    assert 1+2*a+a/4+Q(1,32)<2
    # All outward/inward directions including maximum cancellation.
    for m in range(1,5):
        count=0
        for v in product([a*i/2 for i in range(-2,3)],repeat=m):
            for e in product([-1,1],repeat=m):
                u=dil(e,a)
                assert norm(sub(u,v))<=2*a
                assert norm(u)==a
                count+=1
        print('dimension',m,'small-vector replacements',count)

def holes():
    # Q=[-1,1]^2. Track all earlier clearance restrictions as holes are added.
    # The sample centers converge to one face and are disjoint from old holes.
    holes=[]
    bounds=[]
    for i in range(14):
        eta=Q(1,2**(i+4))
        gaps=[Q(1)]
        for p,r in holes:
            gaps.append(1-norm(p)-r)
            for t,s in holes:
                if t!=p:
                    gaps.append(norm(sub(t,p))-r-s)
        assert min(gaps)>0
        width=min(eta/2,min(gaps)/4)
        # A collar of width w moves the boundary by w/2 and fixes its inside.
        b=width/4
        bounds.append(b)
        p=(1-Q(1,2**(i+1)),Q(0))
        r=min(min(bounds)/128,Q(1,2**(i+4)))
        assert all(2*r<old/32 for old in bounds)
        assert norm(p)+r<1 and all(norm(sub(t,p))>r+s for t,s in holes)
        holes.append((p,r))
    count=0
    for p,r in holes:
        for v in product(range(-8,9),repeat=2):
            if not norm(v):
                continue
            x=add(p,dil(v,r/8))
            y=add(p,radial(sub(x,p),r))
            assert norm(sub(y,p))==r
            assert norm(sub(y,x))<=r
            assert all(norm(sub(y,t))>=s for t,s in holes)
            count+=1
    print('holes',len(holes),'radial checks',count)
if __name__=='__main__':
    margins()
    holes()
    print('All assertions passed. Topological and infinite steps are analytic.')
