"""Finite diagnostics for Sections 3 to 5. Python 3.10+."""
from math import gcd,lcm
from itertools import product
from collections import Counter
checks=Counter()

def phase_tests():
    for p in (3,5,7,11):
        for a in range(1,4):
            M=p**a
            units=[i for i in range(1,M) if i%p]
            for c in units:
                orders={M//gcd(c+v,M) for v in units}
                assert orders=={p**j for j in range(a+1)}
                # Cancellation for c kills the opposite sign.
                assert all((v-c)%p for v in units if (v+c)%p==0)
                checks["phase orders"]+=1
    for p,r in ((3,5),(3,7),(5,7),(5,11),(7,13),(11,13),(13,17)):
        for c in range(1,r):
            assert len({t*c%r for t in (1,-1,p,-p)})==4
            assert len({t*c%r for t in (1,p)})<r-1
            checks["signed multipliers"]+=1

def test_power(p,e):
    units=[p**i for i in range(e+1)]
    for vals in product((0,2,3,4,5,6,8,10,12,15,18,20,25,27),repeat=e+1):
        if not any(vals):continue
        N=max(u*k for u,k in zip(units,vals))
        tied=[(u,k) for u,k in zip(units,vals) if u*k==N]
        for (u,k),(v,j) in zip(tied,tied[1:]):
            for h in range(1,j+1):
                for b in units:
                    if b<=u:continue
                    R=(k-h)*b
                    assert R>N and R>h*b
                    assert all(t<b for t,q in zip(units,vals) if (q-h)*lcm(t,b)>=R)
                    checks["power ties"]+=1

def test_pair(p,r):
    for A,B,C,E in product((0,*range(2,15)),repeat=4):
        T={1:A,p:B,r:C,p*r:E}
        N=max(u*k for u,k in T.items())
        if N==0:continue
        def check_sample(h,b,first,expect):
            # Superset of possible layers, including every smaller layer
            # consistent with the prime power first appearing at h.
            cand=[(abs(k-h)*lcm(u,b),u,k) for u,t in T.items()
                  for k in range(2,t+1) if k>h or u%first]
            R=max(i[0] for i in cand)
            assert R>=expect>N
            winning=[(u,k) for z,u,k in cand if z==R]
            if b==p*r:
                assert all(k>h for u,k in winning) or all(u%r for u,k in winning)
            elif b==r:
                assert all(u%r for u,k in winning)
            else:
                assert b==p and all(k>h and u%p for u,k in winning)
                if len(winning)>1:assert p*(A-h)==p*r*(C-h)>=N
            checks["sample calls"]+=1
        def sample_r(upper,q):
            for h in range(1,upper+1):
                for b in (r,p*r):
                    check_sample(h,b,r,lcm(q,b)*(T[q]-h))
        def sample_p(upper,q):
            for h in range(1,upper+1):
                for b in (p,p*r):
                    check_sample(h,b,p,lcm(q,b)*(T[q]-h))
        if A>C:
            for h in range(1,C):
                if p*(A-h)==p*r*(C-h)>=N:
                    assert A>2*C and r*(A-C)>N
                    sample_r(C,1)
                    checks["small prime collisions"]+=1
        if sum(u*t==N for u,t in T.items())<2:continue
        if A==N:
            if C or E:sample_r(min(t for t in (C,E) if t),1)
            else:sample_p(B,1)
        elif p*B==N==p*r*E:sample_r(E,p)
        elif r*C==N==p*r*E:sample_p(E,r)
        else:
            assert N==p*B==r*C
            sample_r(C,p)
        checks["pair ties"]+=1

if __name__=='__main__':
    phase_tests()
    for p,e in ((3,4),(5,3),(7,2)):test_power(p,e)
    for p,r in ((3,5),(3,7),(5,7),(5,11),(7,11)):test_pair(p,r)
    for name in sorted(checks):print(name,checks[name])
