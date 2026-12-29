"""Read exact search output, then reconstruct and classify the realizations."""
from itertools import combinations
from pathlib import Path
from algebra import check
from orientation import count
from weights import deficits,edges,survivors
import sys
expected={5:(1,1),6:(0,0),7:(1,1),8:(1,1),9:(4,4),10:(6,7),11:(25,34)}
def verify(n,fn):
    seen=set(); components=0
    for g,H,S in survivors(fn):
        assert len(H)==n and g not in seen
        seen.add(g)
        E={tuple(sorted(x^y)) for x,y in combinations(map(frozenset,S),2) if len(x^y)==2}
        assert not any(deficits(H)) and E==set(edges(H))
        assert all(any({i,j}<=c for c in S) for i,j in combinations(range(n),2))
        for C in S:
            for j in set(range(n))-C:
                assert sum(C!=D and D<=C|{j} for D in S)==1
        pos,neg=count(H,S)
        components+=1+(neg==0)
        mandatory=set.intersection(*S)
        if n==5:
            assert not E and len(S)==1
            print(g,'simplex');continue
        p,r=check(H,S)
        assert len(r)==1
        l,h=r[0]
        if n==10:
            if p.all_coeffs()==[-1,-5,-2,38,67,-1] or p.all_coeffs()==[1,5,2,-38,-67,1]:
                assert 14801<10**6*l<10**6*h<14802
            else:assert h*10**6<14801
        if n==11 and 10**6*h>=14801:
            assert len(mandatory)==2
            def good(t):
                ss=[x for x in S if not x&t]
                return all(any({a,b}<=c for c in ss) for a,b in combinations(set(range(n))-t,2)) and len(set.intersection(*ss))==2
            assert any(good(set(t)) for t in combinations(range(n),2))
        print(g,len(S),pos,neg,len(mandatory),l,h,*p.all_coeffs()[::-1])
    print('classes',n,'shapes',len(seen),'components',components)
    assert (len(seen),components)==expected[n]
if __name__=='__main__':
    path=Path(sys.argv[1])
    for n in expected:verify(n,path/('c%d.res'%n))
