"""Independent numerical tests with NumPy. The proofs are analytic."""
from itertools import combinations, product
from functools import lru_cache
import numpy as np

def shapes(n,k=None):
    if n==0: yield (); return
    for i in range(1,min(n,k or n)+1):
        for tail in shapes(n-i,i):
            yield (i,)+tail

def dominates(s,t):
    return all(sum(s[:r])>=sum(t[:r]) for r in range(1,len(t)+1))

@lru_cache(None)
def tabs(s):
    if not s: return [()]
    return [t+(h-1-i,) for i,h in enumerate(s)
            if i+1==len(s) or h>s[i+1]
            for t in tabs(s[:i]+((h-1,) if h>1 else ())+s[i+1:])]

def specht(s,edges):
    T=tabs(s)
    key={e:i for i,e in enumerate(T)}
    d=len(T)
    eye=np.eye(d)
    gen=[]
    for i in range(sum(s)-1):
        Q=np.zeros((d,d))
        for j,t in enumerate(T):
            a=1/(t[i+1]-t[i])
            Q[j,j]=a
            if abs(a)<1:
                u=t[:i]+(t[i+1],t[i])+t[i+2:]
                Q[key[u],j]=(1-a*a)**.5
        assert np.allclose(Q@Q,eye)
        gen.append(Q)
    result=[]
    for a,b in edges:
        Q=gen[a]
        for k in range(a+1,b):
            Q=gen[k]@Q@gen[k]
        result.append(eye-Q)
    assert np.allclose(sum(result), (len(edges)-sum(T[0]))*eye)
    return np.array(result)

def tokens(n,t,edges):
    sets=list(combinations(range(n),t))
    index={s:i for i,s in enumerate(sets)}
    result=[]
    for a,b in edges:
        L=np.zeros((len(sets),len(sets)))
        for i,s in enumerate(sets):
            if (a in s)!=(b in s):
                j=index[tuple(sorted(set(s)^{a,b}))]
                L[i,i]=1;L[i,j]=-1
        result.append(L)
    return np.array(result)

def matchings(edges,t):
    yield ()
    if t==0:return
    for i,e in enumerate(edges):
        for q in matchings([f for f in edges[i+1:] if set(f).isdisjoint(e)],t-1):
            yield (e,)+q

def stats(edges,M):
    covered=set().union(*M)
    return [2 if e in M else int(bool(set(e)&covered)) for e in edges]

def run(n,base):
    E=list(combinations(range(n),2))
    m=len(E)
    shape=[s for s in shapes(n) if len(s)>1]
    matrices={s:specht(s,E) for s in shape}
    levels=range(n//2+1)
    Tk={t:tokens(n,t,E) for t in levels}
    B={t:np.array([stats(E,M) for M in matchings(E,t)]).T for t in levels}
    cuts=np.array([[int((a in C)!=(b in C)) for a,b in E] for r in range(1,n)
                   for C in combinations(range(n),r) if 0 in C]).T
    counts=np.zeros(5,dtype=int)
    for lo in range(0,base**m,512):
        w=np.arange(lo,min(lo+512,base**m))[:,None]//(base**np.arange(m))%base
        W=w.sum(axis=1)
        connected=(w@cuts).min(axis=1)>0
        # A star of uniform positive weights.
        stars=connected&(np.count_nonzero(w,axis=1)==n-1)&(W==(n-1)*w.max(axis=1))
        deg=w@np.array([[int(v in e) for v in range(n)] for e in E])
        stars&=deg.max(axis=1)==W
        counts[0]+=len(w);counts[1]+=sum(connected)
        def eig(A):
            return np.linalg.eigvalsh(np.tensordot(w,A,axes=1))
        low={s:eig(A)[:,0] for s,A in matrices.items()}
        for t in levels:
            tau=(2,)*t+(1,)*(n-2*t)
            top=eig(Tk[t])[:,-1]
            upper=np.max(w@B[t],axis=1)
            assert np.all(top<=upper+1e-7)
            assert np.all(low[tau]>=2*W-top-1e-7)
            counts[2]+=len(w)
            for s in shape:
                if not dominates(s,tau):continue
                gap=3*low[tau]-2*low[s]
                assert np.min(gap)>-1e-7
                eq=connected&(abs(gap)<1e-7)
                predicted=stars & (t==1 and s==(2,)*(n//2))
                assert np.array_equal(eq,predicted),(n,t,s,lo)
                counts[3]+=len(w);counts[4]+=sum(eq)
    print(n,base,*counts,flush=True)
    return counts

if __name__=='__main__':
    print('n alphabet_size graphs connected token_bounds comparisons connected_equalities')
    print('total',sum(run(*args) for args in [(3,4),(4,4),(5,3),(6,2)]))
