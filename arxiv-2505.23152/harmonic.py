"""Check the transfer identity against an exact-order average numerically."""
from itertools import combinations
from math import comb,sqrt
import numpy as np
from scipy.linalg import null_space

def basis(n,j):
    if not j:return np.eye(1)
    return null_space(np.array([[set(T)<set(S) for S in combinations(range(n),j)]
                    for T in combinations(range(n),j-1)],float))
def maps(n):
    # ordered channel j from unmarked H_j,H_{j+1} to marked H_j
    out=[]
    for j in range((n-1)//2+1):
        X=basis(n,j)
        Y=basis(n,j+1)
        Z=basis(n-1,j)
        a=[];b=[]
        W0=list(combinations(range(n),j));W1=list(combinations(range(n),j+1))
        for i in range(n):
            L=[s for s in W0 if i not in s]
            a.append(Z.T@X[[W0.index(s) for s in L]])
            b.append(Z.T@Y[[W1.index(tuple(sorted(s+(i,)))) for s in L]])
        a=np.vstack(a);b=np.vstack(b)
        a/=np.linalg.norm(a[:,0])
        if b.size:b/=np.linalg.norm(b[:,0])
        V=np.column_stack((a,b))
        assert np.allclose(V.T@V,np.eye(V.shape[1]))
        out.append((a,b,Z.shape[1]))
    return out

def compressed(n,P,maps):
    d=len(P[0])
    U=[]
    for a,b,r in maps:
        # P[i] are frames for the ranges
        C=np.vstack([np.kron(a[i*r:i*r+r].T,P[i]) .T for i in range(n)])
        D=np.vstack([np.kron(b[i*r:i*r+r].T,P[i]) .T for i in range(n)])
        U.append((C.T,D.T))
    p=[0]+list(np.cumsum([a.shape[1] for a,b in U]))
    V=np.zeros((p[-1],p[-1]))
    for j,(a,b) in enumerate(U):
        K=slice(p[j],p[j+1])
        V[K,K]=(n-j+1)/(n-2*j+1)*a.T@a
        if 2*(j+1)<=n:
            t=j+1
            V[K,K]-=t/(n-2*t+1)*b.T@b
            if t<len(U):
                L=slice(p[t],p[t+1])
                V[L,K]=np.sqrt(t*(n-t+1))/(n-2*t+1)*U[t][0].T@b
                V[K,L]=-V[L,K].T
    A=U[0][0]
    return A@np.linalg.matrix_power(V,n-1)[:p[1],:p[1]]@A.T

def direct(P):
    n=len(P)
    Q=[p@p.T for p in P]
    A=[np.eye(len(P[0]))]
    for s in range(1,1<<n):
        A.append(sum(Q[i]@A[s^(1<<i)] for i in range(n) if s&(1<<i))/s.bit_count())
    return A[-1]
if __name__=='__main__':
    rng=np.random.default_rng(413)
    for n in range(2,10):
        m=maps(n)
        err=0
        for d in (2,3,4):
            for r in range(1,d):
                P=[np.linalg.qr(rng.normal(size=(d,r)))[0] for _ in range(n)]
                err=max(err,np.max(abs(compressed(n,P,m)-direct(P))))
        print(n,err)
