"""Exhaustion of sweep orders by subset recursion. NumPy only."""
import numpy as np
from itertools import permutations
from math import factorial

def tensor(A):
    n=len(A)
    H=np.linalg.cholesky(A)
    P=[np.eye(n)-np.outer(v,v) for v in H]
    B=[np.kron(p,p) for p in P]
    M=[np.eye(n*n)]
    for s in range(1,1<<n):
        M.append(sum(B[i]@M[s^(1<<i)] for i in range(n) if s&(1<<i))/s.bit_count())
    T=M[-1]
    assert np.max(abs(T.T-T))<1e-12
    if n<=4:
        direct=np.zeros_like(T)
        for p in permutations(range(n)):
            G=np.eye(n)
            for i in p:
                G[i]-=A[i]@G
            G=H.T@G@np.linalg.inv(H.T)
            direct+=np.kron(G,G)/factorial(n)
        assert np.max(abs(T-direct))<1e-10
    return np.linalg.eigvalsh(T)[-1]

def test():
    rng=np.random.default_rng(4102505)
    count=0
    for n in range(2,9):
        maxratio=0.
        for rank in range(1,n):
            for trial in range(4):
                H=rng.normal(size=(n,rank))
                H[:,0]*=10**trial
                H/=np.linalg.norm(H,axis=1)[:,None]
                for s in (.0001,.02,.1,.25,.45,.5,n*(1-np.sqrt(1-1/n)),.65,.9):
                    A=(1-s)*(H@H.T)+s*np.eye(n)
                    assert abs(np.linalg.eigvalsh(A)[0]-s)<1.e-12
                    val=tensor(A)
                    t=max((1-1/n)**n,(1-s/n)**(2*n))
                    assert val<t+1.e-11
                    maxratio=max(maxratio,val/t)
                    count+=1
        print('n =',n,'largest ratio to conjectured bound %.10f'%maxratio,flush=True)
    print('Cases checked:',count)
if __name__=='__main__':test()
