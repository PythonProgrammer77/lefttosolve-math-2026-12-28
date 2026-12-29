"""Exact rational verifier for the projection inequality. Uses the standard library only."""
from math import comb
from fractions import Fraction as F
from pathlib import Path
import json

def problem(n,m=None):
    h=((m or n)-1)//2
    keys=[(j,t) for j in range(h+1) for t in range(j-(j==0),h+1)]
    edges=[[(k,t,c) for (k,t) in keys for c in range(2) if k+c==j and 2*(k+c)<=n] for j in range(n//2+1)]
    edges+=[[(j,t,2) for k,t in keys if j==k] for j in range(1,h+1)]
    def form():
        return [[[F(0)]*len(e) for _ in e] for e in edges]
    def add(M,L,R,v=1):
        if not v:return
        i=L[0]+(L[2] if L[2]<2 else n//2)
        if i>=len(edges) or L not in edges[i] or R not in edges[i]:return
        k=edges[i].index(L);l=edges[i].index(R)
        M[i][k][l]+=F(v,2)
        M[i][l][k]+=F(v,2)
    def dot(M,j,s,t,v):
        for c in range(3 if j else 2):add(M,(j,s,c),(j,t,c),v)
    def transfer(M,j,s,t,v):
        a,b=(j,s,0),(j,s,1)
        add(M,a,(j,t,0),v*F(n-j+1,n-2*j+1))
        add(M,a,(j-1,t,1),v*F(j,n-2*j+1))
        if 2*j+2<=n:
            add(M,b,(j,t,1),-v*F(j+1,n-2*j-1))
            add(M,b,(j+1,t,0),-v*F(n-j,n-2*j-1))
    Z=form()
    if m is None:
        dot(Z,0,0,-1,1)
        for j in range(h+1):
            (dot if n%2 else transfer)(Z,j,h,h,(-1)**(j+1)*comb(n,j))
    else:
        alpha=F(m*n-1,m*(n-1))
        beta=F(m-1,n-1)
        dot(Z,0,0,-1,-alpha)
        for k in range(m):
            t=k//2
            for j in range(t+1):
                (transfer if k%2 else dot)(Z,j,t,t,(-1)**(k+j)*comb(n,j)*F(comb(m-1,k),k+1))
    C=[]
    pairs=[]
    for j,s in keys:
        for i,t in keys:
            if i!=j or t==h:continue
            M=form();dot(M,j,s,t+1,1)
            if t==-1:
                dot(M,j,s,t,-1)
                if m is None:add(M,(0,s,1),(0,-1,1),-n)
                else:add(M,(0,s,0),(0,-1,0),-n*beta)
            else: transfer(M,j,s,t,-1)
            C.append(M);pairs.append((j,s,t))
        if j:
            M=form();dot(M,j,s,j,1)
            add(M,(j,s,0),(j-1,j-1,1),-F(j,n-2*j+1))
            C.append(M);pairs.append((j,s,j-1))
    return edges,Z,C,pairs

def psd(M):
    # Symmetric elimination. A zero pivot requires the entire remaining row to vanish.
    n=len(M)
    for i in range(n):
        assert all(M[i][j]==M[j][i] for j in range(i))
    rank=0
    for i in range(n):
        v=M[i][i]
        if v<0:raise ValueError("negative pivot")
        if not v:
            if any(M[i][i:]):raise ValueError("nonzero row at zero pivot")
            continue
        rank+=1
        for j in range(i+1,n):
            r=M[i][j]/v
            for k in range(j,n):M[j][k]-=r*M[i][k]
    return rank

def test(data):
    tasks=[(n,None) for n in range(3,37)]+[(n,m) for n in range(5,9) for m in range(4,n)]
    for n,m in tasks:
        E,H,C,pairs=problem(n,m)
        x=list(map(F,data[str(n) if m is None else f'{n},{m}']))
        assert len(x)==len(C)
        for v,M in zip(x,C):
            for A,B in zip(H,M):
                for i,row in enumerate(B):
                    for j,y in enumerate(row):
                        if y:A[i][j]+=v*y
        ranks=[psd(M) for M in H]
        print('n =',n,'m =',m,'multipliers',len(x),'PSD ranks',ranks,flush=True)
if __name__=='__main__':
    test(json.loads(Path(__file__).with_name('certificates.json').read_text()))
