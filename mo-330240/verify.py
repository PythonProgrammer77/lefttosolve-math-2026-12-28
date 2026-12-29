"""Supplementary finite checks. Uses only standard Python 3."""
from sys import argv

def recurrence(m):
    # Binary polynomial with coefficient k at bit k.
    a=[0,0,1,2]
    while len(a)<m+2:
        a.append((a[-4]<<4)^(a[-3]<<2)^(a[-2]<<1))
    return a[2:m+2]

def matrix(N):
    # Row i encodes [g^i] U(g^j) as a polynomial in a second variable with index j.
    rows=[1,0,2]
    while len(rows)<N:
        rows.append((rows[-2]<<1)^(rows[-3]<<3))
    return rows[:N]

def restrict(rows):
    return [x if i%3 else 0 for i,x in enumerate(rows)]

def rank(rows):
    p={}
    for v in rows:
        while v:
            j=v.bit_length()
            if j not in p:
                p[j]=v
                break
            v^=p[j]
    return len(p)

def compose(A,B):
    out=[]
    for row in A:
        x=0
        while row:
            bit=row&-row
            x^=B[bit.bit_length()-1]
            row^=bit
        out.append(x)
    return out

def nil_index(M):
    # Binary lifting finds the first zero power.
    P=[M]
    while any(P[-1]):
        P.append(compose(P[-1],P[-1]))
    k=0
    A=[1<<i for i in range(len(M))]
    for i in range(len(P)-2,-1,-1):
        B=compose(A,P[i])
        if any(B):
            k+=1<<i
            A=B
    return k+1

def bound(N):
    L=(N-1).bit_length()
    j=(L-1)//2
    return 1+2*L*L+2*j*(j+1)

def check(m):
    N=3*(m+1)
    A=recurrence(m)
    M=matrix(N)
    for i,v in enumerate(A):
        code=0
        while v:
            k=v.bit_length()-1
            v^=1<<k
            code|=1<<(3*k+2)
        assert M[3*i+4]==code
    assert M[1]==0
    D=m-rank(A)
    assert D==m-rank(M[1::3])
    k=(m+1)//2
    small=restrict(M[:3*k])
    d=2*k-rank(small)
    assert 2*(D+1)>=d and d*bound(3*k)>=2*k
    exponent=nil_index(restrict(M))
    assert exponent<=bound(N)
    print(m,D,N,exponent,bound(N),flush=True)

if __name__=='__main__':
    print('m relations N nilpotence_index upper_bound')
    for e in range(2,int(argv[1] if len(argv)>1 else 9)+1):
        check((1<<e)-1)
