"""Exact finite-chain checks using SymPy 1.14. Right boundary fixed at 1."""
from itertools import product
from sympy import Matrix, Rational as R, eye, zeros, prod

def states(n):
    return list(product([0,1],repeat=n))

def generator(n,z,u,e):
    X=states(n)
    Q=zeros(len(X))
    for i,x in enumerate(X):
        for j in range(n):
            y=x[:j]+(1-x[j],)+x[j+1:]
            r=(x+(1,))[j+1]*(z if x[j]==0 else 1-z)+e*(u if x[j]==0 else 1-u)
            Q[i,X.index(y)]+=r
            Q[i,i]-=r
    return Q

def basis(n,z):
    return Matrix([[prod(z if b else 1-z for b in x) for x in states(n)]])

def stationary(Q,forcing=None):
    A=Q.T
    A[-1,:]=Matrix([[1]*Q.rows])
    B=zeros(Q.rows,1) if forcing is None else forcing.T
    B[-1]=int(forcing is None)
    return A.inv().multiply(B).T

def check(n,z,u,e):
    Q=generator(n,z,u,e)
    pi=stationary(Q)
    assert pi*Q==zeros(1,Q.rows) and min(pi)>0
    Q0=generator(n,z,u,0)
    pi0=basis(n,z)
    assert pi0*Q0==zeros(1,Q.rows)
    slope=stationary(Q0,-pi0*(Q-Q0)/e)
    law=basis(n,z)
    lin=basis(n,z)
    for j in range(n):
        m=n-j-1
        one=eye(2**m)
        X=states(m)
        kill=Matrix.diag(*[(x+(1,))[0] for x in X])
        lift=Matrix.vstack(-z*one,(1-z)*one)
        duplicate=Matrix.vstack(one,one)
        suffixQ=generator(m,z,u,e)
        A=kill+e*one-suffixQ
        assert generator(m+1,z,u,e)*lift == -lift*A+e*(u-z)*duplicate
        marginal=pi*Matrix.vstack(*([one]*2**(j+1)))
        functional=Matrix.hstack(*[p*Matrix.hstack(-one,one) for p in basis(j,z)])
        law+=e*(u-z)*marginal*A.inv()*functional
        lin+=(u-z)*basis(m,z)*(kill-generator(m,z,u,0)).inv()*functional
    assert law==pi and lin-pi0==slope
    return Q.rows
for z,u,e in [(R(1,10),R(9,10),R(1,99)),(R(1,4),R(1),R(1,100000)),(R(3,4),R(1,8),R(1,4)),(R(1,2),R(1,2),R(1,15))]:
    count=sum(check(n,z,u,e) for n in range(1,6))
    print('z',z,'u',u,'epsilon',e,'lengths 1..5,',count,'stationary masses and derivatives')
print('All generator, stationary and first-order identities hold exactly.')
