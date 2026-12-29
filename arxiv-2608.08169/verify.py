"""Exact algebraic checks with SymPy. No simulation and no floating-point assertions."""
from sympy import Rational as F, Matrix, diag, eye, zeros, ones
from random import Random
rng=Random(260808169)

def parameters(a,b):
    R=(b-a)/(b+a)
    return 1+min((b-a)**2/(4*a*a),max(F(1,2),R*R/(1-R)))/4
p=F(6,100)
M=parameters(p*(1-p),F(1,4))
m=1-2*p
assert m*m*M < F(993,1000)**2
print('Floor 0.06, M =',M,'m^2 M =',m*m*M)

def system(A,mu):
    w=A.multiply_elementwise(ones(*A.shape)-A)
    v=w*mu
    D=diag(*mu)
    C=diag(*v)+w*D
    f=A*mu
    u=ones(len(mu),1)
    g=C.inv()*f
    h=C.inv()*u
    lam=mu.dot(g)/mu.dot(h)
    g=g-lam*h
    return w,v,D,C,f,lam,g,g.dot(D*C*g)
count=0
for n in range(2,10):
    for i in range(12):
        A=zeros(n)
        for x in range(n):
            for y in range(x+1):
                A[x,y]=A[y,x]=F(rng.randint(1,99),100)
        mu=Matrix([rng.randint(1,17) for _ in range(n)])
        mu=mu/sum(mu)
        w,v,D,C,f,lam,g,E=system(A,mu)
        assert mu.dot(g)==0
        assert f.dot(D*g)==E
        assert C*g==f-lam*ones(n,1)
        assert D*C==C.T*D
        dv=w*D*g
        I=sum(mu[j]*v[j]*(g[j]+dv[j]/(2*v[j]))**2 for j in range(n))
        assert I==E+sum(mu[j]*dv[j]**2/(4*v[j]) for j in range(n))
        assert I<=parameters(min(w),max(w))*E
        # Split the first type into two identical copies with unequal weights.
        idx=[0,*range(n)]
        mu2=Matrix([mu[0]/3,2*mu[0]/3,*list(mu)[1:]])
        Z=system(A.extract(idx,idx),mu2)
        assert Z[-1]==E and Z[-3]==lam
        count+=1
print(count,'finite type systems checked, including Fisher decomposition and cost invariance')
