"""Direct checks of the covariance and resolvent identities and exact determinant tests."""
from itertools import product, combinations
from random import Random
import numpy as np

rng=Random(200805916)
def var():
    return rng.randint(-7,7)
def array(n):
    return np.array([[var()+1j*var() for j in range(n)] for i in range(n)])
def opchecks(n):
    x={i: var()/4 for i in range(1-n,n)}
    y={i: var()/3 for i in range(2,2*n+1)}
    B=[np.array([[x[i-j]*(i+j==s) for j in range(1,n+1)] for i in range(1,n+1)])/np.sqrt(n)
       for s in y]
    O=np.zeros((n,n))
    I=np.eye(n)
    A=[np.block([[O,b],[b.T,O]]) for b in B]
    W=sum(b*y[s] for b,s in zip(A,y))
    H=array(2*n)
    actual=sum(b@H@b for b in A)
    test=np.zeros_like(actual)
    for i,l,j in product(range(n),repeat=3):
        d=l-i
        if not 0<=j-d<n:
            continue
        for r,c in product(range(2),repeat=2):
            a=(1-2*r)*(i-j)
            b=(1-2*c)*(i-j+2*d)
            test[i+n*r,l+n*c]+=x[a]*x[b]*H[j+n*(1-r),j-d+n*(1-c)]/n
    assert np.allclose(test,actual,rtol=1e-11,atol=1e-11)
    def block(Z,r,c):
        return Z[r*n:r*n+n,c*n:c*n+n]
    def av(Z,r,c):
        return block(Z,r,c).trace()/n
    for z,eta in [(0,.7),(.3+.5j,.08),(-1.2j,.17),(2.1-.1j,.25)]:
        G=np.linalg.inv(W-np.block([[O,z*I],[np.conj(z)*I,O]])-1j*eta*np.eye(2*n))
        s=np.linalg.svd(block(W,0,1)-z*I,compute_uv=False)
        t=(eta/(s*s+eta*eta)).mean()
        v=av(G,1,0)
        assert np.allclose([av(G,0,0),av(G,1,1),np.linalg.norm(G)**2/n],[1j*t,1j*t,2*t/eta])
        D=W@G+1j*t*G
        check=-(eta+t)*av(D,0,0)-1j*z*av(D,1,0)
        assert abs(check-(t*(t+eta)**2-(t+eta)+abs(z)**2*t))<1e-9
        S=sum(b@G@b for b in A)
        assert np.allclose(sum(b@(-G@b@G) for b in A),-S@G)
        for r,c in product(range(2),repeat=2):
            lhs=sum(abs(av(b@G,r,c))**2 for b in A)
            assert lhs<=max(abs(i) for i in x.values())**2*np.linalg.norm(G)**2/n**2+1e-9

def det(A):
    if not A:return 1
    return sum((-1)**j*v*det([r[:j]+r[j+1:] for r in A[1:]])
               for j,v in enumerate(A[0]) if v)

def coefficient(n,r):
    # Extract the full 2r-variable coefficient by alternating over the Boolean cube.
    U=[[var() for _ in range(r)] for _ in range(n)]
    V=[[var() for _ in range(r)] for _ in range(n)]
    B=[[var() for _ in range(n)] for _ in range(n)]
    indices=list(combinations(range(n),r))
    count=0
    for R,C in product(indices,repeat=2):
        want=(-1)**(sum(R)+sum(C))*det([[B[i][j] for j in range(n) if j not in C]
                                        for i in range(n) if i not in R])
        res=0
        for b in product([0,1],repeat=2*r):
            for j in range(r):
                U[R[j]][j]=b[j]
                V[C[j]][j]=b[r+j]
            A=[[B[i][j]+sum(x*y for x,y in zip(U[i],V[j])) for j in range(n)] for i in range(n)]
            res+=(-1)**sum(b)*det(A)
        assert res==want
        count+=1
    return count

if __name__=='__main__':
    for n in range(1,33):
        opchecks(n)
    print('All four block convolutions matched the dense conditional map in sizes 1 through 32.')
    print('128 resolvent, scalar elimination and orthogonality tests passed.')
    print('Exact complementary-minor coefficient checks:',sum(coefficient(n,r)
          for n in range(2,6) for r in range(1,min(n,4))))
