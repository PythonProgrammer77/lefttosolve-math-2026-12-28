"""Compare two triangular recurrences at an interior rational point."""
from fractions import Fraction as Q
from verify import numerator
from flint import fmpq, fmpq_poly


def ghost(k,m,n,u):
    # Wästlund (41), L_{ij}. Missing terms are omitted.
    t = m*n*u/k
    L = {(0,0): Q(1)}
    for i in range(1,k+1):
        b = n-k+i
        for j in range(i+1):
            x = L.get((i-1,j-1),0) + (i-j+1)*t*L.get((i,j-1),0)/b
            if j<i:
                x += L[i-1,j]/(m-j)
                x /= 1-(i-j)*t/((m-j)*b)
            L[i,j]=x
    return L[k,k]


def ratio(k,u):
    p=[Q(1)]+[Q(0)]*(k+1)
    for i in range(1,k):
        a=k-i
        for h in range(i,-1,-1):
            p[h]=a*((i-h)*(p[h]+u*p[h+1])+h*p[h-1])/(i*(a+h)-k*h*u)
    return p[0]/(1-u)**k


def check():
    points=0
    for k in range(1,11):
        for m in range(k,k+4):
            for n in range(m,k+5):
                p,b=numerator(k,m,n)
                b += [Q(i*m,k*(m-k+i)) for i in range(1,k+1)]
                for u in (Q(-1,2),Q(2,3),Q(11,17)):
                    v=fmpq_poly(p)(fmpq(u.numerator,u.denominator))
                    q=Q(int(v.p),int(v.q))/int(p[0])
                    for a in b:
                        q /= 1-u*a
                    assert q==ghost(k,m,n,u)
                    if k==n:
                        assert ratio(k,u)==q
                    points+=1
    print('rational comparisons',points)


if __name__=='__main__':
    check()
