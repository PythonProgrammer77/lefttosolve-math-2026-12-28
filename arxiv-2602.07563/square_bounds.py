"""Both square bounds and strict log-convexity for all orders."""
from verify import *


def logarithmic_derivative(poly, T):
    """Return P'/P modulo z^T and the full Graeffe transform of order T."""
    d = poly.degree()
    if d == 0:
        return A([]), A([1])
    ctx.prec = 4*d + 180
    v = A(poly) * (1 / arb(poly[0]))
    r = v.derivative()
    B = 1
    while B < T:
        ctx.prec = min(ctx.prec, 180 + (10*d)//max(1, 1 << (2*(B.bit_length()-1)//3)))
        c = v.coeffs()
        even, odd = A(c[::2]), A(c[1::2])
        z = A([c[j]*(-1)**j for j in range(min(len(c), T//B))])
        # Multiply r by v(-u^B), split into residue classes modulo B.
        values = r.coeffs()
        q = [arb(0)]*T
        for h in range(min(B, len(values))):
            row = (A(values[h::B])*z).truncate(T//B).coeffs()
            q[h:h+len(row)*B:B] = row
        r = A(q)
        v = even*even - (odd*odd).left_shift(1)
        assert v.degree() == d
        B *= 2
    return r, v


def tail(v, T):
    s, prod = arb(0), arb(1)
    for i in range(1, v.degree()+1):
        prod *= 128*T*T*i*i
        s += prod*abs(v[i])
    assert s < 1
    return s.str(6)


def run(k):
    P, scales = numerator(k,k,k)
    T = 1 << (42*k*k).bit_length()
    D = Z([1])
    for x in scales:
        if x < 1:
            D *= Z([x.denominator, -x.numerator])
    p,v = logarithmic_derivative(P,T)
    q,w = logarithmic_derivative(D,T)
    ctx.prec = 120
    x, y = tail(v,T), tail(w,T)
    c = p-q
    b = [None] + [2*k-1+c[i] for i in range(T)]
    for i in range(1,T+1):
        assert b[i]>k and b[i]<2*k, (k,i,b[i])
        if 1<i<T:
            assert i*i*b[i-1]*b[i+1] > (i*i-1)*b[i]**2, (k,i,b[i])
    lower = arb(2*k-1) - 1/arb(16*(T+1)**2)
    assert T*T*b[T-1]*lower > (T*T-1)*b[T]**2
    return k,T,x,y


if __name__ == '__main__':
    from multiprocessing import Pool
    with Pool(3) as workers:
        for row in workers.imap(run,range(2,33)):
            print(*row,flush=True)
