"""Exact auxiliary calculations for the angular and frame formulas.
Only the Python standard library is used. See paper.md for the proofs.
"""
from fractions import Fraction as Q
from itertools import product
from random import Random

def complete(nodes, degree):
    if degree < 0:
        return 0
    a = [1]+[0]*degree
    for z in nodes:
        for j in range(1, degree+1):
            a[j] += z*a[j-1]
    return a[degree]


def divided():
    count = 0
    nodes = [Q(j,j+1) for j in range(1,13)]
    for power in range(-35,36):
        table = [z**power for z in nodes]
        for k in range(10):
            for i,value in enumerate(table):
                block = nodes[i:i+k+1]
                if power < 0:
                    want = (-1)**k * complete([1/z for z in block], -power-1)
                    for z in block:
                        want /= z
                else:
                    want = complete(block, power-k)
                assert value == want
                count += 1
            table = [(b-a)/(nodes[i+k+1]-nodes[i])
                     for i,(a,b) in enumerate(zip(table,table[1:]))]
    print(count, "Laurent divided differences agree")


def add(*vs):
    return tuple(map(sum, zip(*vs)))


def scale(c,v):
    return tuple(c*x for x in v)


def dot(v,w):
    return sum(x*y for x,y in zip(v,w))


def diff(v, dv, w, dw):
    # coordinate vector fields and their Jacobians with component rows
    return tuple(dot(row_w,v)-dot(row_v,w) for row_v,row_w in zip(dv,dw))


def circle(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def frames():
    rng = Random(118672)
    def sample():
        return Q(rng.randrange(-12,13),rng.randrange(1,10))
    count = 0
    for r,s in product(range(1,31),range(-18,19)):
        # Colatitude x and direction angle y parameterized by tan(x/2), tan(y/2).
        cx,sx = circle(Q(r,9))
        c,d = circle(Q(s,7))
        cot = cx/sx
        X=(c,d/sx,-d*cot)
        H=(-d,c/sx,-c*cot)
        V=(0,0,1)
        DX=((0,0,-d),(-d*cot/sx,0,c/sx),(d/sx**2,0,-c*cot))
        DH=((0,0,-c),(-c*cot/sx,0,-d/sx),(c/sx**2,0,d*cot))
        assert diff(X,DX,H,DH)==V
        q,a=sample(),sample()
        dq,da=tuple(sample() for _ in V),tuple(sample() for _ in V)
        Z,W=add(X,scale(q,V)),add(H,scale(a,V))
        DZ=DX[:2]+(add(DX[2],dq),)
        DW=DH[:2]+(add(DH[2],da),)
        B = 1+dot(Z,da)-dot(H,dq)+q*q-a*dq[2]+a*a
        assert diff(Z,DZ,W,DW)==add(scale(B,V),scale(-q,Z),scale(-a,W))
        # Alternative multiplier expansion, with arbitrary jet along Z.
        b,c2,vv = sample(),sample(),sample()
        # b = Z(rho)/rho, c2 = Z^2(rho)/rho, vv = Z(Vq)
        a = dq[2]+b
        Za = vv+c2-b*b
        B = 1+Za-dot(H,dq)+q*q-a*dq[2]+a*a
        assert B == 1+vv-dot(H,dq)+q*q+c2+dq[2]*b
        count += 1
    print(count, "rational round-sphere frame and multiplier tests agree")


if __name__ == "__main__":
    divided()
    frames()
