"""Reference EPTAS for independent approvals. Uses only the Python standard library.
Pass a sequence of columns, each listing a candidate's voter probabilities.
The exponential dependence on accuracy makes this a proof implementation.
"""
from fractions import Fraction as R
from functools import lru_cache
from itertools import combinations, product
from math import ceil, prod


def tails(probabilities):
    f = [R(1)]
    for p in map(R, probabilities):
        assert 0 <= p <= 1
        f = [a*(1-p)+b*p for a,b in zip(f+[0],[0]+f)]
    h = [R(0)]
    for x in f:
        h.append(h[-1]+x)
    return tuple(1-x for x in h[:-1]), tuple(h[1:])


def probability(data, committee):
    n = len(data[0][0])-1
    chosen = set(committee)
    G = [prod((S[t] for i,(S,F) in enumerate(data) if i in chosen), start=R(1))
         for t in range(n+1)]+[R(0)]
    H = [prod((F[t] for i,(S,F) in enumerate(data) if i not in chosen), start=R(1))
         for t in range(n+1)]
    return sum((G[t]-G[t+1])*H[t] for t in range(n+1))


def log_floor(r):
    a,b = r.numerator,r.denominator
    assert a >= b > 0
    h = a.bit_length()-b.bit_length()
    return h-int(a < (b << h))


def mesh(length, K):
    d = 0
    yield d
    while d < length:
        d = min(length, d+max(1,d//K))
        yield d


def guesses(n,K):
    for l in range(n+1):
        for r in range(l,n+1):
            # Keeping extra knots only decreases interpolation error.
            if r-l+1 <= 4*K+5:
                yield tuple(range(l,r+1))
                continue
            for p in range(l,r+1):
                fixed = {l,p,r}
                opts = ({l+d for d in mesh(p-l,K)} |
                        {r-d for d in mesh(r-p,K)})-fixed
                cap = min(len(opts),4*K+5-len(fixed))
                for extra in combinations(sorted(opts),cap):
                    yield tuple(sorted(fixed.union(extra)))


def solve(columns,k,epsilon=R(1,2)):
    data = [tails(row) for row in columns]
    m,n = len(data),len(columns[0])
    assert 1 <= k <= m and n and 0 < epsilon < 1
    assert all(len(c)==n for c in columns)
    eta = R(epsilon)/16
    L = (ceil(1/eta)-1).bit_length()
    K = ceil((L+1)/eta)
    Q = ceil(m/eta)
    h = max(1,(m-1).bit_length())
    J = ceil(4*h*(L+1)/eta)
    rho = R(J+1,J)

    # Find the geometric bucket by exact binary search.
    @lru_cache(None)
    def bucket(z):
        if z==0:
            return -1
        # By Bernoulli's inequality (1+1/J)^J >= 2.
        left,right = 0,J*z.bit_length()
        while left+1<right:
            s = (left+right)//2
            if rho**s <= z:
                left = s
            else:
                right = s
        return left

    @lru_cache(None)
    def loss(p):
        return log_floor((1/p)**Q)

    @lru_cache(None)
    def curvature(a,b,c,u,v):
        ratio = b**(u+v)/(a**v*c**u)
        return log_floor(ratio**Q)//(u+v)

    def leaf(i,knots):
        a,b = knots[0],knots[-1]
        for side in (0,1):
            f = data[i][side]
            if not (f[a] and f[b]):
                continue
            ends = [0]*4
            ends[side*2:side*2+2] = loss(f[a]),loss(f[b])
            inner = [0]*(2*len(knots[1:-1]))
            for j,t in enumerate(knots[1:-1]):
                inner[2*j+side] = curvature(f[a],f[t],f[b],t-a,b-t)
            yield ((1-side,*ends,*inner), (i,) if side==0 else ())

    def records(a,b,knots):
        if b-a==1:
            return list(leaf(a,knots))
        split = (a+b)//2
        result = {}
        for (u,x),(v,y) in product(records(a,split,knots),records(split,b,knots)):
            if u[0]+v[0]>k:
                continue
            w = tuple(i+j for i,j in zip(u,v))
            key = w[:5]+tuple(map(bucket,w[5:]))
            result.setdefault(key,(w,x+y))
        return list(result.values())

    best = (R(-1),())
    seen = set()
    for knots in guesses(n,K):
        for u,x in records(0,m,knots):
            if u[0]==k and x not in seen:
                seen.add(x)
                best = max(best,(probability(data,x),x))
    assert best[0] > 0
    return best
