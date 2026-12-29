from committee import *
from random import Random

def exhaustive(columns,k):
    D = list(map(tails,columns))
    return max((probability(D,W),W) for W in combinations(range(len(D)),k))

def three(n,types):
    return [[1]*a+[R(1,2)]*b+[0]*(n-a-b) for a,b in types]

def brute(columns,k):
    # Enumerate score vectors using direct approval-bit probabilities.
    dist = []
    for col in columns:
        D = {}
        for bits in product((0,1),repeat=len(col)):
            v = prod(p if b else 1-p for p,b in zip(col,bits))
            if v:
                D[sum(bits)] = D.get(sum(bits),0)+v
        dist.append(list(D.items()))
    sums = dict.fromkeys(combinations(range(len(dist)),k),R(0))
    for rows in product(*dist):
        score,weight = zip(*rows)
        cut = sum(sorted(score,reverse=True)[:k])
        prob = prod(weight)
        for w in sums:
            if sum(score[i] for i in w)==cut:
                sums[w] += prob
    return max(sums.values())

def tests():
    rng = Random(20261229)
    eps = R(3,4)
    elections = [(three(10,[(0,10),(1,9),(3,5),(4,2),(5,0)]),3),
                 ([[R(1,2)],[R(1,2)]],1),
                 ([[0],[0],[1]],3),
                 ([[0,0],[0,1],[0,0],[1,1]],2)]
    for denom in (2,3,5):
        for _ in range(10):
            n,m = rng.randint(1,5),rng.randint(2,7)
            elections.append(([[R(rng.randrange(denom+1),denom) for _ in range(n)]
                               for i in range(m)],rng.randint(1,m)))
    eq = direct = 0
    for i,(c,k) in enumerate(elections):
        x,W = solve(c,k,eps)
        y,V = exhaustive(c,k)
        if i==0 or len(c)*len(c[0])<=15:
            assert y == brute(c,k)
            direct += 1
        if i==0:
            assert x==R(5188063,16777216) and W==(1,2,4)
            print('Five-candidate benchmark',x,W,flush=True)
        assert len(W)==k and (1-eps)*y<=x<=y
        eq += (x==y)
    print(direct,'independent exhaustive probability checks')
    print(len(elections),'instances within guarantee,',eq,'equal to optimum')
if __name__=='__main__':
    tests()
