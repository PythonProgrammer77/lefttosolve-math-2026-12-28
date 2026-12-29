"""Exact finite checks of BinVal ratios and the competitor comparison."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement

assert Q(49,144)<Q(15,16)**16
assert Q(16,15)/(1-Q(7,90)) < Q(7,6)
assert (Q(4,11)-Q(1,64))/(1+Q(4,11))>Q(1,4)  # e < 11/4

def transition(n,d):
    return [[(d-1)**(n-(x^y).bit_count()) for y in range(1<<n)] for x in range(1<<n)]

def scores(w):
    return [sum(b for i,b in enumerate(w) if x>>i&1) for x in range(1<<len(w))]

def binsuffix(n,d,r,K):
    u=[0]*((1<<n)-1)+[1]
    for s in range(r+1):
        for i in range(n):
            for x,v in enumerate(u):
                if x>>i&1:continue
                z=u[x|(1<<i)]
                assert s*z<=4*d*v and 6*d*v<=7*s*z
        if s<r:
            u=[sum(m*u[max(x,y)] for y,m in enumerate(row)) for x,row in enumerate(K)]
    return u

def law(w,K,t,d,modify):
    n=len(w); states=range(1<<n)
    masks=[sum(1<<i for i,b in enumerate(w) if b==v) for v in sorted(set(w))]
    hist=[tuple((x&m).bit_count() for m in masks) for x in states]
    f=scores(w)
    dest=[[max(x,y) if modify and hist[x]==hist[y] else
           (y if f[y]>=f[x] else x) for y in states] for x in states]
    a=[1]*len(states)
    out=[a[-1]]
    for s in range(1,t+1):
        b=[0]*len(states)
        for x,row in enumerate(K):
            for y,m in enumerate(row):
                b[dest[x][y]]+=m*a[x]
        a=b
        assert sum(a)==(1<<n)*d**(n*s)
        if modify:
            for x in states:
                assert all(a[x]<=a[x|(1<<i)] for i in range(n))
        out.append(a[-1])
    return out

def check(n,d,weights):
    r=d//16; K=transition(n,d)
    u=binsuffix(n,d,r,K)
    target=law([1<<i for i in range(n)],K,r+1,d,False)
    assert sum(u)==target[r]
    count=strict=0
    for w in weights:
        a=law(w,K,r+1,d,False)
        assert a==law(w,K,r+1,d,True)
        assert a[:2]==target[:2]
        flag=any(w[h]<=sum(w[:h]) for h in range(2,n))
        for s in range(2,r+2):
            assert a[s]>=target[s] and ((a[s]>target[s])==flag)
        count+=1;strict+=flag
    print(f'n={n}, p=1/{d}, through t={r+1}, tested {count} vectors, {strict} strict',flush=True)

if __name__=='__main__':
    for n in range(1,7):
        check(n,64,combinations_with_replacement(range(1,7),n))
    check(7,160,[[1]*7,[1,1,3,6,12,24,48],[1,2,4,8,16,32,63],
                 [1,2,4,8,16,32,64],[2,3,4,6,8,10,11]])
    for n,d in [(8,256),(9,128)]:
        binsuffix(n,d,d//16,transition(n,d))
        print(f'checked all BinVal time and coordinate ratios at n={n}, p=1/{d} through r={d//16}')
    print('All checks passed.')
