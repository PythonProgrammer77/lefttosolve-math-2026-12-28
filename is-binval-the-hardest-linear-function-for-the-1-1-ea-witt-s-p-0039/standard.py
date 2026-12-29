"""Integer comparison at p=1/n via time histories (BinVal) and error counts (OneMax)."""
from collections import defaultdict
from math import comb

# Highest differing bit already imposes its decision on every lower bit.
# Choices at t times are 0 if unresolved, 1 if accepted, 2 if rejected.
def binval(n,t):
    dist={(0,)*t:1}
    for _ in range(n):
        nxt=defaultdict(int)
        for hist,mass in dist.items():
            states={((),0):mass,((),1):mass}
            for rule in hist:
                more=defaultdict(int)
                for (out,b),w in states.items():
                    more[out+(rule,),b]+=(n-1)*w
                    decided=rule or (1+b)
                    more[out+(decided,), b^(decided==1)]+=w
                states=more
            for (out,b),w in states.items():
                if b:nxt[out]+=w
        dist=nxt
    return sum(dist.values())

def onemax(n,t):
    count=[comb(n,i) for i in range(n+1)]
    K=[[0]*(n+1) for i in range(n+1)]
    for i in range(n+1):
        for gain in range(i+1):
            for loss in range(n-i+1):
                K[i][min(i,i-gain+loss)]+=comb(i,gain)*comb(n-i,loss)*(n-1)**(n-gain-loss)
        assert sum(K[i])==n**n
    for _ in range(t):
        count=[sum(x*y for x,y in zip(count,col)) for col in zip(*K)]
    return count[0]

if __name__=='__main__':
    for n in (16,32,48,64,80):
        t=n//16+1
        a,b=binval(n,t),onemax(n,t)
        assert 0<a<b<=(1<<n)*n**(n*t)
        print(f'n={n} p=1/{n} t={t} success ratio OneMax/BinVal {b/a:.12f}',flush=True)
