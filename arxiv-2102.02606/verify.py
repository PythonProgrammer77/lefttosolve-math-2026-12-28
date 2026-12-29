"""Finite diagnostics for the mixing-time manuscript. Python 3.10+, standard library."""
from itertools import product
from collections import Counter

def descent(V, bits, x, y, h):
    # Test Lemma 1 with a smaller d as the path itself works for all d>0.
    d=1
    K=max(abs(a-b) for a,b in zip(V,V[1:]))
    c=[min(V[x]-d,max(V[y]+d,min(V[x:i+1])+h)) for i in range(x,y+1)]
    assert all(abs(V[x+i]-v)<=h+d for i,v in enumerate(c))
    assert all(u>=v for u,v in zip(c,c[1:]))
    marks=[i for i in range(x,y+1) if (2*bits[i]-1)*(V[i]-c[i-x])>=d]
    assert marks[0]==x and marks[-1]==y
    u,v=next((i,j) for i,j in zip(marks,marks[1:]) if bits[i] and not bits[j])
    state=list(bits)
    p=u
    cost=moves=0
    for q in range(u+1,v+1):
        if bits[q]:continue
        for z in range(q,p,-1):
            assert state[z-1:z+1]==[1,0]
            state[z-1:z+1]=[0,1]
            cost+=V[z]-V[z-1]
            moves+=1
            assert cost<=h+2*d+2*K
            assert sum(a!=b for a,b in zip(bits,state))<=4
        p=q
    expected=list(bits)
    expected[u],expected[v]=0,1
    assert state==expected and moves==v-u and cost<=-2*d

def paths():
    totals=Counter()
    for n in range(2,8):
        for jumps in product((-2,-1,1,2),repeat=n-1):
            V=[0]
            for a in jumps:V.append(V[-1]+a)
            H=max(b-min(V[:i+1]) for i,b in enumerate(V))
            for x in range(n):
                for y in range(x+1,n):
                    if V[x]-V[y]<2:continue
                    half=max(V[x:y+1])-V[x]<=H/2 and V[y]-min(V[x:y+1])<=H/2
                    for middle in product((0,1),repeat=y-x-1):
                        eta=(0,)*x+(1,)+middle+(0,)*(n-y)
                        descent(V,eta,x,y,H)
                        totals['full']+=1
                        if half:
                            descent(V,eta,x,y,H/2)
                            totals['half']+=1
    print('Local paths',dict(totals))

def profiles():
    count=0
    for n in range(2,8):
        states=[]
        for Q in range(-2,3):
            for eta in product((0,1),repeat=n):
                F=[Q+sum(eta[j:]) for j in range(n+1)]
                states.append(F)
                for j in range(1,n):
                    assert min(F[j-1],F[j+1]+1)==F[j]+(eta[j-1:j+1]==(1,0))
                    assert max(F[j-1]-1,F[j+1])==F[j]-(eta[j-1:j+1]==(0,1))
        for F in states:
            for G in states:
                if not all(f<=g for f,g in zip(F,G)):continue
                for j in range(1,n):
                    assert min(F[j-1],F[j+1]+1)<=min(G[j-1],G[j+1]+1)
                    assert max(F[j-1]-1,F[j+1])<=max(G[j-1]-1,G[j+1])
                    count+=1
    print('Ordered local updates, both directions',count)

def grid(N,k,L,B):
    z=N-k
    def split(a,b):
        return list(range(a,b-L+1,L))+[b]
    xs=split(0,z-L)
    xs+=split(z+L,N) if k>=2*L else [N]
    assert all(L<=b-a<=3*L for a,b in zip(xs,xs[1:]))
    J=len(xs)-1
    vertices=[(i,m) for i in range(1,J) for m in range(1,min(k,N-xs[i])+1)]
    def rank(v):
        i,m=v
        return k+N-xs[i]-2*m
    vertices.sort(key=rank,reverse=True)
    total=0
    A=4
    for flags in product((False,True),repeat=J-1):
        weights=[0]+[A+3 if flag else A-1 for flag in flags]
        S=sum(weights)
        times={}
        for i,m in vertices:
            x=xs[i]
            bulk=weights[i]>A and min(k-m,N-x-m)>=B
            u=B if bulk or x>z else 0
            v=B if bulk or x<z else 0
            s=xs[i+1]-x
            edges=((i-1,m+u),(i+1,m-s+v))
            for j,t in edges:
                assert rank((j,t))>=rank((i,m))+L-2*B
                assert t<=min(k,N-xs[j])
                assert (j,t) in times or j in (0,J) or t<=0
            times[i,m]=(A if bulk else weights[i])+max(times.get(e,0) for e in edges)
            total+=1
        # Explicit upper bound obtained before simplifying Lemma 4
        assert (max(times.values())-S)*(L-3*B)*L<=2*(A*k*L+B*S*L+B*k*A)
    return total

if __name__=='__main__':
    paths()
    profiles()
    # L=8B, using a reduced scale to explore boundary cases.
    print('Cost recurrence vertices',sum(grid(N,k,8,1) for N in range(32,69,3)
                                          for k in range(1,N//2+1)))
