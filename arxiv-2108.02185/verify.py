"""Exact finite checks on the pinned pieces and forest identity. Python 3.10+."""
from fractions import Fraction as Q
from random import Random
from math import exp, log

def pivot_columns(rows):
    # A nonzero maximal minor modulo a prime certifies its nonvanishing over Q.
    prime=1000000007
    cols=len(rows[0])
    a=[list(x) for x in rows]
    r=0
    for j in range(cols):
        for i in range(r,len(a)):
            if a[i][j]%prime:break
        else:continue
        a[r],a[i]=a[i],a[r]
        c=pow(a[r][j],-1,prime)
        a[r]=[v*c%prime for v in a[r]]
        for i,row in enumerate(a):
            if i!=r and row[j]:
                a[i]=[(x-row[j]*y)%prime for x,y in zip(row,a[r])]
        r+=1
    return r,a

rng=Random(210802185)
def test_piece(d,n,edges,high):
    degree=[0]*n
    pairs=list(edges)
    for i,j in edges:
        degree[i]+=1
        degree[j]+=1
    num=n
    for i in range(n):
        count=d+1+(i==high)-degree[i]
        if count<0:return 0
        for _ in range(count):
            pairs.append((i,num))
            num+=1
    coords=[[rng.randrange(-1000000,1000000) for _ in range(d)] for _ in range(num)]
    a=[]
    for i,j in pairs:
        row=[0]*(n*d)
        for k in range(d):
            delta=coords[i][k]-coords[j][k]
            row[i*d+k]=delta
            if j<n:row[j*d+k]=-delta
        a.append(row)
    assert len(a)==n*d+(high is not None)
    if high is None:
        assert pivot_columns(a)[0]==n*d
        return 1
    # It suffices to invert the square matrix dropping each row one at a time.
    for j in range(len(a)):
        assert pivot_columns(a[:j]+a[j+1:])[0]==n*d,(d,n,edges,high,j)
    return len(a)

def unicyclic(n):
    # A cycle followed by rooted trees, in any topological labeling.
    def attach(m,edges):
        if m==n:
            yield edges
            return
        for p in range(m):
            yield from attach(m+1,edges+[(p,m)])
    for k in range(3,n+1):
        for e in attach(k,[(i,(i+1)%k) for i in range(k)]):
            yield e,k

for d in [2,3,4,5]:
    graphs=tests=0
    for n in range(3,7):
        for e,k in unicyclic(n):
            for v in [None,*range(k)]:
                t=test_piece(d,n,e,v)
                graphs+=int(t>0)
                tests+=t
    print(f"d={d}: {graphs} pieces, {tests} certified full-rank pinned matrices")

count=0
for d in range(2,41):
    for den in range(2,32):
        for num in range(1,den):
            w=Q(num,den)
            u=w**d
            q=(1-w)/(1-u)
            assert 0<q<1 and d*q>1 and 1-q+q*u==w
            # E[1/size] from the integrated progeny formula.
            integral=u*w-(d+1)*q*u*u/2
            forest=1-(d+1)*q/2
            assert integral>forest
            assert 2*(integral-forest)==(d+1)*(1-w)*(1+u)-2*(1-w**(d+1))
            count+=1
print(count,"exact strict forest inequalities")
# Numerical illustration only. The limit in (15) uses the larger root.
a=1.
for _ in range(200):
    a=1-exp(-4*a)*(1+4*a)
rho=16*a*exp(-4*a)
assert 0<rho<1 and abs(1-exp(-4*a)*(1+4*a)-a)<1e-13
prob=exp((log(1-rho)+rho+rho*rho/2)/2)
print(f"c=4 d=2: a_plus={a:.10f} rho={rho:.10f}, limiting core mismatch={1-prob:.10f}")
