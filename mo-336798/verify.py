"""Verify the rank certificate, local extensions, and explicit graph in graph6 format."""
from itertools import combinations, product
from operator import xor
from functools import reduce
from pathlib import Path
from hashlib import sha256
labels = (24,2,12,7,1,10,61,16,41,27,52,59,48,34)
m,d=15,6
size=1<<d
n=m*size
edges=list(combinations(range(m),2))

def L(i,j):
    return labels[(j-i)%m-1]

def dot(x,y):
    return (x&y).bit_count()%2

def rank(rows):
    pivots={}
    for row in rows:
        while row:
            bit=row & -row
            if bit not in pivots:
                pivots[bit]=row
                break
            row ^= pivots[bit]
    return len(pivots)

def twist(i,j):
    return int({i,j}=={0,1})

def adj(x,y):
    i,a=divmod(x,size)
    j,b=divmod(y,size)
    return i!=j and (dot(L(i,j),a)^dot(L(j,i),b))==twist(i,j)

def graph6():
    assert 63<=n<258048
    chars=[126]+[63+((n>>s)&63) for s in (12,6,0)]
    rows=[0]*n
    bits=0
    length=0
    for v in range(n):
        for u in range(v):
            edge=adj(u,v)
            assert edge==adj(v,u)
            if edge:
                rows[u]|=1<<v
                rows[v]|=1<<u
            bits=(bits<<1)+int(edge)
            length+=1
            if length==6:
                chars.append(bits+63)
                bits=length=0
    if length:
        chars.append((bits<<(6-length))+63)
    data=bytes(chars)+b'\n'
    file=Path('one-fibre-960.g6')
    if file.exists():
        assert data==file.read_bytes()
    else:
        file.write_bytes(data)
    print('graph6 SHA256',sha256(data).hexdigest())
    assert all(r.bit_count()==448 for r in rows)
    pairs=0
    within=set()
    for i,j in combinations(range(n),2):
        c=(rows[i]&rows[j]).bit_count()
        if i//size==j//size:
            assert c%32==0 and not adj(i,j)
            within.add(c)
        else:
            assert c==208
        pairs+=1
    print('vertices',n,'degree 448, edges',n*224,'checked pairs',pairs)
    print('common neighbor counts within parts',sorted(within),'across parts 208')

def verify():
    assert len(labels)==m-1 and rank(labels)==d
    tests=0
    for k in (1,2,3):
        for A in combinations(labels,k):
            hits=[0]*(1<<k)
            for x in range(size):
                hits[sum(dot(a,x)<<j for j,a in enumerate(A))]+=1
            assert hits==[size>>k]*(1<<k)
            tests+=len(hits)
    print('checked local systems including all right sides',tests)
    C=[S for S in combinations(labels,4) if reduce(xor,S)==0]
    counts=[sum(v in S for S in C) for v in labels]
    assert counts.count(counts[0])==1
    print('zero-sum four-set counts',counts)
    A=[(L(i,j)<<(i*d))|(L(j,i)<<(j*d)) for i,j in edges]
    print('translation rank',rank(A),'of',m*d)
    assert rank(A)==m*d
    ranks=[]
    for h in range(1,m):
        b=[twist(i,j)^twist((i+h)%m,(j+h)%m) for i,j in edges]
        ranks.append(rank([r|(u<<(m*d)) for r,u in zip(A,b)]))
    assert ranks==[m*d+1]*(m-1)
    print('augmented ranks',ranks)
    graph6()

if __name__=='__main__':
    verify()
