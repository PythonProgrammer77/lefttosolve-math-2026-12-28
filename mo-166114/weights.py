from itertools import combinations
from collections import Counter
import sys
def read(l):
 n=ord(l[0])-63
 H=[set() for _ in range(n)]
 for p,(i,j) in enumerate((i,j) for j in range(n) for i in range(j)):
    if (ord(l[1+p//6])-63)&(32>>(p%6)):
        H[i].add(j); H[j].add(i)
 return H
def edges(H):
 return [(i,j) for i in range(len(H)) for j in sorted(H[i]) if i<j]
def getrows(H,S):
 E=edges(H)
 F={sum(1<<k for k,(i,j) in enumerate(E) if i in C and j in C) for C in S}
 T={sum(1<<k for k,(i,j) in enumerate(E) if i==a and j in C or j==a and i in C) for C in S for a in set(range(len(H)))-C}
 return F,T
def cover(F,T):
 for u,v in combinations(F,2):
    if (u|v).bit_count()<3:continue
    can=[x for x in T if not x&~(u|v)]
    for x,y in combinations(can,2):
        if not (x&y)&~(u&v):return True
 return False
def survivors(fn):
 for l in open(fn):
    *groups,g=l.split()
    H=read(g)
    for ss in groups:
        S=[{i for i in range(len(H)) if s>>i&1} for s in map(int,ss[:-1].split(','))]
        if not cover(*getrows(H,S)): yield g,H,S
def sig(H,S):return tuple(sorted(sum(i in c for c in S) for i in range(len(H))))
def deficits(H):
 F=[set(range(len(H)))-h-{i} for i,h in enumerate(H)]
 return [2*len(X)-4-sum(max(0,len(X&Y)-2) for Y in F if Y!=X) for X in F]
if __name__=='__main__':
 from reflect import run
 for fn in sys.argv[1:]:
    for g,H,S in survivors(fn):
        E=set(tuple(sorted(x^y)) for x,y in combinations(map(frozenset,S),2) if len(x^y)==2)
        print(g,len(S),''.join(map(str,deficits(H))),len(set(edges(H))-E),run(H)[0],sig(H,S),flush=True)
