"""Certify the symmetric LP examples with exact primal and dual checks."""
from fractions import Fraction as F
from math import comb
from itertools import combinations_with_replacement, product
from scipy.optimize import linprog

def pattern_sizes(t):
    # Keep inclusion-minimal patterns (at least two blocks required).
    for r in range(2, max(t,2)+1):
        for y in combinations_with_replacement(range(1,t+1),r):
            if sum(y)>=t and (r==2 or sum(y)-y[0]<t):
                yield tuple(y.count(i) for i in range(1,t+1))

def lp(t,p):
    cap=[comb(t,i)*p**i*(1-p)**(t-i)/2 for i in range(1,t+1)]
    patterns=list(pattern_sizes(t))
    rows=list(zip(*patterns))
    sol=linprog([-1.]*len(patterns), A_ub=rows,b_ub=list(map(float,cap)),
                options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
    assert sol.success
    y=[F(-float(v)).limit_denominator(10000) for v in sol.ineqlin.marginals]
    # Recover the active primal variables by exact elimination using slack columns.
    cols=[a for a,v in zip(patterns,sol.x) if v>1e-12]
    m=len(cols)
    for i,v in enumerate(sol.slack):
        if v>1e-12:
            cols.append(tuple(int(j==i) for j in range(t)))
    mat=[list(map(F,r))+[c] for r,c in zip(zip(*cols),cap)]
    for j in range(len(cols)):
        h=next(i for i in range(j,t) if mat[i][j])
        mat[j],mat[h]=mat[h],mat[j]
        mat[j]=[v/mat[j][j] for v in mat[j]]
        for i in range(t):
            if i!=j:
                mat[i]=[x-mat[i][j]*z for x,z in zip(mat[i],mat[j])]
    x=[r[-1] for r in mat[:m]]
    dot=lambda a,b:sum(v*w for v,w in zip(a,b))
    assert min(x+y)>=0
    assert all(dot(row,x)<=c for row,c in zip(zip(*cols[:m]),cap))
    assert all(dot(a,y)>=1 for a in patterns)
    assert dot(cap,y)==sum(x)<p/2
    assert sum(x)<=F(1,4)
    return sum(x)

def triples(p):
    q=1-p
    a,b,c=p**3,p*p*q,p*q*(1-2*p)
    assert min(a,b,c)>=0 and a+3*b+c==p
    assert b+c==p*q*q and b==p*p*q and a==p**3

for d in range(3,101):
    for a in range(1,(d+1)//2):
        triples(F(a,d))
print("Three-target identities verified through denominator 100.")
for p in [F(1,3),F(2,5),F(12,25),F(1,2),F(3,5)]:
    vals=[lp(t,p) for t in range(1,11)]
    print("p =",p,"  symmetric optima for l = 1,...,10")
    print(*(str(v) for v in vals))
    print(*(f"{float(v):.8f}" for v in vals))
print("All 50 primal and dual certificates checked over the rationals.")
