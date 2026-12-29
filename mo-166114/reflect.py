from itertools import combinations
def run(H):
 F=[set(range(len(H)))-h-{i} for i,h in enumerate(H)]
 best=(100,None)
 for I in combinations(range(len(H)),4):
    if any(H[i].intersection(I) for i in I):continue
    X=set(I);rows=[]
    while len(X)<len(H):
        opts=[]
        for v,B in enumerate(F):
            if v in X:continue
            for a in X:
                A=sorted(B & X & F[a])
                if len(A)>=3:opts.append((0,v,a,A[:3]))
            if len(X&B)>=4:opts.append((1,v,None,sorted(X&B)[:4]))
        if not opts:break
        r,v,a,A=min(opts)
        rows.append((v,a,A)); X.add(v)
    sc=(len(H)-len(X))*10+sum(a is None for v,a,A in rows)
    if sc<best[0]:best=(sc,(I,rows,set(range(len(H)))-X))
 return best
