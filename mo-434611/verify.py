"""Finite checks of the two test-space formulas. Requires numpy.
Use integers in units of 1/7200. Only metric, stage and short-edge
properties are checked on truncations. The limit proof is in paper.md.
"""
import numpy as np
from itertools import combinations
from collections import Counter

U = 7200
r = 92 * U // 100
a = U - r
h = U // 100
L = r // 2
k = 6
counts = Counter()


def construct(groups, stage, centers):
    # Vertex tuple = block, role, level, target, depth from center
    v = []
    edges = []
    for i, block in enumerate(groups):
        g = len(v)
        if stage == 2 or centers:
            v.append((i, "center", 0, block[0], 0))
        if stage == 2:
            edges.append((g, len(v)))
            v.append((i, "extra", 0, block[0], h))
        if not centers:
            v.extend([(i, "anchor", 0, block[0], 0)] * 2)
        for level in range(1, 4):
            for y in block:
                if stage == 1:
                    v.append((i, "layer", level, y, 0))
                else:
                    b = a - a // (4 * level)
                    assert (L - b) % k == 0
                    prev = g
                    for j in range(1, k+1):
                        edges.append((prev, len(v)))
                        prev = len(v)
                        v.append((i, "step", level, y, j * ((L-b)//k)))
                    edges.append((prev, len(v)))
                    v.append((i, "endpoint", level, y, L))

    def dist(x, z):
        i, s, m, y, u = x
        j, t, n, w, v = z
        if i != j:
            if s == t == "center" and centers:
                return (2*U + U//4) if stage == 1 else U+r+h//2
            return 2*U if stage == 1 else U+r
        if "anchor" in (s,t):
            return U if stage == 1 else r
        if stage == 1:
            if m == n and m:
                return U-U//(4*m)
            return U//2
        return abs(u-v) if m == n and y == w and m else u+v

    d = np.zeros((len(v), len(v)), dtype=np.int32)
    for i,j in combinations(range(len(v)),2):
        d[i,j] = d[j,i] = dist(v[i], v[j])
    assert (d + np.eye(len(v)) > 0).all()
    for j in range(len(v)):
        assert (d <= d[:,j,None] + d[None,j,:]).all()
    for u,w in edges:
        assert d[u,w] < a
    if stage == 2 and centers:
        roots = [j for j,z in enumerate(v) if z[1] == "center"]
        assert all(d[u,w] > U+r for u,w in combinations(roots,2))
    images = []
    for level in (1,2,3):
        image = np.array([y if n == level and role in ("layer","endpoint")
                          else groups[i][0] for i,role,n,y,_ in v])
        images.append(image)
    counts["metric tables"] += 1
    counts["ordered triangle checks"] += len(v)**3
    return d, images


cache = {}
def check(G, groups, stage, centers):
    sizes = tuple(map(len,groups))
    key = (sizes, stage, centers)
    perm = np.array(sum(groups, []))
    assert sorted(perm) == list(range(len(G)))
    if key not in cache:
        ends = np.cumsum((0,)+sizes)
        regular = [list(range(i,j)) for i,j in zip(ends, ends[1:])]
        cache[key] = construct(regular, stage, centers)
    d, images = cache[key]
    for n, image in enumerate(images,1):
        mapped = perm[image]
        assert set(mapped) == set(perm)
        bound = U+U//(4*n) if stage == 1 else r+a//(4*n)
        assert abs(G[mapped[:,None],mapped[None,:]] - d).max() <= bound
        counts["stage maps"] += 1
        counts["ordered pair checks"] += len(mapped)**2


for size in range(1,6):
    pairs = list(combinations(range(size),2))
    for mask in range(1 << len(pairs)):
        G = np.zeros((size,size),dtype=np.int32)
        for j,(x,y) in enumerate(pairs):
            G[x,y]=G[y,x]= U if (mask>>j)&1 else 2*U
        counts["graphs"] += 1
        groups = []
        for x in range(size):
            b = next((b for b in groups if G[b[0],x] == U), None)
            if b is None:
                groups.append([x])
            else:
                b.append(x)
        for centers in (True,False):
            check(G, groups, 1, centers)
        if all(G[x,y]==U for b in groups for x,y in combinations(b,2)):
            check(G, groups, 2, True)
            check(G, groups, 2, False)
            counts["greedy clique partitions"] += 1
        else:
            check(G, [[j] for j in range(size)], 2, False)

# Test a metric reaching well above diameter 2 and with a nonunit group.
G = np.array([[0,100,100,210,199],[100,0,180,282,221],
              [100,180,0,215,194],[210,282,215,0,100],
              [199,221,194,100,0]], dtype=np.int32)*(U//100)
for j in range(5):
    assert (G <= G[:,j,None]+G[None,j,:]).all()
for stage in (1,2):
    for centers in (True,False):
        check(G,[[0,1,2],[3,4]],stage,centers)
print("All labeled graphs on one to five vertices, plus a five-point metric of diameter 2.82")
for key,value in sorted(counts.items()):
    print(key, value)
print("Finite checks passed")
