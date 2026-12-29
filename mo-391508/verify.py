"""Numerical checks for the paper. Python 3 with NumPy and SciPy.

Builds actual spherical triangulations using the patch construction.
The finite examples use user-chosen patch sizes, not asymptotic constants.
"""
import argparse
from itertools import product
import numpy as np
from scipy.spatial import Delaunay

def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)

def area2(x):
    a,b,c=x
    return (b[0]-a[0])*(c[1]-a[1])-(c[0]-a[0])*(b[1]-a[1])

def octants(k):
    # Shared patch corners are exact integer keys before normalization.
    for s in product((-1,1),repeat=3):
        def key(i,j):
            return s[0]*i,s[1]*j,s[2]*(k-i-j)
        for i in range(k):
            for j in range(k-i):
                yield key(i,j),key(i+1,j),key(i,j+1)
                if i+j+1<k:
                    yield key(i+1,j+1),key(i,j+1),key(i+1,j)

def charts(k):
    keys={}
    patches=[]
    total=0.
    for tri in octants(k):
        idx=[keys.setdefault(v,len(keys)) for v in tri]
        P=unit(np.array(tri,float))
        z=unit(P.sum(axis=0))
        x=unit(np.cross(z,P[0]))
        B=np.array([x,np.cross(z,x)])
        T=(P@B.T)/(P@z[:,None])
        if area2(T)<0:
            T=T[[0,2,1]]
            idx[1],idx[2]=idx[2],idx[1]
        total+=area2(T)/2
        patches.append((idx,T,B,z))
    return list(unit(np.array(list(keys),float))),patches,total

def lattice(T,d):
    # Every retained point has a full disk of radius d/sqrt(3)
    # inside the patch. This slightly stronger erosion suffices.
    k=int(np.ceil(3*np.max(abs(T))/d))+3
    u,v=np.mgrid[-k:k+1,-k:k+1].reshape(2,-1)+np.array([[.371],[.174]])
    pts=d*np.stack([u+v/2,np.sqrt(3)*v/2],axis=1)
    for a,b in zip(T,np.roll(T,-1,axis=0)):
        t=unit(b-a)
        pts=pts[(pts-a)@np.array([-t[1],t[0]])>d/np.sqrt(3)]
    return pts

def build(n,k):
    V,patches,A=charts(k)
    goal=n//2+2
    assert n%2==0 and goal>=len(V)
    d=np.sqrt(4*A/(np.sqrt(3)*n))
    F=[]
    for idx,T,B,z in patches:
        pts=lattice(T,d)[:goal-len(V)]
        patchids=np.array(idx+list(range(len(V),len(V)+len(pts))))
        V.extend(unit(pts@B+z))
        F.extend(patchids[Delaunay(np.vstack([T,pts])).simplices])
    # Insert one point per face until V reaches the required size.
    # Starting with the largest faces avoids very small triangles.
    while len(V)<goal:
        P=np.array(V)[np.array(F)]
        order=np.argsort(-np.abs(np.linalg.det(P)))
        count=min(len(F),goal-len(V))
        extra=[]
        for i in order[:count]:
            a,b,c=F[i]
            m=len(V)
            V.append(unit(P[i].sum(axis=0)))
            F[i]=[a,b,m]
            extra.extend([[b,c,m],[c,a,m]])
        F.extend(extra)
    return np.asarray(V),np.asarray(F),d

def check(n,k,t,save):
    V,F,d=build(n,k)
    assert len(F)==n and len(V)==n//2+2
    assert len(np.unique(F))==len(V)
    P=V[F]
    det=np.linalg.det(P)
    assert np.min(det)>0
    cosines=np.sum(P*np.roll(P,1,axis=1),axis=(1,2))
    areas=2*np.arctan2(det,1+cosines)
    assert abs(areas.sum()-4*np.pi)<1.e-9
    directed=np.vstack([F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]])
    edges=directed[directed[:,0]<directed[:,1]]
    assert len(edges)==3*n//2
    assert len(np.unique(edges,axis=0))==len(edges)
    assert len(np.unique(directed,axis=0))==3*n
    assert len(np.unique(np.sort(directed,axis=1),axis=0))==len(edges)
    a,b=V[edges[:,0]],V[edges[:,1]]
    lengths=2*np.arcsin(np.linalg.norm(a-b,axis=1)/2)
    c=np.cos((np.pi+4*np.pi/n)/3)
    h=np.arccos(c/(1-c))
    m=np.sum(np.abs(lengths/h-1)>t)
    print(f'{n} faces, {8*k*k} patches, t={t:.6f}, d/h={d/h:.6f}, '
          f'{m} outliers, m/sqrt(n/t)={m/np.sqrt(n/t):.6f}',flush=True)
    if save:
        np.savez_compressed(save,vertices=V,faces=F)

def curvature():
    for q in [.1,.05,.025,.0125]:
        v=q*np.array([[1.,0.],[0.,1.],[1.,1.]])
        r=np.linalg.norm(v,axis=1)
        x=np.column_stack([v*(np.sin(r)/r)[:,None],np.cos(r)])
        distances=2*np.arcsin(np.linalg.norm(x[:,None,:]-x[None,:,:],axis=2)/2)
        G=(r[:,None]**2+r[None,:]**2-distances**2)/2
        ratio=np.linalg.det(G)/q**8
        assert abs(ratio+1/3)<q*q
        print(f'q={q:.4f}, det(G)/q^8={ratio:.9f}')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int)
    ap.add_argument('--k',type=int,default=4)
    ap.add_argument('--t',type=float,default=.08)
    ap.add_argument('--save')
    a=ap.parse_args()
    curvature()
    if a.n:
        check(a.n,a.k,a.t,a.save)
    else:
        for n,k in [(4000,4),(16000,4),(64000,4),(64000,6),(128000,8)]:
            check(n,k,.08 if k==4 else .04,None)
