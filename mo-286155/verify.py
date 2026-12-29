"""Exact checks for the one-reflection example, using rational pairs for Q(sqrt(3))."""
from fractions import Fraction as Q
from pathlib import Path
import hashlib
class K:
    def __init__(self,x,y=0):
        self.x,self.y=Q(x),Q(y)
    def __add__(self,b):
        return K(self.x+b.x,self.y+b.y)
    def __neg__(self):
        return K(-self.x,-self.y)
    def __sub__(self,b):
        return self+-b
    def __mul__(self,b):
        return K(self.x*b.x+3*self.y*b.y,self.y*b.x+self.x*b.y)
    def positive(self):
        if self.y>=0:
            return self.x>0 or self.x**2<3*self.y**2
        return self.x>0 and self.x**2>3*self.y**2
    def zero(self):
        return self.x==self.y==0

def rotate(z):
    x,y=z
    c,s=K(Q(-1,2)),K(0,Q(1,2))
    return c*x-s*y,s*x+c*y

def det(a,b):
    return a[0]*b[1]-a[1]*b[0]

def check():
    lo,hi=K(-2),K(Q(8,5))
    root=K(0,1)
    assert (hi+root).positive() and (-root-lo).positive()
    assert (root-hi).positive()
    L,R=(K(1),lo),(K(1),hi)
    for _ in range(3):
        assert det(L,R).positive()
        assert det(rotate(L),R).positive()
        L,R=rotate(L),rotate(R)
    assert (L[0]-K(1)).zero() and (L[1]-lo).zero()
    print("The three open angular arcs overlap cyclically.")
    print("Joint support points are missing on one incident mirror.")
    sha=hashlib.sha256(Path("reduction.lean").read_bytes()).hexdigest()
    assert sha=="af6495c01463a25f7aa9eb40b7c24cc15cdef528ad70b530fb8927f1317c959f"
    print("Lean file",sha)

if __name__=='__main__':
    if not __debug__:raise SystemExit("Run with assertions enabled")
    check()
