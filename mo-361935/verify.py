"""Check finite examples of the cut obstruction using integer arithmetic."""
from itertools import product
def check(s,f):
    R=s+2
    H=R+s
    h=f(R+1)
    X=range(-H,R+1)
    Y=range(-H,H+1)
    B={(R,y) for y in Y}|{(x,H) for x in X if not -h<x<0}
    T=B|{(R-1,0)}
    def slack(a,b,c,d,marks):
        return (b-a+1)+(d-c+1)-sum(a<=x<=b and c<=y<=d for x,y in marks)
    def depth(a,b,c,d,x,y):
        return max(0,min(x-a+1,b-x+1,y-c+1,d-y+1))
    count=0
    for a,b,c,d in product(X,X,Y,Y):
        if a>b or c>d:continue
        for t in [0,1]:
            assert slack(a,b,c,d,B)>=f(depth(a,b,c,d,0,t))
        count+=1
    moves=0
    for x,y in product(range(-s,s+1),repeat=2):
        if (x,y)==(0,0):continue
        assert (x,y) not in T
        rect=(0 if x>=0 else -H,R,-H,H)
        assert slack(*rect,T)<f(depth(*rect,x,y))
        moves+=1
    return len(B),count,moves
for s in range(1,5):
    for label,f in [('turns',lambda d:(d+s-1)//s),('constant',lambda d:int(d>0)),('distance',lambda d:d)]:
        print(s,label,check(s,f))
