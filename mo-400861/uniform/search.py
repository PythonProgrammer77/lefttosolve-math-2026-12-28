from math import comb,factorial
import numpy as np
from scipy.optimize import linprog
def pure(a,b):return a/comb(a+b-1,b)
def grid(k,n=50,h=10):
 y,f=np.meshgrid(np.linspace(0,1,n+1),np.linspace(0,1,h+1))
 y=y.ravel();f=f.ravel()
 top=1-2*sum((-1)**i*comb(k,i)*np.maximum(0,k*(1-y)/2-i)**k for i in range((k+1)//2))/factorial(k)
 x=y+f*(top-y)
 return x,y
def sym(k,a,b,x,y):
 if k>min(a,b):return 0*x
 i=a-k;j=b-k
 return (comb(a,k)*comb(b,k)*2**(-a-b)/4)*sum((1+u)**i*(1-v)**j for u,v in [(x,y),(y,x),(-x,-y),(-y,-x)])
from scipy.optimize import minimize
import json
def solve(n,extra,cap,eps):
 pairs=[(i,j) for i in range(2,n+1) for j in range(i,n+1+extra,2)]
 c=np.asarray([1-pure(i,j) for i,j in pairs])
 def mat(k,x,y):
  return np.asarray([sym(k,i,j,x,y) for i,j in pairs]).T,(k-n/2)*sym(k,n,n,x,y)
 def dom(k,y,t):
  top=1-2*sum((-1)**i*comb(k,i)*np.maximum(0,k*(1-y)/2-i)**k for i in range((k+1)//2))/factorial(k)
  return y+t*(top-y),y
 areas=[]
 for k in range(2,n+1):
  areas.append(mat(k,*grid(k,80,6)))
 for step in range(20):
  A=np.vstack([u for u,v in areas]);b=np.hstack([v for u,v in areas])
  res=linprog(-c,A,b-eps,bounds=(-cap,cap),options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
  if not res.success:print(res.message);return
  gap=-res.fun+(1-n/2)*pure(n,n)
  print(n,step,'gap',gap,flush=True)
  if gap<=0:return
  json.dump([[i,j,round(v*10**10)] for (i,j),v in zip(pairs,res.x)],open(f'dual{n}.json','w'))
  done=True
  for k in range(2,n+1):
   def obj(s):
    u,v=mat(k,*dom(k,*s));return v-u@res.x
   xx,tt=np.meshgrid(np.linspace(0,1,601),np.linspace(0,1,21))
   vals=obj([xx.ravel(),tt.ravel()]).reshape(xx.shape)
   from scipy.ndimage import minimum_filter
   loc=np.where((vals==minimum_filter(vals,size=3))&(vals<eps*.9))
   if not len(loc[0]): continue
   done=False
   for y,t in list(zip(xx[loc],tt[loc]))[:30]:
    r=minimize(obj,[y,t],bounds=[(0,1)]*2,method='L-BFGS-B',tol=1e-12)
    areas.append(mat(k,*dom(k,*r.x)))
  if done:break
if __name__=='__main__':
 solve(7,2,12,.00001)
 solve(8,10,500,.000002)
