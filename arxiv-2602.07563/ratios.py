"""Optional diagnostic for a stronger square recurrence conjecture."""
from flint import arb_series, ctx


def check(k, N, prec):
    ctx.prec,ctx.cap=prec,N+1
    u=arb_series([0,1])
    p=[arb_series([1])]+[arb_series([0]) for _ in range(k+1)]
    for i in range(1,k):
        a=k-i
        for h in range(i,-1,-1):
            p[h]=(a*((i-h)*(p[h]+u*p[h+1])+h*p[h-1]))/(i*(a+h)-k*h*u)
        for h in range(1,i+1):
            r=p[h]/p[h-1]
            assert all(r[j]>0 for j in range(N+1))
            if (k,i,h)==(48,45,1):
                c=r.log()[3]
                print('cubic coefficient of log r',k,i,h,c.str(11),flush=True)
                assert c<0
    print('positive through degree',N,'at size',k,'bits',prec,flush=True)


if __name__=='__main__':
    for k,N in [(48,16),(64,128),(125,99),(200,64),(320,15),(450,50)]:
        check(k,N,1200 if k==125 else 620)
