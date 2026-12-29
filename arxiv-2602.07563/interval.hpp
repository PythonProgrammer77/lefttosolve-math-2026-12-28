// Each elementary operation on finite doubles rounded out by one neighbour.
#include <cstdint>
#include <bit>
double succ(double a){
    assert(isfinite(a));
    if(a==0)return numeric_limits<double>::denorm_min();
    auto u=bit_cast<uint64_t>(a);
    return bit_cast<double>(a>0?u+1:u-1);
}
double pred(double a){return -succ(-a);}
struct I {
    double l,h;
    I(double x=0):l(x),h(x){}
    I(double a,double b):l(a),h(b){}
};
I operator+(I x,I y){return {pred(x.l+y.l),succ(x.h+y.h)};}
I operator-(I x,I y){return {pred(x.l-y.h),succ(x.h-y.l)};}
I operator*(I x,I y){
    double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
    return {pred(min({a,b,c,d})),succ(max({a,b,c,d}))};
}
I operator/(I x,I y){
    assert(y.l>0);
    return x*I(pred(1/y.h),succ(1/y.l));
}
struct C{
    I a,b;
    C(Z z):a(z.a),b(z.b){}
    C(I x,I y=0):a(x),b(y){}
};
C operator+(C x,C y){return {x.a+y.a,x.b+y.b};}
C operator-(C x,C y){return {x.a-y.a,x.b-y.b};}
C operator*(I t,C z){return {t*z.a,t*z.b};}
C operator*(C x,C y){return {x.a*y.a-x.b*y.b,x.a*y.b+x.b*y.a};}
I norm2(C z){
    I v=z.a*z.a+z.b*z.b;
    return {max(0.,pred(sqrt(max(0.,v.l)))),succ(sqrt(max(0.,v.h)))};
}

// Prove one box, independent of the heuristic that selects its dimensions.
// q is an arbitrary dyadic approximation. Its residual is evaluated anew.
bool certify(Box w,int sign){
    I x=w.c[0],y=w.c[1],t=w.c[2],hx=w.r[0],hy=w.r[1],hu=I(2)*I(w.r[2]);
    C u(I(sign)*(I(1)-t*t)/(I(1)+t*t),I(2)*t/(I(1)+t*t));
    Z a[65]={};a[0]={1,0};
    I e[65];
    for(int j=1;j<=k;++j){
        I H=I(k)-I(k-j)*x,h=I(k-j)*hx;
        C A=C(H)-I(j)*u;
        I L=norm2(A)+h+I(j)*hu;
        for(int d=1;d<=j;++d){
            I v=I(d)/I(k),b=I(j-d+1)/I(k),s=I(1)-v*y,B=b*y*H;
            C D=C(H*s)-I(j-d)*u;
            I dm=norm2(D)-s*h-(H+h)*v*hy-I(j-d)*hu;
            if(dm.l<=0)return false;
            C l(a[d]),f(a[d-1]);
            Z q0=(Z{A.a.l,A.b.l}*a[d]+B.l*a[d-1])/Z{D.a.l,D.b.l};
            C q(q0);
            I residual=norm2(A*l+B*f-D*q);
            I ex=h*norm2(l+b*y*f-s*q);
            I ey=hy*(H+h)*norm2(b*f+v*q);
            I et=hu*norm2(I(j-d)*q-I(j)*l);
            I R=b*(H+h)*(y+hy);
            e[d]=I(((L*e[d]+R*e[d-1]+residual+ex+ey+et)/dm).h);
            a[d]=q0;
        }
    }
    C sum(a[0]);I err;
    for(int d=1;d<=k;++d){sum=sum+C(a[d]);err=err+e[d];}
    return norm2(sum).l>err.h;
}
