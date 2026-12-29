// Build with g++ -O3 -std=c++20 -ffp-contract=off boundary.cpp -o boundary
#include <algorithm>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
using namespace std;
struct Z {
    double a,b;
    Z operator+(Z z)const{return {a+z.a,b+z.b};}
    Z operator-(Z z)const{return {a-z.a,b-z.b};}
    Z operator*(Z z)const{return {a*z.a-b*z.b,b*z.a+a*z.b};}
    double sq()const{return a*a+b*b;}
    Z operator/(Z z)const{return (*this)*Z{z.a/z.sq(),-z.b/z.sq()};}
    double mag()const{return sqrt(sq());}
};
Z operator*(double x,Z z){return {x*z.a,x*z.b};}
struct Value {Z c; double e[3];};
struct Box {double c[3],r[3];};
int k, depthmax=0;
long long leaves=0;
double eps=0x1p-36;
int largest(double x,double y,double t){return x>=max(y,t)?0:y>=t?1:2;}
int check(Box w,int sign){
    double x=w.c[0],y=w.c[1],t=w.c[2];
    double hx=w.r[0],hy=w.r[1],hu=2*w.r[2]+eps;
    Z u={sign*(1-t*t)/(1+t*t),2*t/(1+t*t)};
    Value a[65]={};
    a[0].c={1,0};
    for(int j=1;j<=k;++j){
        double H=k-(k-j)*x, h=(k-j)*hx;
        Z A=Z{H,0}-j*u;
        double a0=A.mag();
        for(int d=1;d<=j;++d){
            double v=double(d)/k, b=double(j-d+1)/k, s=1-v*y, B=b*y*H;
            Z D=Z{H*s,0}-(j-d)*u;
            double dx=s*h,dy=(H+h)*v*hy,dt=(j-d)*hu, dm=D.mag()-dx-dy-dt-eps;
            if(dm<0.001)return largest(dx,dy,dt);
            Value p=a[d],r=a[d-1];
            Z l=p.c,f=r.c,q=(A*l+B*f)/D;
            double size=1+l.mag()+f.mag()+q.mag();
            double ex=h*(l+b*y*f-s*q).mag();
            double ey=hy*(H+h)*(b*f+v*q).mag();
            double et=hu*((j-d)*q-j*l).mag();
            double c1=a0+h+j*hu,c2=b*(H+h)*(y+hy);
            double extra[]={ex,ey,et};
            for(int i=0;i<3;++i){
                double z=(c1*p.e[i]+c2*r.e[i]+extra[i]+eps*size)*(1+eps)/dm;
                assert(isfinite(z)&&z>=0);
                a[d].e[i]=z;
            }
            a[d].c=q;
        }
    }
    Z sum={1,0}; double e[3]={}; double scale=1;
    for(int d=1;d<=k;++d){
        sum=sum+a[d].c;scale+=a[d].c.mag();
        for(int i=0;i<3;++i)e[i]+=a[d].e[i];
    }
    if(sum.mag()>(1+eps)*(e[0]+e[1]+e[2])+eps*scale)return -1;
    return largest(e[0],e[1],e[2]);
}
#include "interval.hpp"
void cover(Box w,int sign,int level){
    depthmax=max(depthmax,level);
    assert(level<48);
    int i=check(w,sign);
    if(i<0 && certify(w,sign)){++leaves;return;}
    int widest=largest(w.r[0],w.r[1],w.r[2]);
    if(i<0 || 64*w.r[i]<w.r[widest])i=widest;
    double old=w.c[i];w.r[i]*=0.5;
    w.c[i]=old-w.r[i];assert(w.c[i]+w.r[i]==old);
    cover(w,sign,level+1);
    w.c[i]=old+w.r[i];assert(w.c[i]-w.r[i]==old);
    cover(w,sign,level+1);
}
int main(int argc,char**argv){
    assert(argc==3 && numeric_limits<double>::is_iec559 && fegetround()==FE_TONEAREST);
    for(k=atoi(argv[1]);k<=atoi(argv[2]);++k){
        assert(2<=k&&k<=64);leaves=depthmax=0;
        for(int sign:{1,-1})cover({{0.5,171./1024,0.5},{0.5,171./1024,0.5}},sign,0);
        cout<<k<<" "<<leaves<<" "<<depthmax<<endl;
    }
}
