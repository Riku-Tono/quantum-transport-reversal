// Interval proof for bounded stationary profiles. See README.md for the estimates.
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
#include <iomanip>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits == 53);
void require(bool test) { if(!test) throw runtime_error("interval check failed"); }
double up(double x) {return x+abs(x)*1e-15+1e-300;}
double dn(double x) {return x-abs(x)*1e-15-1e-300;}
struct I {
    double l,h;
    I(double x=0):l(x),h(x){}
    I(double a,double b):l(a),h(b){}
};
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
I operator*(I a,I b){
    if(a.l>=0&&b.l>=0)return {dn(a.l*b.l),up(a.h*b.h)};
    double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
    return {dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s)))};
}
I operator/(I a,I b){
    require(b.l>0);
    return a*I(dn(1/b.h),up(1/b.l));
}
I pos(I x){return {max(0.,x.l),max(0.,x.h)};}
I mi(I a,I b){return {min(a.l,b.l),min(a.h,b.h)};}
I ma(I a,I b){return {max(a.l,b.l),max(a.h,b.h)};}
I sq(I x){return x*x;}
I ipow(I x,int k){
    I y=1;
    while(k){
        if(k&1)y=y*x;
        k>>=1;
        if(k)x=x*x;
    }
    return y;
}
// pow supplies only a guess. Verify both sides by integer powers.
I root(double x,int n,int d){
    require(x>=1 && x<1.e6 && n>0 && d>0);
    double y=pow(x,double(n)/d),l=y*(1-1.e-10),h=y*(1+1.e-10);
    I p=ipow(x,n);
    require(l>0 && ipow(l,d).h<p.l && ipow(h,d).l>p.h && isfinite(p.h));
    return {l,h};
}
I fpow(I x,int n,int d){
    return {root(x.l,n,d).l,root(x.h,n,d).h};
}
I U(int a,int n){return I(a)/n;}
const I b=U(23,100),s=2*b,p=1-b,r=1-s;
I J1(I M){return b/p*(1-1/fpow(M,77,23));}
I J2(I M){return s/r*(1-1/fpow(M,54,23));}
I cap(I u){return U(23,10)+U(135,100)*u+U(55,100)*sq(u);}
long long boxes=0;
double high=-1e10;
void origin(I u,I M,I f,int level=0){
    I K=J2(M),k=u*K*f,A=1+k;
    I gamma=J1(M)/K,C=k*gamma;
    I I0=I(.5)+1.5*C, B=A/2, J=I(.5)+U(15,100)*sq(u);
    I alpha=2*I0/A-J/M, z=(sq(M)-A)/A;
    if(alpha.l>0) {
        I W=9*sq(J)*pos(k-2*C-sq(C))/alpha;
        I h=2*M*J-2*I0*z+B+(6*J*(1+U(3,10)*u)+B-I0)*k+W+U(118,100)*sq(k);
        I total=1+2*J*(z+k)+2*k+2*M/A*h;
        if(total.h<0){high=max(high,total.h); ++boxes;return;}
        if(level>38){
            cout<<"failed D(0) "<<u.l<<" "<<M.l<<" "<<f.l<<" "<<total.h<<endl;
            require(false);
        }
    }
    double x=u.h-u.l,y=(M.h-M.l)*.5,z0=f.h-f.l;
    auto split=[](I a){return .5*(a.l+a.h);};
    if(x>=max(y,z0)){
        double v=split(u);
        origin({u.l,v},M,f,level+1);origin({v,u.h},M,f,level+1);
    }else if(y>=z0){
        double v=split(M);
        origin(u,{M.l,v},f,level+1);origin(u,{v,M.h},f,level+1);
    }else{
        double v=split(f);
        origin(u,M,{f.l,v},level+1);origin(u,M,{v,f.h},level+1);
    }
}
void origin_bound(){
    const int N=128;
    for(int i=0;i<N;i++) {
        I u{double(i)/N,double(i+1)/N};
        origin(u,{cap(u).l,11.5},{0,1});
    }
    cout<<"origin boxes "<<boxes<<" maximum upper bound "<<high<<endl;
}
I factor(double u,double x){
    if(x>=u)return 1;
    return fpow(ma(1,I(u)/x),23,100);
}
I prim(double u,double d,double t){
    if(t<=0)return 0;
    if(t+d<=u)return I(t)*factor(u,t)*(t+d)*factor(u,t+d)/p;
    I m=0;
    if(d<u)m=b*sq(u-d)*factor(u,u-d)/p/(2-b);
    if(t<=u)return m+t*factor(u,t)*(2*t/(2-b)+d/p);
    return m+I(t)*(t+d)+b*u*(u/(2-b)+d/p);
}
I row_cap(double u){
    return mi(U(1815,1000),(U(182,100)+.75*pos(I(u)-U(4,10)))*u);
}
void row(double u){
    const int N=2048;
    I c=row_cap(u);
    if(((U(182,100)+.75*pos(I(u)-U(4,10)))*u).l>1.81501)return;
    double total=0, worst=-1e10;
    for(int j=N-1;j>=0;j--){
        double x=double(j)/N,y=double(j+1)/N;
        I g=prim(u,y,min(1-x,u))+prim(u,y,max(0.,u-x));
        if(x<u)g=g+prim(u,y,1-x);
        I m=x>0?factor(u,x):I(1);
        I d=g/(2*c);
        I bound=sq(g)/(4*c);
        if(x>0)bound=bound-c*sq(pos(ma(1-d,d-m)));
        total=up(total+bound.h);
        worst=max(worst,total/(N-j));
        if(!(total<0)){
            cout<<"row failure "<<u<<" "<<x<<" "<<total<<" "<<c.l<<endl;
            require(false);
        }
    }
    high=max(high,worst);
}
void rows(){
    high=-1e10;
    for(int i=32;i<=128;i++)row(double(i)/128);
    cout<<"normalized row maximum "<<high<<endl;
}

struct Cell{
    I l,z,w,weight,tail,width;
};
vector<Cell> cells;
I K1,K2,coeff,L_slope,B_extra,tailRatio;
long long sections;
double minimum_value;
void prepare(I range,int N,int mode){
    double M=ceil(4096*cap(range).h)/4096;
    require(M<4.25);
    K1=J1(M); K2=J2(M);
    if(mode){M=6;K1=b/p;K2=s/r;}
    cells.clear();
    I left=1;
    for(int j=0;j<N;j++){
        // Dyadic nodes of the form L_j=(1+(M-1)*j/N)^2.
        double z1=1+(M-1)*j/N,z2=1+(M-1)*(j+1)/N;
        double l1=z1*z1,l2=z2*z2;
        I l(l1,l2),z(z1,z2);
        I right=1/root(l2,27,23);
        I weight=s/r*(left-right),tail=mode?left:s/r*(left-1/fpow(M,54,23))/K2;
        cells.push_back({l,z,I(right.l,left.h)/l,weight,mi(tail,1),I(l2)-l1});
        left=right;
    }
    tailRatio=left;
    coeff=row_cap(max(.25,range.h+1./128));
    L_slope=ma(1+U(23,100)*range,fpow(ma(1,2*range),23,50));
    B_extra=0;
    if(range.l>=.5){
        double x=1-range.l;
        B_extra=I(x)/range.l*(1-factor(range.l,x)/p);
    }
}
I lower(I u,I f,int mode){
    I a=f*K2,k=u*a,A=1+k,D=1+2*k,X=f*K1,C=u*X;
    I bound=1+X+(u.l>=.5?pos(X+B_extra):I(0));
    I L=mi(L_slope,A);
    bound=bound+(2*X*(1-u)+u+(1-u/2)*C)/D+3*(1-u)/L;
    I c=coeff,R=U(242,100),eps=u/100;
    I log_upper=U(462,100)+pos(2*u-1)/(1-u+eps);
    bound=bound+u*sq(a)*(c+R/log_upper)-R*a*(1-u);
    I tailDen=1+k*(1-tailRatio);
    I n36=(R*(1-u+eps)*2*A/tailDen+c*(A+tailDen))/sq(tailDen);
    double running=1e12,sum=0,minus=0,plus=0;
    for(auto v:cells){
        I t=u*v.w,U=pos(1-u-t);
        I m=A+mi(k,pos(t*(v.l/r-1)));
        I L1=mi(u,pos(1-t));
        I direct=((1-t)*v.z+(u-t)*u*(2*v.z+.5)+L1*(1-t/2-L1/2))/m;
        I om=(1-t)*(1.5/L+(v.z-1)/m);
        I om2=1.5/L*u*U+.5*sq(u)/D*mi(1,(1-u)/(ma(u,.25)*v.w));
        I cost=direct+2*(U*om+om2)/m+I(plus)/(2*v.z);
        I c1=((1-t)*(1+2*U/m)+2*u*(u-t))/m;
        plus=dn(plus+(v.width*c1).l);
        I den=1+k*(1-v.tail);
        I n=(R*(1-u+eps)*2*A/den+c*(A+den))/sq(den);
        if(mode&&v.l.l>=mode)n=pos(n-n36);
        minus=up(minus+(n*v.width).h);
        running=min(running,dn(cost.l-minus));
        sum=dn(sum+(v.weight*running).l);
    }
    if(mode){
        sum=dn(sum+(K2*tailRatio*min(running,-minus)).l);
        I target=mode==1?ma(1,ma(U(24,10)*a,mi(11.5*a,U(1035,1000)))):U(35,100);
        return 2*(bound+f*sum)/n36-target;
    }
    return bound+f*sum;
}
void box(I u,I f,int mode,int level=0){
    I value=lower(u,f,mode);
    if(value.l>(mode?0:.10)){minimum_value=min(minimum_value,value.l);++sections;return;}
    if(level>=20){
        cout<<"S failure "<<u.l<<" "<<f.l<<" "<<value.l<<" "<<K2.h<<endl;
        require(false);
    }
    if((u.h-u.l)*2>f.h-f.l){
        double t=.5*(u.l+u.h);
        box({u.l,t},f,mode,level+1);box({t,u.h},f,mode,level+1);
    }else{
        double t=.5*(f.l+f.h);
        box(u,{f.l,t},mode,level+1);box(u,{t,f.h},mode,level+1);
    }
}
void final_switch(int mode){
    sections=0;minimum_value=1e10;
    for(int j=0;j<128;j++){
        I u(double(j)/128,double(j+1)/128);
        prepare(u,mode?640:512,mode);
        box(u,{0,1},mode);
    }
    cout<<"mode "<<mode<<" terminal boxes "<<sections<<" minimum lower bound "<<minimum_value<<endl;
}

// First switching position. The bounds are used only for stationary profiles.
void first_switch(){
    I B=I(1)/4096;
    require((1/root(4096,27,50)/r).h<.021);
    require((1/root(4096,77,100)).h<.0017);
    require((1/root(4096,31,100)).h<.077);
    require((2*5*U(804,100)/U(58,100)).h<139);
    require((U(44,10)*U(17,10000)+U(34,10)*B).h<.009);
    require((U(1,1000)+.51*U(17,10000)+U(266,10)*B+
             U(53,10)*B+U(825,100)*U(17,10000)).h<.04);
    const int N=1024;
    double upper=-1e9;
    I L0=1/U(816,10000)-1/r;
    for(int i=0;i<N;i++){
        I x(double(i)/N,double(i+1)/N);
        I limit=U(852,1000)*(1-x*x*x)+U(21,1000);
        if(i>=N/2)limit=mi(limit,U(852,1000)*160*B/U(35,100)/sq(sq(2*x)));
        for(int j=0;j<N;j++){
            I k=limit*I(double(j)/N,double(j+1)/N);
            I I0=.5+U(525,1000)*k,J=mi(U(65,100),.5+.5*k),D=1+k+U(21,1000);
            I ans= -4*(I0-U(9,1000))*L0/sq(D)+6*J*x/U(31,100)
                +(U(4,100)+U(365,100)*k)*sq(x)*x/p
                +(4*I0+U(472,100)*(U(21,1000)+k*(1-1/D)))*sq(x)/r+U(218,100);
            require(ans.h<-.1);
            upper=max(upper,ans.h);
        }
    }
    cout<<"first-switch boxes "<<N*N<<" maximum upper bound "<<upper<<endl;
}

int main(){
    require(fegetround()==FE_TONEAREST);
    I ex=1;
    for(int j=18;j>0;j--)ex=1+U(462,100)*ex/j;
    require(ex.l>101);
    require((1/fpow(2,27,50)/sq(p)).h<1.18);
    require((s/fpow(1/r,27,23)).h<.23);
    require((b/(2-s)).h<.15);
    require((b/p).h<.30);
    first_switch();
    origin_bound();
    rows();
    final_switch(0);
    final_switch(1);
    final_switch(4);
    cout<<"PASS origin, terminal switch, moments and first switch"<<endl;
}
