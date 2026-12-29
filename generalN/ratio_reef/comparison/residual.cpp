// Certified first residual of an arbitrary interval containing the breakpoint.
#include <algorithm>
#include <string>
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
I readi(){
    long long a,b;
    require(bool(cin>>a>>b));require(-9007199254740992LL<a&&a<=b&&b<9007199254740992LL);
    return {ldexp(double(a),-38),ldexp(double(b),-38)};
}
I hull(I a,I b){return I(min(a.l,b.l),max(a.h,b.h));}
I pos(I x){return I(max(0.,x.l),max(0.,x.h));}
double ab(I x){return max(abs(x.l),abs(x.h));}
I sq(I x){return pos(x*x);}
int n;
I u,b,H,A,I0,C,v1,vc,lc,ld,M[5],av,al,ar,af,ap;
vector<I> z,l,f,g,pw;
double h;
I G(int d,int x){
    if(x==0)return 0;
    int y=x+d;
    require(y<=n+2);
    I q=1-b;
    if(y*h<u.l)return g[x]*g[y]/q;
    require(y*h>u.h);
    I w=b/((2-b)*q)*H*pw[d];
    if(x*h<u.l)return w+g[x]*(2*(x*h)/(2-b)+d*h/q);
    require(x*h>u.h);
    return w+(x*h)*(y*h)+b*u*u/(2-b)+b*u*(d*h)/q;
}
struct Band{
    int a,c;
    I flag(int i,int j)const{return I(i>=c?1:0,j<=a?0:1);}
};
vector<I> table;
I GG(int d,int x){return table[size_t(d)*(n+3)+x];}
I part(int d,int x,int t){
    I v=GG(d,x),r=(d>=t? v:I());
    if(x>t)r=r+v-GG(d,t);
    if(x+d>t)r=r+v-GG(d,max(t-d,0));
    return .5*r;
}
I Gdot(int d,int x,Band t){
    int a=max(0,d-1),c=d+1;
    return I(part(a,x,t.c).l,part(c,x+1,t.a).h);
}
I Tdot(int d,Band t){
    // Here the upper integration limit x = 1-d moves in the opposite direction.
    int x=n-1-d;
    return I(part(d,x,t.c).l,part(d+1,x+1,t.a).h);
}
// Basis 1,F0,F0^2 at a singular endpoint, F0=x^(-b0) or (1-x)^(-b0).
struct Poly{
    I a,b,c;
    Poly(I x=I(),I y=I(),I z=I()):a(x),b(y),c(z){}
    Poly operator+(Poly y)const{return {a+y.a,b+y.b,c+y.c};}
    Poly operator-(Poly y)const{return {a-y.a,b-y.b,c-y.c};}
    Poly operator*(I y)const{return {a*y,b*y,c*y};}
    I mean()const{return a+b*M[1]+c*M[2];}
    I norm()const{return sq(a)+2*a*b*M[1]+(sq(b)+2*a*c)*M[2]+2*b*c*M[3]+sq(c)*M[4];}
};
struct Result{
    Band t;
    vector<Poly> D,R;
    I dc,de;
};

// Use x^(-b0) for the true reference F in singular endpoint cells, with separately controlled error below.
I F(int i){return i?I(f[i+1].l,f[i].h):af;}
Poly Pcell(int i){return i?Poly(sq(F(i))):Poly(0.,0.,sq(H));}
Poly Fcell(int i){return i?Poly(F(i)):Poly(0.,H);}
Result residual(Band t){
    vector<Poly> D(n),R(n),E(n),T(n);
    I Ah=0,Ih=0,Ep=0;
    bool full=t.a==0&&t.c==0;
    for(int i=0;i<n;i++){
        int j=n-1-i;
        T[j]=Fcell(i)*Tdot(i,t);
        I q=t.flag(i,i+1);
        if(i==0&&!full)require(q.h==0);
        I d=q*(i?sq(F(i)):ap);
        Ah=Ah+d*h;
        Ep=Ep+d*(1+v1-(j?z[j]:av))*h;
        Ih=Ih+T[j].mean()*h;
    }
    I dc=(Ih-C*Ah)/A;
    if(full){Ah=A;dc=C*.5;Ep=1;}
    for(int i=0;i<n;i++){
        int r=n-1-i;
        I f1=t.flag(i,i+1), row=0, vz=0, vl=0, e=0, mw=0, wz=0;
        for(int j=0;j<n;j++){
            int d=abs(i-j), lo=max(0,d-1), hi=d+1;
            I hd=t.flag(lo,hi);
            if(!full && hd.h){
                require(lo>=1||t.a>=1);
                I q(max(0.,f[hi].l),f[max(lo,t.a)].h);
                I w=sq(q)*hd;
                row=row+w;
                vz=vz+w*(j?z[j]:av);
                vl=vl+w*(j==0?al:(j==n-1?ar:l[j]));
            }
            I DF(g[lo].l,g[hi].h);
            if(i>j)DF=0-DF;
            if(i==j)DF=I(-DF.h,DF.h);
            e=e+DF*F(j)*(f1+hd+t.flag(j,j+1))*.5;
            I W=Gdot(d,n-1-max(i,j),t)-Gdot(d,min(i,j),t);
            if(i+j<n-1)W=pos(W);
            if(i+j>n-1)W=0-pos(0-W);
            // On coincident or touching cells, use the row integral of F.
            I weight=d>1?I(f[hi].l,f[lo].h):I(f[hi].l,(d==0?2*af:af).h);
            I v=weight*W;
            mw=mw+v;
            if(j==0 && d<=1){
                // z(y)>0 in cell 0. Cauchy-Schwarz with the singular term.
                I v2=sq(z[0])+2*z[0]*vc*M[2]+sq(vc)*M[4];
                I y=2*ap*v2;
                double hi0=sqrt(y.h)*1.000001;
                require(sq(hi0).l>y.h && z[0].l+vc.l*f[1].l*f[1].l>0);
                wz=wz+W*I((f[hi]*av).l,hi0);
            } else wz=wz+v*(j?z[j]:av);
        }
        Poly V(z[i],0.,i==0?vc:I()), L(l[i],i==0?lc:(r==0?lc*.5:I()),i==0?ld:(r==0?ld*.5:I()));
        E[i]=Fcell(i)*(e*h);
        Poly U=V*(mw*h)-Poly(wz*h);
        if(!full){
            D[i]=V*(row*h)-Poly(vz*h)-Pcell(i)*f1+Poly(Ah);
            R[i]=L*(row*h)-Poly(vl*h);
        }
        R[i]=R[i]-T[i]+U*2+Pcell(r)*(dc+C*t.flag(r,r+1));
    }
    for(int i=0;i<n;i++){
        R[i]=R[i]-E[i]*2+E[n-1-i];
        if(full)R[i]=R[i]*I(1./3.-1.e-15,1./3.+1.e-15);
    }
    return Result{t,D,R,dc,Ep-1};
}
int main(int argc,char**argv){
    require(argc==2&&fegetround()==FE_TONEAREST);
    cin>>n; require(n>=1024&&n<=8192&&!(n&(n-1))); h=1./n;
    u=readi(); b=readi();H=readi();A=readi();I0=readi();C=readi();v1=readi();
    vc=readi();lc=readi();ld=readi();
    for(int j=1;j<=4;j++)M[j]=readi();
    av=readi();al=readi();ar=readi();af=readi();ap=readi();
    for(int j=0;j<n+3;j++){
        z.push_back(readi());l.push_back(readi());f.push_back(readi());g.push_back(readi());pw.push_back(readi());
    }
    table.resize(size_t(n+3)*(n+3));
    I gamma=0;
    for(int d=0;d<=n+2;d++){
        for(int x=0;x+d<=n+2;x++)table[size_t(d)*(n+3)+x]=G(d,x);
        if(d>0&&d<=n)gamma=hull(gamma,GG(d,n+1-d)/f[d]);
    }
    cerr<<"Q coefficient "<<gamma.h<<endl;require(gamma.h<.715);
    int k=stoi(argv[1]);
    require(k>0&&n%k==0);
    vector<Band> bands{{0,0}};
    for(int i=1;i<n;){
        int j=min(n,i<k?2*i:i+k);
        bands.push_back({i,j});i=j;
    }
    int t0=int(u.l*n);
    vector<Result> rs;
    cerr<<"residual bands "<<bands.size()<<endl;
    for(auto t:bands){rs.push_back(residual(t));if(!(t.a%128))cerr<<t.a<<endl;}
    rs.push_back(Result{{n,n},vector<Poly>(n),vector<Poly>(n),0,0});
    I coef=I(184)/100;
    cout<<setprecision(12);
    for(auto& r:rs)if(r.t.a<=t0)for(auto& s:rs)if(s.t.c>t0){
        I total=0;
        for(int i=0;i<n;i++){
            auto X=[&](const Result& v){return v.D[i]*coef-v.R[i];};
            Poly v=(X(r)-X(s))*2-X(rs[0]);
            if(!r.t.a)v=X(rs[0])-X(s)*2;
            total=total+(i>0&&i<n-1?sq(v.a):v.norm());
        }
        I dc=2*(r.dc-s.dc)-C*.5,de=2*(r.de-s.de);
        double x=sqrt(total.h*h)*1.000001;
        require(sq(x).l>(total*h).h);
        auto low=[](double z){return (long long)floor(dn(1e6*z));};
        auto high=[](double z){return (long long)ceil(up(1e6*z));};
        cout<<r.t.a<<" "<<r.t.c<<" "<<s.t.a<<" "<<s.t.c<<" "<<high(x)<<" "<<low(dc.l)<<" "<<high(dc.h)<<" "<<low(de.l)<<" "<<high(de.h)<<endl;
    }
}
