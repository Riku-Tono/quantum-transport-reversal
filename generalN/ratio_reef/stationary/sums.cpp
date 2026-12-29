// Standalone IEEE 754 binary64 enclosure of the finite quadrature sums.
// Compile without fast math, reassociation or contraction. See README.md.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
#include <iomanip>
#include <limits>
#include <numeric>
#include <cfenv>
#include <stdexcept>
#include <cstdlib>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
void check(bool v) {if (!v) throw runtime_error("invalid range");}
struct R{
    double x,r;
    R(double c=0,double d=0):x(c),r(d){}
    double top()const{return (abs(x)+r)*1.00000000000001+1.e-290;}
    double low()const{return x-r-1.e-14*abs(x)-1.e-290;}
};
R add(double x,double r){return {x,(r+2.e-16*abs(x))*1.00000000000001+1.e-290};}
R operator+(R a,R b){return add(a.x+b.x,a.r+b.r);}
R operator-(R a,R b){return add(a.x-b.x,a.r+b.r);}
R operator*(R a,R b){return add(a.x*b.x,(abs(a.x)+a.r)*b.r+abs(b.x)*a.r);}
R operator/(R a,R b){
    check(b.x>b.r);
    double y=a.x/b.x;
    return add(y,(a.r+abs(y)*b.r)/(b.x-b.r));
}
R sqr(R x){return x*x;}
constexpr int M=300000000;
const R exponent_b(.22963485289499074,1.e-16),s=2*exponent_b,a=1-s,q=1-exponent_b;
const R iq=R(1)/q, ia=R(1)/a, k2=R(2)/(2-exponent_b),k3=exponent_b/((2-exponent_b)*q);
double power2[1025],taylor[55],center[97];
void prepare(){
    for(int i=-512;i<=512;i++){
        // 2^{-i b}. Bounding b and log 2 uses the constants stated in the text.
        R x=R(-i)*exponent_b*R(.6931471805599453,1.e-16)/256;
        R z=1;
        for(int j=24;j>0;j--)z=1+x*z/j;
        z.r+=1.e-24;
        for(int j=0;j<8;j++)z=sqr(z);
        check(z.r<7.e-13*z.x);
        power2[i+512]=z.x;
    }
    R v=1;
    taylor[0]=1;
    for(int j=1;j<=54;j++){
        v=v*(exponent_b+(j-1))/j;
        check(v.r<1.e-13*v.x);
        taylor[j]=v.x;
    }
    for(int k=48;k<=96;k++){
        double y=taylor[54];
        for(int i=53;i>=0;i--)y=taylor[i]+(1-k/64.)*y;
        center[k]=y;
    }
}
R invb_mid(R x){
    if(x.x==0){check(x.r<1.e-250);return 0;} // zero only for auxiliary powers at endpoints
    check(x.r<=1.e-7*x.x && x.x>0);
    int k;
    double t=frexp(x.x,&k);
    if(t<.75){t=t*2;--k;}
    check(abs(k)<=512);
    int j=int(64*t+.5);
    double e=(j-64*t)/j;
    double p=taylor[8];
    for(int i=7;i>=0;i--)p=taylor[i]+e*p;
    double y=p*power2[k+512]*center[j];
    return {y,y*(1.e-12+.24*x.r/x.x)};
}
struct Rule{double t,r,w;};
vector<Rule> nodes(int n, R h) {
    vector<Rule> out;
    for(int i=-n;i<=n;i++){
        R z=1,x=(abs(i)*h)/512;
        for(int j=24;j>0;j--)z=1+x*z/j;
        z.r+=1.e-24;
        for(int j=0;j<9;j++)z=sqr(z);
        R t=z/(1+z),r=R(1)/(1+z);
        if(i<0)swap(t,r);
        R w=h*t*r; check(t.r<1e-12*t.x && r.r<1e-12*r.x && w.r<2e-12*w.x); out.push_back({t.x,r.x,w.x});
    }
    return out;
}
double powb(double x){
    if(x==0)return 0;
    // positive normal, optional endpoint 0
    union {double d; unsigned long long n;} item; item.d=x;
    int k=int(item.n>>52)-1023;check(abs(k)<=510);
    item.n=(item.n&((1ULL<<52)-1))+(1023ULL<<52);
    double t=item.d;
    if(t>=1.5){t=t*.5;++k;}
    int j=int(64*t+.5);double e=(j-64*t)/j;
    double p=taylor[8];for(int i=7;i>=0;i--)p=taylor[i]+e*p;
    return p*power2[k+512]*center[j];
}
using D=double;
struct Duo{
    D z,w;
    Duo operator+(Duo b)const{return {z+b.z,w+b.w};}
    Duo operator*(D x)const{return {z*x,w*x};}
};
Duo poly[3][25];
int U,cuts[4];
D u,ub,A,c;
D F(D x){return ub*powb(x);}
Duo eval(int j,D t,D r,D f){
    Duo*p=poly[j];
    Duo z=p[6];for(int i=5;i>=0;i--)z=z*t+p[i];
    for(int i=0;i<2;i++){
        D x=i?r:t,b=powb(x),s0=b*b*x,s1=s0*b*b;int a=7+9*i;
        for(int l=0;l<3;l++,a+=3){
            z=z+((p[a+2]*x+p[a+1])*x+p[a])*(l==0?s0:s1);
            if(l)s1*=s0;
        }
    }
    return z+Duo{1,c}*(f*f/A);
}
struct Pair{
    int l,r;
    int mid()const{return l+r;}
    D at(D t,D z)const{return (l*z+r*t)/M;}
    Pair flip()const{return {M-l,M-r};}
    Pair operator-(Pair b)const{return {l-b.l,r-b.r};}
    Pair minus(int c)const{return {l-c,r-c};}
};
struct Field{D x,rx,f,rf,z,w;};
int indexof(int mid){
    for(int i=0;i<3;i++)if(cuts[i]*4<=mid&&mid<=cuts[i+1]*4)return i;
    throw runtime_error("piece");
}
Field point(Pair X,D t,D r){
    int i=indexof(2*X.mid());
    D x=X.at(t,r),rx=X.flip().at(t,r);
    D fx=X.mid()<=2*U?F(x):1,rf=M*2-X.mid()<=2*U?F(rx):1;
    int l=cuts[i],h=cuts[i+1];
    Duo v=eval(i,X.minus(l).at(t,r)*M/(h-l),(Pair{h,h}-X).at(t,r)*M/(h-l),fx);
    return {x,rx,fx,rf,v.z,v.w};
}
struct Section{Pair L,H;int idx,mid;};
vector<Section> split(Pair X){
    vector<Pair> boundaries;
    for(auto d:{0,U,M-U,M})boundaries.push_back({d,d});
    for(auto d:{-U,0,U}){
        Pair p=X.minus(d);
        if(min(p.l,p.r)>=0&&max(p.l,p.r)<=M)boundaries.push_back(p);
    }
    sort(boundaries.begin(),boundaries.end(),[](Pair a,Pair b){return a.mid()<b.mid();});
    vector<Section> spans;
    for(int i=1;i<(int)boundaries.size();i++){
        Pair L=boundaries[i-1],H=boundaries[i];
        check(H.l>=L.l&&H.r>=L.r);
        if(L.mid()==H.mid())continue;
        int mid=H.mid()+L.mid();
        spans.push_back({L,H,indexof(mid),mid});
    }
    return spans;
}
Duo potential(D d,Duo md,D x,D fx,D y,D fy,int j,int l){
    if(l<=U*4){D g=x*fx*y*fy*iq.x;return {g,2*g};}
    if(j<=U*4){D v=x*fx*(k2.x*x+d*iq.x);return md+Duo{v,v};}
    return md+Duo{x*y+exponent_b.x*u*(u/(2-exponent_b.x)+d*iq.x),u*(k2.x*u+d*iq.x)};
}
Duo correction(D h){
    D fh=h*F(h);D r=k3.x*h*fh;return {r,r+u*iq.x*fh};
}
struct Sum{D Z=0,W=0,V=0,J=0,Jh=0,Q=0,Qh=0;};
Sum inner(Pair X,Field fx,D t,D r,const vector<Section>& spans,const vector<Rule>& rule,bool end=false){
    Sum sum;
    for(auto sp:spans){
        int j=sp.idx,iy=sp.mid,ix=X.mid()*2;
        bool right=iy>ix,shortD=abs(iy-ix)<4*U;
        D dy=(sp.H-sp.L).at(t,r);
        auto distances=[&](Pair L){
            int lo=cuts[j],hi=cuts[j+1];
            Pair H=right?L-X:X-L;
            check(min(H.l,H.r)>=0);
            Pair g=Pair{U,U}-H;
            if(shortD)check(min(g.l,g.r)>=0);
            return vector<D>{L.at(t,r),L.flip().at(t,r),
                L.minus(lo).at(t,r)*M/(hi-lo),(Pair{hi,hi}-L).at(t,r)*M/(hi-lo),
                H.at(t,r),g.at(t,r)};
        };
        auto L=distances(sp.L),H=distances(sp.H);
        D Z=0,W=0,J=0,Q=0,Qh=0;
        for(const auto& n:rule){
            auto pos=[&](int j){return L[j]*n.r+H[j]*n.t;};
            D y=pos(0),fy=iy<4*U?F(y):1;
            Duo vy=eval(j,pos(2),pos(3),fy);
            D d=pos(4),fd=shortD?F(d):1;
            D wt=fd*n.w;
            Z+=wt*fd*vy.z;W+=wt*fd*vy.w;
            if(end)continue;
            D ry=pos(1),rfy=4*M-iy<4*U?F(ry):1;
            Duo md=shortD?correction(pos(5)):Duo{0,0};
            Duo g1,g2;
            if(right){
                g1=potential(d,md,fx.x,fx.f,y,fy,ix,iy);
                g2=potential(d,md,ry,rfy,fx.rx,fx.rf,4*M-iy,4*M-ix);
            }else{
                g1=potential(d,md,y,fy,fx.x,fx.f,iy,ix);
                g2=potential(d,md,fx.rx,fx.rf,ry,rfy,4*M-ix,4*M-iy);
            }
            J+=wt*d*fy;
            Q+=wt*(g2.z-g1.z)*(fx.z-vy.z);
            Qh+=wt*(g2.w-g1.w)*(fx.z-vy.z);
        }
        sum.Z+=dy*Z;sum.W+=dy*W;
        if(!shortD)sum.V+=dy*Z;
        sum.J+=(right?dy*J:-dy*J);
        sum.Jh+=(right?dy*J:-dy*J)*((iy<4*U)+shortD+(ix<4*U));
        sum.Q+=dy*Q;sum.Qh+=dy*(Qh+shortD*Q);
    }
    return sum;
}
void run(const vector<Rule>& outer,const vector<Rule>& inside){
    check(U>0 && U<M && U!=M/2);
    cuts[0]=0;cuts[1]=min(U,M-U);cuts[2]=max(U,M-U);cuts[3]=M;
    for(int p=0;p<2;p++)for(auto& row:poly)for(auto& t:row){
        long long k;cin>>k;check(cin.good());
        (p?t.w:t.z)=double(k)/1.e15;
    }
    u=D(U)/M;ub=1/powb(u);A=1+s.x*u*ia.x;c=2*(1-u)/A;
    Pair end{M,M};
    auto right=inner(end,{},1,0,split(end),inside,true);
    D v1=(1-A+right.Z)/A,w1=(right.W+2*((1-u)*v1-right.V-u))/A;
    D err=0,erw=0,I=0,Ip=0,Q=0,S=0;
    vector<int> knots{0,U,M-U,M};
    if(U<M/2){knots.push_back(2*U);knots.push_back(M-2*U);}
    sort(knots.begin(),knots.end());
    for(int i=1;i<(int)knots.size();i++){
        Pair X{knots[i-1],knots[i]};
        if(X.l==X.r)continue;
        auto spans=split(X);
        int ix=2*X.mid();
        auto degree=[&](D x,D f,bool left){return left? x*f*f*ia.x:x+s.x*u*ia.x;};
        for(const auto& o:outer){
            auto f=point(X,o.t,o.r);
            auto rv=point(X.flip(),o.t,o.r);
            auto t=inner(X,f,o.t,o.r,spans,inside);
            D wt=o.w*(X.r-X.l)/M;
            D P=f.f*f.f;
            D m=degree(f.x,f.f,ix<=4*U)+degree(f.rx,f.rf,4*M-ix<=4*U);
            D mp=max(0.,f.x-u)+max(0.,f.rx-u);
            D V=m*f.z-t.Z+A-P,W=m*f.w-t.W-2*(mp*f.z-t.V+(1-u)-(ix>4*U));
            err+=wt*V*V;erw+=wt*W*W;
            Duo md=(4*M-ix<4*U)?correction(X.minus(M-U).at(o.t,o.r)):Duo{};
            auto p=potential(f.rx,md,f.x,f.f,1,1,ix,4*M);
            D T=f.rf*p.z,Th=f.rf*(p.w+(4*M-ix<4*U)*p.z);
            I+=wt*T;Ip+=wt*Th;
            Q+=wt*P*P;
            S+=wt*(f.f*f.rf*(ix<4*U)+Th*(f.z-v1)+T*(f.w-w1)+f.f*(t.Jh*(2*f.z-rv.z)+t.J*(2*f.w-rv.w))-f.z*t.Qh-2*f.w*t.Q);
        }
    }
    S-=(Ip+2*c*I)*(1+2*s.x*u/(1-2*s.x)-Q)/(A*A);
    cout<<U<<" "<<setprecision(17)<<err<<" "<<erw<<" "<<S<<" "<<Q<<endl;
}
int main(){
    check(fegetround()==FE_TONEAREST);prepare();
    auto outer=nodes(335,R(215)/1000),inside=nodes(190,R(305)/1000);
    while(cin>>U)run(outer,inside);
}
