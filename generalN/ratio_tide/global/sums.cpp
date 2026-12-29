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
constexpr int M=1000000;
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
R invb(R x){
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
struct Rule{R t,r,w;};
vector<Rule> nodes(int n, R h) {
    vector<Rule> out;
    for(int i=-n;i<=n;i++){
        R z=1,x=(abs(i)*h)/512;
        for(int j=24;j>0;j--)z=1+x*z/j;
        z.r+=1.e-24;
        for(int j=0;j<9;j++)z=sqr(z);
        R t=z/(1+z),r=R(1)/(1+z);
        if(i<0)swap(t,r);
        out.push_back({t,r,h*t*r});
    }
    return out;
}
struct Polynomial{
    vector<R> c;
    R eval(R x)const{
        R y=c.back();
        for(int j=int(c.size())-2;j>=0;j--)y=y*x+c[j];
        return y;
    }
    void read(int n){
        long long t;
        for(int j=0;j<n;j++){cin>>t;check(abs(t)<9000000000000000000LL);
            c.push_back(R(double(t),2.e-16*abs(double(t)))/1.e15);}
    }
};
struct Trial{
    Polynomial p;
    vector<Polynomial> v[2];
    R eval(R t,R r)const{
        R val=p.eval(t);
        R e[2]={t,r};
        for(int i=0;i<2;i++){
            R x=e[i],z=sqr(invb(x)),y=z*x,w=y*z;
            for(int j=0;j<(int)v[i].size();j++){
                val=val+(j==0?y:w)*v[i][j].eval(x);
                if(j)w=w*y;
            }
        }
        return val;
    }
    void read(int degree,int depth,int nf){
        p.read(degree+1);
        for(auto &l:v){l.resize(depth);for(auto&t:l)t.read(nf);}
    }
};
struct Pair{
    int l,r;
    int mid()const{return l+r;}
    R at(R t,R z)const{return (l*z+r*t)/M;}
    Pair flip()const{return {M-l,M-r};}
    Pair operator-(Pair b)const{return {l-b.l,r-b.r};}
    Pair minus(int c)const{return {l-c,r-c};}
};
struct Field{
    R x,rx,f,rf,v;
};
struct Sum{ R Z,J,U; };
vector<int> pieces;
vector<Trial> polys;
int U;
R u,ub,A;
R F(R x){return ub*invb(x);}
R degree(R x,R f,bool left){return left?x*f*f*ia:x+s*u*ia;}
R potential(R d,R md,R x,R fx,R y,R fy,int j,int l){
    if(l<=U*4)return x*fx*y*fy*iq;
    if(j<=U*4)return md+x*fx*(k2*x+d*iq);
    return md+x*y+exponent_b*u*(u/(2-exponent_b)+d*iq);
}
R correction(R t){return k3*t*t*F(t);}
int indexof(int mid){
    for(int i=0;i+1<(int)pieces.size();i++)if(pieces[i]*4<=mid&&mid<=pieces[i+1]*4)return i;
    throw runtime_error("piece");
}
R value(int j, R t, R r, R f){return polys[j].eval(t,r)+(j==0?f*f/A:R());}
Field point(Pair X,R t,R r){
    int i=indexof(2*X.mid());
    R x=X.at(t,r),rx=X.flip().at(t,r);
    R fx=X.mid()<=2*U?F(x):R(1),rf=M*2-X.mid()<=2*U?F(rx):R(1);
    int l=pieces[i],h=pieces[i+1];
    R v=value(i,X.minus(l).at(t,r)*M/(h-l),(Pair{h,h}-X).at(t,r)*M/(h-l),fx);
    return {x,rx,fx,rf,v};
}
struct Section{
    Pair L,H;
    int idx,mid;
};
vector<Section> split(Pair X){
    vector<Pair> cuts;
    for(auto c:{0,U,M-U,M})cuts.push_back({c,c});
    for(auto c:{-U,0,U}){
        Pair p=X.minus(c);
        if(min(p.l,p.r)>=0&&max(p.l,p.r)<=M)cuts.push_back(p);
    }
    sort(cuts.begin(),cuts.end(),[](Pair a,Pair b){return a.mid()<b.mid();});
    vector<Section> spans;
    for(int i=1;i<(int)cuts.size();i++){
        Pair L=cuts[i-1],H=cuts[i];
        check(H.l>=L.l&&H.r>=L.r);
        if(L.mid()==H.mid())continue;
        int mid=H.mid()+L.mid();
        spans.push_back({L,H,indexof(mid),mid});
    }
    return spans;
}
Sum inner(Pair X,Field fx,R t,R r,const vector<Section>& spans,const vector<Rule>& rule,bool end=false){
    Sum sum;
    for(auto sp:spans){
        int j=sp.idx,iy=sp.mid,ix=X.mid()*2;
        bool right=iy>ix;
        R dy=(sp.H-sp.L).at(t,r);
        auto distances=[&](Pair L){
            int lo=pieces[j],hi=pieces[j+1];
            Pair H=right?L-X:X-L;
            check(min(H.l,H.r)>=0);
            Pair g=Pair{U,U}-H;
            if(abs(iy-ix)<4*U)check(min(g.l,g.r)>=0);
            return vector<R>{L.at(t,r),L.flip().at(t,r),
                L.minus(lo).at(t,r)*M/(hi-lo),(Pair{hi,hi}-L).at(t,r)*M/(hi-lo),
                H.at(t,r),g.at(t,r)};
        };
        auto L=distances(sp.L),H=distances(sp.H);
        R Z,J,W;
        for(const auto& n:rule){
            auto pos=[&](int j){return L[j]*n.r+H[j]*n.t;};
            R y=pos(0),fy=iy<4*U?F(y):R(1);
            R vy=value(j,pos(2),pos(3),fy);
            R d=pos(4),fd=abs(iy-ix)<4*U?F(d):R(1);
            R wt=fd*n.w;
            Z=Z+wt*fd*vy;
            if(end)continue;
            R ry=pos(1),rfy=4*M-iy<4*U?F(ry):R(1);
            R md=abs(iy-ix)<4*U?correction(pos(5)):R(0);
            R g1,g2;
            if(right){
                g1=potential(d,md,fx.x,fx.f,y,fy,ix,iy);
                g2=potential(d,md,ry,rfy,fx.rx,fx.rf,4*M-iy,4*M-ix);
            }else{
                g1=potential(d,md,y,fy,fx.x,fx.f,iy,ix);
                g2=potential(d,md,fx.rx,fx.rf,ry,rfy,4*M-ix,4*M-iy);
            }
            J=J+wt*d*fy;
            W=W+wt*(g2-g1)*(fx.v-vy);
        }
        sum.Z=sum.Z+dy*Z; sum.J=sum.J+(right?dy*J:R(0)-dy*J);sum.U=sum.U+dy*W;
    }
    return sum;
}
void run(){
    int degree0,depth,nf,n,h,m,g;
    cin>>degree0>>depth>>nf>>n>>h>>m>>g;
    check(0<U&&U<=M&&n>=1&&m>=1);
    pieces={0,U,M};
    if(U<=760000)pieces.push_back(M-U);
    sort(pieces.begin(),pieces.end());
    pieces.erase(unique(pieces.begin(),pieces.end()),pieces.end());
    polys.clear();
    polys.resize(pieces.size()-1);
    for(auto &p:polys)p.read(degree0,depth,nf);
    check(cin.good());
    auto outer=nodes(n,R(h)/1000),inside=nodes(m,R(g)/1000);
    u=R(U)/M;ub=1/invb(u);A=1+s*u/a;
    R v1=polys.back().eval(1,0)+(polys.size()==1?R(1)/A:R(0));
    Pair end{M,M};
    R V1=A*v1+A-1-inner(end,{},1,0,split(end),inside,true).Z;
    R err,H,I,Q;
    vector<int> knots{0,U,M-U,M};
    if(U<M/2){knots.push_back(2*U);knots.push_back(M-2*U);}
    sort(knots.begin(),knots.end());
    for(int i=1;i<(int)knots.size();i++){
        Pair X{knots[i-1],knots[i]};
        if(X.l==X.r)continue;
        auto spans=split(X);
        auto ix=2*X.mid();
        for(const auto& o:outer){
            auto f=point(X,o.t,o.r);
            auto rv=point(X.flip(),o.t,o.r).v;
            auto S=inner(X,f,o.t,o.r,spans,inside);
            R wt=o.w*(X.r-X.l)/M;
            R P=sqr(f.f);
            R m0=degree(f.x,f.f,ix<=4*U)+degree(f.rx,f.rf,4*M-ix<=4*U);
            err=err+wt*sqr(m0*f.v-S.Z+A-P);
            R md=(4*M-ix<4*U)?correction(X.minus(M-U).at(o.t,o.r)):R();
            R T=f.rf*potential(f.rx,md,f.x,f.f,1,1,ix,4*M);
            I=I+wt*T;
            Q=Q+wt*sqr(P);
            H=H+wt*(f.f*f.rf/2+T*(f.v-v1)+f.f*S.J*(2*f.v-rv)-f.v*S.U);
        }
    }
    H=H-I*(1+2*s*u/(1-2*s)-Q)/sqr(A)+I*V1/A;
    cout<<U<<" "<<setprecision(17)<<err.top()<<" "<<V1.top()<<" "<<H.low()<<" "<<Q.top();
    if (abs(U-666197)<39500)cout<<" "<<H.top();
    cout<<endl;
}
int main(){
    check(fegetround()==FE_TONEAREST);
    prepare();
    while(cin>>U)run();
}
