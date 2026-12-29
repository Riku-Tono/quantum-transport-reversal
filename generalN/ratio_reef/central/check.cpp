// Certified bounds for perturbations of a one-breakpoint profile.
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cfenv>
#include <stdexcept>
#include <limits>
#include <cmath>
using namespace std;
void verifyAt(bool b,int l){if(!b){cerr<<"FAIL "<<l<<endl;exit(1);}}
#define check(v) verifyAt((v),__LINE__)
double pad=1.e-300;
double up(double x){return x+abs(x)*1e-15+pad;}
double dn(double x){return x-abs(x)*1e-15-pad;}
struct I{
 double l,h;
 I(double x=0):l(x),h(x){}
 I(double a,double b):l(a),h(b){}
 double norm()const{return max(abs(l),abs(h));}
};
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
I operator*(I a,I b){
 if(a.l>=0&&b.l>=0)return {dn(a.l*b.l),up(a.h*b.h)};
 double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
 return {dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s)))};
}
I operator/(I a,I b){
 check(b.l>0);
 return a*I(dn(1/b.h),up(1/b.l));
}
I pos(I x){return {max(0.,x.l),max(0.,x.h)};}
I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
I sq(I a){return a*a;}
I ipow(I a,int k){I r=1;while(k){if(k&1)r=r*a;k>>=1;if(k)a=a*a;}return r;}
I sqrtI(I x){check(x.h>=0);return {max(0.,dn(sqrt(max(0.,x.l)))),up(sqrt(x.h))};}
constexpr int n=1024, N=2048, B=N/n;
constexpr double dx=1./n;
const I b=I(229)/1000,s=2*b, p=1-s, q=1-b;
I u,A,It,I0,C,z1,J,HH,errz,errl,sl,clow,chigh;
I ft[n*2+1],f[n],z[n],l[n],z2[n],zr[2],lr[2],den[N],plusD[N],negD[N];
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
vector<int> mesh;
int K,id;
double cap,cap0,maxH[N+1];
I dhi[N],Btrue;
struct Term {I c,x,y;};
Term operator+(Term a,Term b){return {a.c+b.c,a.x+b.x,a.y+b.y};}
Term operator-(Term a,Term b){return {a.c-b.c,a.x-b.x,a.y-b.y};}
Term operator*(I a,Term b){return {a*b.c,a*b.x,a*b.y};}
Term con(I a){return {a,0,0};}
Term FF(int i){return i?con(f[i]):Term{0,1,0};}
Term PP(int i){return i?con(sq(f[i])):Term{0,0,1};}
Term zz(int i){return i?con(z[i]):Term{zr[0],0,I(1)/A};}
Term ll(int i){return (i&&i!=n-1)?con(l[i]):Term{lr[i?1:0],(i?1:2)*J/A,(i?-1:-2)*I0/sq(A)};}
I M[5];
I norm2(Term a){
 I x(a.c.norm()),y(a.x.norm()),t(a.y.norm());
 return sq(x)+2*x*y*M[1]+(2*x*t+sq(y))*M[2]+2*y*t*M[3]+sq(t)*M[4];
}
I loadScaled(istringstream& in,double sc=1.e6){long long v;in>>v;check(bool(in)&&abs(v)<9007199254740992LL);return I(double(v))/sc;}
I interval(istringstream& in){auto a=loadScaled(in);auto b=loadScaled(in);check(a.l<=b.h);return {a.l,b.h};}
void read(string name){
 ifstream file(name);string line;
 getline(file,line);replace(line.begin(),line.end(),',',' ');istringstream first(line);
 first>>id;check(id>=54&&id<=99);u=loadScaled(first);A=interval(first);It=interval(first);C=It/A;HH=interval(first);
 Btrue=interval(first);z1=interval(first);loadScaled(first);loadScaled(first);errz=loadScaled(first);errl=loadScaled(first);
 zr[0]=interval(first);lr[0]=interval(first);lr[1]=interval(first);sl=loadScaled(first);I0=loadScaled(first,1e15);
 J=.5+sq(u)*s/(2*(2-s));
 clow=I(.5);chigh=I(600)/1000;
 for(int i=1;i<=2*n;i++){
   if(i*dx>=u.h){ft[i]=1;continue;}
   I r=u/(i*dx);
   double y=pow(r.l,.229),lo=y*(1-1e-10),hi=y*(1+1e-10);
   int g=int(log2(y)+.5),h=(1000*g+114)/229;
   auto d=ipow(r/ldexp(1.,h),229)*ldexp(1.,229*h-1000*g);
   check(ipow(lo/ldexp(1.,g),1000).h<d.l&&ipow(hi/ldexp(1.,g),1000).l>d.h);
   ft[i]={max(1.,lo),hi};
 }
 for(int i=1;i<=4;i++)M[i]=ipow(ft[1],i)/(1-i*b);
 I c;
 double a=pow(u.l,.458);
 c=I(a-1.e-10,a+1.e-10);
 auto d=ipow(u,229);check(ipow(c.l,500).h<d.l&&ipow(c.h,500).l>d.h);
 check(c.h<=(I(id)/100).l && c.l>(I(id)/100-I(1)/1000000).h && u.l>.25);
 check(ipow(I(1887)/1000,500).l>ipow(4,229).h);
 cap=min((I(1)/c-1).h,(I(id*10+135)*1887/1000000-1).h);cap0=(I(id+1)/100/c-1).h;
 maxH[0]=cap;
 for(int k=1;k<=N;k++){
   if(k*1./N<u.l){maxH[k]=cap;continue;}
   I r=I(N)/k;
   double v=pow(r.h,.458)+1.e-9;
   check(ipow(v,500).l>ipow(r,229).h);
   maxH[k]=(I(v)-1).h;
 }
 I yy=0,xx=0;
 for(int i=0;i<n;i++){
    f[i]=i?I(ft[i+1].l,ft[i].h):M[1];
    z2[i]=0;
    for(int j=0;j<B;j++){
      int k=i*B+j;check(bool(getline(file,line)));replace(line.begin(),line.end(),',',' ');istringstream row(line);
      int a0,i0;row>>a0>>i0;check(a0==id&&i0==k);
      interval(row);I zv=interval(row),lv=interval(row);z2[i]=z2[i]+loadScaled(row)/B;loadScaled(row);
      den[k]=loadScaled(row);
      I B0=loadScaled(row),TE=loadScaled(row),Q=loadScaled(row),Qr=loadScaled(row);
      dhi[k]=loadScaled(row);plusD[k]=B0+TE+Qr;negD[k]=Q;
      if(!i){
        yy=yy+zv/B;xx=xx+lv/B;
      }else{
        z[i]=j?hull(z[i],zv):zv;
        if(i!=n-1)l[i]=j?hull(l[i],lv):lv;
      }
      if(i==n-1){
        l[i]=l[i]+lv/B;
      }
    }
 }
 z[0]=yy;l[0]=xx;
}

I G[n+1][n+1];
void primitives(){
 for(int j=0;j<=n;j++){
   I d=j*dx,r=pos(u-d),cor=0;
   if(r.h>0){
     check(r.l>0);
     double val=pow(u.l/r.l,.229);
     I f(val*(1-1e-9),val*(1+1e-9));
     int g=int(log2(val)+.5);

     int h=(1000*g+114)/229;
     auto rhs=ipow(u/r/ldexp(1.,h),229)*ldexp(1.,229*h-1000*g);
     check(ipow(f.l/ldexp(1.,g),1000).h<rhs.l&&ipow(f.h/ldexp(1.,g),1000).l>rhs.h);
     cor=b*sq(r)*f/(q*(2-b));
   }
   for(int i=1;i<=n;i++){
     I t=i*dx,w=(i+j)*dx;
     if(w.h<=u.l)G[j][i]=t*ft[i]*w*ft[i+j]/q;
     else if(t.h<=u.l)G[j][i]=cor+t*ft[i]*(2*t/(2-b)+d/q);
     else G[j][i]=cor+t*w+b*u*(u/(2-b)+d/q);
     check(G[j][i].l>=0 && G[j][i].h<9);
   }
 }
}
// Prefix integrals for an uncertain upper edge S in [L,H].
struct Signed {
 I a,b;
 void put(I coeff,I val){
    a=a+pos(coeff)*val;b=b+pos(0-coeff)*val;
 }
 void raw(I k,double l,double h){
    a.l+=max(0.,k.l)*l;a.h+=max(0.,k.h)*h;b.l+=max(0.,-k.h)*l;b.h+=max(0.,-k.l)*h;
 }
 void fix(){
    a=pos(a+I(-1.e-7,1.e-7));b=pos(b+I(-1.e-7,1.e-7));
 }
 I value()const{return a-b;}
 I difference(const Signed& o,I m)const{
    return m*pos(a-o.a)-m*pos(b-o.b);
 }
};
struct Row{
 Signed y,yz,ef,er,it;
};
vector<Row> tab;
inline I test(int i,int j,int a,int b){return j<=a?I(1):(i>=b?I(0):I(0,1));}
I ih(int i,int j,int a,int b){return test(i,j,a,b);}

struct Series{
 I a,b,c,d;
 void append(Series prev,I f){
   a=prev.a+max(0.,f.l);b=prev.b+max(0.,-f.h);
   c=prev.c+max(0.,f.h);d=prev.d+max(0.,-f.l);
 }
};
struct Pair{Series m,z,l;};
struct Rec{Pair a,b;};
vector<Rec> cumulative;
Pair sums[n+1];
I segment(const Rec &d,const Rec &a,Series Pair::*field){
   auto &u=d.a.*field,&v=a.b.*field,&w=d.b.*field,&x=a.a.*field;
   return pos(I((u.a-v.a).l,(w.c-x.c).h))-pos(I((u.b-v.b).l,(w.d-x.d).h));
}
void build(){
 primitives();pad=1.e-70;
 tab.assign(n*K,Row()); cumulative.resize(n*K);
 for(int i=0;i<n;i++){
   int r=n-1-i;
   Row *rows=&tab[i*K];
   for(int j=0;j<n;j++){
     int k=abs(j-i),lo=max(k-1,0),hi=k+1,t=min(i,j),v=n-1-max(i,j);
     bool near=k<=1;
     I fd=near?I(ft[hi].l,(ft[1]*2/q).h):I(ft[hi].l,ft[lo].h);

     I dw((lo*dx*ft[lo]).l,(hi*dx*ft[hi]).h);
     I es=dx*dw*f[j]*(j>i?I(-2):j<i?I(2):I(-2,2));
     I er=dx*dw*f[n-1-j]*(j>i?I(-1):j<i?I(1):I(-1,1));
     I Z=z[j];
     I FZ=fd*Z;
     if(j==0&&near)FZ=I(-1,1)*sqrtI((2*M[2])*z2[0]);
     int a0=min(t,v),a1=max(t,v);
     I sign=t<v?I(2):v<t?I(-2):I(-2,2);
     I full=pos(I(G[lo][a1].l,G[hi][a1+1].h)-I(G[lo][a0].l,G[hi][a0+1].h));
     I yc=0-sign*dx*FZ,zc=sign*dx*fd;
     check(yc.norm()<9 && zc.norm()<9 && es.norm()<9 && er.norm()<9);
     double gl=G[lo][a0+1].h,gh=G[hi][a0].l;
     if(j==0||j==n-1){
        // End cells have integral bounds. Increase their absolute means
        // for a truncated intersection if sign cannot be used.
        check((zr[0]+sq(ft[1])/A).l>0 && (J/A-I0*ft[1]/sq(A)).h<0);
        if(j==0) check((lr[0]+(2*J/A-2*I0*ft[1]/sq(A))*ft[1]).h<0);
        else check((lr[1]+(J/A-I0*ft[1]/sq(A))*ft[1]).h<0);
     }

     for(int ix=0;ix<K;ix++){
       int a=mesh[ix],b=mesh[min(K-1,ix+1)];
       Row &w=rows[ix];
       double cl=hi<=a,chh=lo<b;

       w.ef.raw(es,cl+(i<a)+(j<a),chh+(i<b)+(j<b));
       w.er.raw(er,cl+(r<a)+(n-1-j<a),chh+(r<b)+(n-1-j<b));
       double wl=max(0.,G[lo][clamp(a,a0,a1)].l-gl)+max(0.,G[lo][clamp(a-hi,a0,a1)].l-gl)+cl*full.l;
       double wh=max(0.,G[hi][clamp(b,a0+1,a1+1)].h-gh)+max(0.,G[hi][clamp(b-lo,a0+1,a1+1)].h-gh)+chh*full.h;
       w.y.raw(yc,wl,wh);w.yz.raw(zc,wl,wh);
     }
   }
   for(int k=0;k<n;k++){
     Pair &p=sums[k+1];p=sums[k];
     if(!k)continue;
     I w=dx*sq(I(ft[k+1].l,ft[max(k-1,1)].h));
     for(int j:{i-k,i+k}){
       if(j<0||j>=n)continue;
       p.m.append(p.m,w);p.z.append(p.z,w*z[j]);p.l.append(p.l,w*l[j]);
     }
   }
   for(int ix=0;ix<K;ix++){
     int a=mesh[ix],b=mesh[min(K-1,ix+1)];
     cumulative[i*K+ix]={sums[a],sums[min(n,b+1)]};
     auto pre=[&](int l,int h){return I(G[r][clamp(l,0,i)].l,G[r+1][clamp(h,0,i+1)].h);};
     I pp=ih(r,r+1,a,b)*pre(n,n)+pre(a,b)+pre(a-r-1,b-r);
     Row &v=rows[ix];v.ef.fix();v.er.fix();v.y.fix();v.yz.fix();
     v.er.put(-1,pp);
     v.it.put(f[r],pp);
   }
 }
}

I energy,coef;
struct Bound{
 int a,d;
 I D,R,lin,endpoint,cost;

};
I mass(int i){if(!i)return 0;return i*dx<u.l?i*dx*sq(ft[i])/p:i*dx+u*s/p;}
I fullY(Signed a){return a.value()/3;}
int L(int a){return mesh[a];}
int H(int a){return mesh[min(a+1,K-1)];}
I diff(int a,int d,int i){return test(i,i+1,L(d),H(d))-test(i,i+1,L(a),H(a));}
I density[N+1],charges[N+1];
void initCost(double m){
 I r=sqrtI(1+I(m));
 I lo=I(1)/(1+r),hi=(1+r+sq(r))/(3*(r+1));
 coef=I(lo.l,hi.h);
 for(int j=0;j<N;j++){
    density[j+1]=density[j]+den[j]/(2*N);
    I rr=sqrtI(1+I(min(m,maxH[j])));
    I ell=I(1)/(1+rr),eu=(1+rr+sq(rr))/(3*(rr+1));
    charges[j+1]=charges[j]+(max((.5-ell).h,(eu-.5).h)*(plusD[j]+negD[j]))/N;
 }
}
Bound probe(int a,int d,double m){
 bool first=(a==0);
 I g=pos(I(mass(L(d)).l,mass(H(d)).h)-I(mass(L(a)).l,mass(H(a)).h));
 I d1=0,di=0;
 for(int i=0;i<n;i++){
   int r=n-1-i;
   I hit=pos(diff(a,d,i));
   I dv=(i?sq(f[i]):M[2]);
   d1=d1+dx*hit*dv*(1+z1-z[r]);
   Row *w=&tab[i*K];
   di=di+dx*w[d].it.difference(w[a].it,coef);
 }
 I dc=(di-I(clow.l,chigh.h)*g)/A;
 I ep=(I(clow.l,chigh.h)-C)*d1;
 I D=0,R=0; I VS=0,WS=0;
 for(int i=0;i<n;i++){
   Row *w=&tab[i*K],&t=w[d],&o=w[a],&all=w[K-1];int r=n-1-i;
   I y=t.y.difference(o.y,coef),yz=t.yz.difference(o.yz,coef);
   I ef=t.ef.difference(o.ef,coef),er=t.er.difference(o.er,coef);
   auto layer=[&](Series Pair::*ptr){
     Rec *p=&cumulative[i*K];
     return first?0-segment(p[K-1],p[d],ptr):segment(p[d],p[a],ptr);
   };
   I k=layer(&Pair::m),kz=layer(&Pair::z),kl=layer(&Pair::l);
   I h=pos(diff(a,d,i)),hr=pos(diff(a,d,r));
   Term v,adj;
   if(first){

     v=k*zz(i)+con(g-A-kz)+(1-h)*PP(i);
     y=y-fullY(all.y);yz=yz-fullY(all.yz);ef=ef-fullY(all.ef);er=er-fullY(all.er);
   }else v=k*zz(i)+con(g-kz)-h*PP(i);
   adj=k*ll(i)+con(y-kl)+yz*zz(i)+ef*FF(i)+er*FF(r)
             +(I(clow.l,chigh.h)*hr+dc-(first?C:I(0)))*PP(r);
   auto normstep=[&](Term x,I &pre){
      I n2=norm2(x),mn=x.c+x.x*M[1]+x.y*M[2];
      I ref=pre;pre=pre+mn*dx;

      auto inv=[&](int j){
        return j*dx<u.l?I(1)/(A-s*mass(j)):I(1);
      };
      I u1=inv(i+1),u0=inv(i);
      I d=max(0.,(u1-u0).h);
      I c0=(!i)?n2*dx:sq(I(ref.norm())+sqrtI(n2)*dx)/(i*dx);
      return u1*n2+c0*d*n;
   };
   D=D+normstep(v,VS);
   R=R+normstep(adj-energy*v,WS);
 }
 I md=sqrtI(dx*D),mr=sqrtI(dx*R);
 I cost=charges[H(d)*B]-charges[L(a)*B];
 I lin=density[L(d)*B]-density[H(a)*B];
 for(int j=L(a)*B;j<H(a)*B;j++)lin=lin-pos(0-den[j])/(2*N);
 for(int j=L(d)*B;j<H(d)*B;j++)lin=lin-pos(0-den[j])/(2*N);
 if(first){
   lin=lin+sl/2;
   I upper=I(120)/1000;
   for(int j=L(d)*B;j<=N-4;j++)upper=upper+(j<H(d)*B?pos(dhi[j]):dhi[j])/N;
   lin=I(max(lin.l,((3*HH-Btrue+2*C-4*errz-upper)/2).l));
   cost=cost+I(.75)*m;
 }
 return {a,d,md,mr,lin,ep,cost};
}
vector<Bound> vals;
void analyze(double m){
 initCost(m);
 vals.clear();
 for(int a=0;a<K-1;a++)if(a!=1){
   if(L(a)*dx>u.h)break;
   for(int d=a;d<K-1;d++){
      if(H(d)*dx<u.l||L(d)*dx>.998)continue;
      if(d==a){ // left and right in the same box: the integral only uses the negative part
         auto v=probe(a,d,m);v.lin=0;
         for(int j=L(d)*B;j<H(d)*B;j++)v.lin=v.lin-pos(0-den[j])/(2*N);
         vals.push_back(v);
      }else vals.push_back(probe(a,d,m));
   }
 }
 // y runs from 0 to the true maximum. Pad with empty layers to M.
 double floor=1.e5;
 int bad=-1;
 const int slabs=48,steps=192;
 for(int j=1;j<=slabs;j++){
    I high=I(m)*j/slabs,low=I(m)*(j-1)/slabs;
    double best=-1e4;
    for(double r:{.8,1.,1.2,1.4,1.6,1.8,2.}){
      double w[steps+1];
      I ex=errz*(1+high)/high,ey=(errl+energy*errz)*(1+high)/high;
      fill_n(w,steps+1,(0-high*.5*(r*sq(ex)+sq(ey)/r)).l);
      for(auto &v:vals){
        I X=v.D+errz*(1+high)/high,Y=v.R+(errl+energy*errz)*(1+high)/high;
        double score=(v.lin+v.endpoint-v.cost-high*.5*(r*sq(X)+sq(Y)/r)).l;
        if(score>=0)continue;
        int first=!v.a?0:max(0,int(((((1+low)/sq(ft[L(v.a)])-1)*steps)/high).l)-1);
        int last=min(steps-1,int(((v.a?maxH[B*L(v.d)]:min(cap0,maxH[B*L(v.d)]))*I(steps)/high).h));
        for(int k=first;k<=last;k++)w[k]=min(w[k],score);
      }
      I z=0;
      for(int k=0;k<steps;k++)z=z+w[k];
      best=max(best,(HH+high*z/steps).l);
    }
    if(best<floor){floor=best;bad=j;}
 }
 cout<<"RESULT "<<id<<" "<<m<<" "<<HH.l<<" "<<bad<<" "<<floor<<endl;
 check(floor>0.0151);
}
int main(int argc,char**argv){
 check(argc>=2&&fegetround()==FE_TONEAREST);
 cout<<setprecision(8);
 int step=argc>2?atoi(argv[2]):16;
 check(step==4||step==8||step==16||step==32);read(argv[1]);
 mesh={0,0,1,2,4,8};
 for(int i=step;i<n;i+=step)if(i>8)mesh.push_back(i);
 for(int i:{n-8,n-4,n-2,n})if(i>mesh.back())mesh.push_back(i);
 K=mesh.size();
 energy=I(id>=76?66:id>=66?68:id>=61?70:71)/100;
 build();
 analyze(cap);
}
