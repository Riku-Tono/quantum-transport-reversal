// Cell enclosures for the two trial solutions and the first variation.
#define main hidden_sums_main
#include "sums.cpp"
#undef main
#include <array>
#include <string>
using namespace std;
constexpr int N=2048;
constexpr double h=1./N;
double hi(R x){return -R(-x.x,x.r).low();}
R hull(R x,R y){
    double r=max(hi(x),hi(y)),l=min(x.low(),y.low());
    return add(.5*(r+l),.5*(r-l));
}
R dyad(int i){return R((i+.5)*h,.5*h);}
R mon(R x, int j){
    if(j==0)return 1;
    R z=sqr(invb(x)),v=x*z;
    if(j==1)return v;
    v=v*z;
    for(int k=2;k<j;k++)v=v*(x*z);
    return v;
}
R expj(int j){return j*a-(j>=2);}
R onepoly(const Polynomial& p,int j,R x,R y){
    R m=(x+y)/2;
    R e=expj(j);
    R l=mon(x,j),r=mon(y,j);
    R z=mon(m,j)*p.eval(m),span=0;
    R raw=0,der=0;
    for(int k=0;k<int(p.c.size());k++){
        raw=raw+p.c[k]*hull(l,r);
        if(x.x!=0)der=der+p.c[k]*(e+k)*hull(l/x,r/y);
        l=l*x;r=r*y;
    }
    if(x.x==0)return raw;
    z.r+=(der*(y-x)/2).top();z.r=z.r*1.0000000001+1.e-250;
    return z.r<raw.r?z:raw;
}
R regtrial(const Trial& t,R x,R y,R xr,R yr){
    R v=onepoly(t.p,0,x,y);
    for(int j=0;j<int(t.v[0].size());j++){
        v=v+onepoly(t.v[0][j],j+1,x,y)+onepoly(t.v[1][j],j+1,yr,xr);
    }
    return v;
}
R meanreg(const vector<Trial>& v){
    auto integral=[](const Polynomial& p,int j){
        R t=0;
        for(int k=0;k<int(p.c.size());k++)t=t+p.c[k]/(expj(j)+(k+1));
        return t;
    };
    R out=0;
    for(int i=0;i<int(v.size());i++){
        auto &p=v[i];R a0=integral(p.p,0);
        for(auto &u0:p.v)for(int j=0;j<int(u0.size());j++)a0=a0+integral(u0[j],j+1);
        out=out+a0*(pieces[i+1]-pieces[i])/M;
    }
    return out;
}
array<R,N> fx,p,z,lam,zz,ll,xavg,zreg,lreg;
R z1,c0,normz,norml,zeroz,zerol,lastl,zzero,zerozf,zerovl,moms[5];
R fk(int i){return 1LL*i*M>=1LL*U*N?R(1):F(R(i*h));}
R powerpoly(R v[],R w[]){
    R val=0;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)val=val+v[i]*w[j]*moms[i+j];
    return val;
}

constexpr int EARLY=12;
R vz[EARLY],vl[EARLY],v2[EARLY],vzl[EARLY],l2[EARLY];
bool good[EARLY];
void integrate_early(R mz,R ml){
    R width=R(pieces[1])/M;
    check(width.low()>EARLY*h&&1-u.x>EARLY*h);
    for(int i=0;i<EARLY;i++){
        vz[i]=vl[i]=v2[i]=vzl[i]=l2[i]=0;
        int steps=(i==0?174:16);
        for(int j=0;j<steps;j++){
            double x,y;
            if(i==0){
                // Each binary octave is split in two plus a final origin cell.
                int k=j/2;
                y=ldexp(h*(j%2==0?1.:.75),-k);
                x=j==steps-1?0.:ldexp(h*(j%2==0?.75:.5),-k);
            }else {
                x=h*(i+j/16.);y=h*(i+(j+1)/16.);
            }
            R X=x/width,Y=y/width;
            R z0=regtrial(polys[0],X,Y,1-X,1-Y)-mz;
            R l0=regtrial(adjs[0],X,Y,1-X,1-Y)-ml+JJ/A-I0/sqr(A);
            R v[]={z0,0,1/A},w[]={l0,2*JJ/A,R(-2)*I0/sqr(A)};
            R m[5];
            m[0]=R(y-x)*N;
            R fx0=x==0?R():F(x),fy0=F(y),g1=x,g2=y;
            for(int k=1;k<=4;k++){
                g1=g1*fx0;g2=g2*fy0;
                m[k]=(g2-g1)*N/(1-k*exponent_b);
            }
            for(int k=0;k<3;k++){
                vz[i]=vz[i]+v[k]*m[k];vl[i]=vl[i]+w[k]*m[k];
                for(int o=0;o<3;o++){
                    v2[i]=v2[i]+v[k]*v[o]*m[k+o];
                    vzl[i]=vzl[i]+v[k]*w[o]*m[k+o];
                    l2[i]=l2[i]+w[k]*w[o]*m[k+o];
                }
            }
        }
        good[i]=i==0||(z[i].low()>0&&hi(lam[i])<0);
    }
    z[0]=vz[0];lam[0]=vl[0];zerovl=vzl[0];
    for(int i=0;i<EARLY;i++){
        zz[i]=v2[i];ll[i]=l2[i];
    }
    normz=norml=0;
    for(int i=0;i<N;i++){normz=normz+h*zz[i];norml=norml+h*ll[i];}
}
void fields(R err){
    R mz=meanreg(polys)+1,ml=meanreg(adjs)+3*JJ*(1+exponent_b*u/q)/A-3*I0/A;
    R z1raw=polys.back().eval(1,0)+R(1)/A-mz;
    z1=z1raw-err;
    R fp=fk(1);
    for(int i=0;i<=4;i++)moms[i]=i==0?R(1):moms[i-1]*(1-(i-1)*exponent_b)*fp/(1-i*exponent_b);
    for(int i=0;i<N;i++){
        bool first=true;
        R zv,lv;
        long long X=1LL*i*M,Y=X+M;
        for(int j=0;j<3;j++){
            long long L=1LL*pieces[j]*N,H=1LL*pieces[j+1]*N;
            auto t=max(X,L),w=min(Y,H);
            if(w<=t)continue;
            R x=R(double(t-L))/double(H-L),y=R(double(w-L))/double(H-L);
            R xr=R(double(H-t))/double(H-L),yr=R(double(H-w))/double(H-L);
            R a0=regtrial(polys[j],x,y,xr,yr),b0=regtrial(adjs[j],x,y,xr,yr);
            zv=first?a0:hull(zv,a0);lv=first?b0:hull(lv,b0);
            first=false;
        }
        check(!first);
        zreg[i]=zv-mz;lreg[i]=lv-ml;
        fx[i]=i==0?moms[1]:hull(fk(i),fk(i+1));
        p[i]=i==0?moms[2]:sqr(fx[i]);
    }
    normz=norml=0;
    for(int i=0;i<N;i++){
        int ir=N-i-1;
        R z0=zreg[i]+p[i]/A;
        R l0=lreg[i]+JJ*(2*fx[i]+fx[ir])/A-I0*(2*p[i]+p[ir])/sqr(A);
        z[i]=z0;lam[i]=l0;zz[i]=sqr(z0);ll[i]=sqr(l0);
        if(i==0){
            zeroz=zreg[i];zerol=lreg[i]+JJ/A-I0/sqr(A);
            R v[]={zeroz,0,1/A},w[]={zerol,2*JJ/A,R(-2)*I0/sqr(A)};
            zz[i]=powerpoly(v,v);ll[i]=powerpoly(w,w);
            zerovl=powerpoly(v,w);
            zerozf=zeroz*moms[1]+moms[3]/A;
            zzero=zeroz+sqr(fp)/A;
        }
        if(ir==0){
            lastl=lreg[i]+2*JJ/A-2*I0/sqr(A);
            R w[]={lastl,JJ/A,R(-1)*I0/sqr(A)};
            ll[i]=powerpoly(w,w);
        }
        normz=normz+h*zz[i]; norml=norml+h*ll[i];
    }
    integrate_early(mz,ml);
    check(hi(z[0])<100 && z[1].low()>0);check(zzero.low()>0 && normz.top()<6 && norml.top()<10);
    check(hi(zerol+2*(JJ/A-I0*fp/sqr(A))*fp)<0);
    check((JJ/A-I0*fp/sqr(A)).top()<10 && hi(JJ/A-I0*fp/sqr(A))<0);
}
long long lo6(R x){return (long long)floor((x*M).low());}
long long hi6(R x){return (long long)ceil(hi(x*M));}
void pairout(R x){cout<<","<<lo6(x)<<","<<hi6(x);}
struct Drow{
    double J=0,T=0,Q=0,Rm=0,High=0;
    Drow operator+(Drow a)const{return {J+a.J,T+a.T,Q+a.Q,Rm+a.Rm,High+a.High};}
    Drow singular(Drow a)const{
        Drow r=both(a);
        r.High=r.T=T+a.T;
        r.High+=r.Rm;
        return r;
    }
    Drow safe()const{return {min(J,0.),T,Q,Rm,max(High,0.)};}
    Drow both(Drow a)const{return {min(J,a.J),max(T,a.T),max(Q,a.Q),max(Rm,a.Rm),max(High,a.High)};}
};
array<Drow,N> D;
array<double,N> Blower,Bupper,highsingle;
array<R,N> fv,yvalue;
array<R,N+1> csum;
Drow tri(int i,int j,double upper,double qp,double qm,double qlo){
    int k=i+j;
    R t=dyad(j),d=dyad(i);
    R yp=yvalue[j],yw=yvalue[k];
    R yw2=k==N-1?yw:hull(yw,yvalue[k+1]);
    R f=fx[i]*fx[j]*(k==N-1?fx[k]:hull(fx[k],fx[k+1]));
    R linear=z[N-i-1]-z1;
    R all=(2*t+d)*(linear-upper)+d*(yp-yw2);
    double low=(all*f).low();
    // Upper absolute values for T and E, handling the first and last cells.
    R a0=2*t+d;
    R e0;
    if(j==0){
        R mix=2*zerozf+fx[0]*R((z[N-1]+yw2).top());
        e0=d*fx[i]*hull(fx[k],fx[k+1])*R(mix.top());
    }else if(k>=N-2){
        R rest=yp-2*hull(z[N-2],z[N-1]);
        e0=f*d*(R(rest.top())+R(z[0].top()+z[1].top(),1.e-10));
    }else e0=f*d*R((yp-yw2).top());
    double te=(f*a0*R(linear.top())+e0).top();
    // Enclose the *sum* of the direct contributions before taking the absolute value.
    double qplus=(f*a0*qp).top(), qminus=(f*a0*qm).top();
    double thigh=hi(R(te)+f*a0*(R(qm)-qlo));
    if(i>=1&&j>=1&&k<N-2) {
         R alt=(a0*(linear+R(qm)-qlo)+d*(yp-yw2))*f;
         thigh=min(thigh,hi(alt));
         return {low,max(abs(low),abs(thigh)),0,0,thigh};
    }
    return {low,te,qplus,qminus,thigh};
}
void density(){
    for(int i=0;i<N;i++){
        int ir=N-i-1;
        R zp=i==0?zzero:z[i],zr=ir==0?zzero:z[ir];
        yvalue[i]=2*zp-zr;
        D[i]={};
    }
    vector<Drow> last(N);
    for(int i=0;i<N-1;i++){
        int n=N-i;
        R cross=0;
        if(i>0){
            csum[0]=0;
            for(int j=0;j<n-1;j++){
                R zy=hull(z[i+j],z[i+j+1]);
                R diff=z[j]-zy;
                R C=j<EARLY&&good[j]?v2[j]-2*vz[j]*zy+sqr(zy):sqr(diff);
                csum[j+1]=csum[j]+C;
                if(j<n-2&&n>=4){
                    R ly=hull(lam[i+j],lam[i+j+1]);
                    cross=cross+(j<EARLY&&good[j]?vzl[j]-vz[j]*ly-vl[j]*zy+zy*ly:diff*(lam[j]-ly));
                }
            }
            csum[n]=csum[n-1]+sqr(z[n-1]-z[N-1]);
            if(n>=4&&i>=2){
                R dif=hull(z[n-2],z[n-1])-hull(z[N-2],z[N-1]);
                double l0=(R(lastl.top())+JJ*fx[0]/A+I0*p[0]/sqr(A)).top();
                R e=dif.top()*(2*hull(lam[n-2],lam[n-1]).top()+lam[N-2].top()+l0);
                R cl=(cross-e-1.e-9)*h;cross=(cross+e+1.e-9)*h;
                R B=fx[i]*fx[N-i-1];
                R row=B+2*p[i]*(lam[i]-c0*(z[N-i-1]-1-z1)-R(hi(cross)));
                highsingle[i]=hi(B+2*p[i]*(lam[i]-c0*(z[N-i-1]-1-z1)-R(cl.low()))); Blower[i]=row.low();Bupper[i]=hi(B);
            }
        }
        vector<Drow> next(n);
        for(int j=0;j<n;j++){
            if(i+j<1||i>N-3||j>N-3)continue;
            double bound=(4*normz).top(),qp=bound,qm=bound;
            if(i){
                int r0=min(j+1,n-j),r1=max(j+1,n-j);
                double sub=r1<n-1?max(0.,(csum[n-1]-csum[r1]).low()):0.;
                bound=min(bound,hi((csum[r0]-sub)*h));
                qp=min(qp,(csum[n-j]*h).top());
                qm=min(qm,((csum[n]-csum[j])*h).top());
            }
            double qlo=i&&n-j>2?max(0.,(csum[n-j-2]*h).low()):0.;
            auto v=tri(i,j,bound,qp,qm,qlo);
            check(max({abs(v.J),v.T,v.Q,v.Rm,abs(v.High)})<100000.); if(i+j==N-1)v=v.safe();
            next[j]=v;
            D[i]=D[i]+v;
            D[j]=D[j]+v;
        }
        // For a fixed w in cell k, the first k-1 full d cells require j=k-i-1 or k-i.
        for(int j=1;j+1<n;j++)if(i+j+1<=N-4)
            D[i+j+1]=D[i+j+1]+next[j].both(next[j+1]);
        if(i>=2&&i<=N-4)D[i]=D[i]+last[0].singular(next[0])+last[1].safe();
        last.swap(next);
    }
}
void table(int id){
    int degree0,depth,nf; long long iw;
    cin>>U>>degree0>>depth>>nf>>iw;
    I0=R(double(iw))/1.e15;
    pieces={0,U,M-U,M};
    sort(pieces.begin(),pieces.end());
    for (auto tab:{&polys,&adjs}){
        tab->clear();tab->resize(pieces.size()-1);
        for(auto &p:*tab)p.read(degree0,depth,nf);
    }
    check(cin.good());
    u=R(U)/M;ub=1/invb(u);A=1+s*u/a;
    JJ=R(.5)+u*u*s/(2*(2-s));
    // Integral of T and endpoint correction from certified quadrature.
    long long diff_min,diff_max;
    cin>>diff_min>>diff_max;
    check(bool(cin));
    c0=(I0+R(0,1e-8))/A;
    fields(hull(R(double(diff_min))/1.e9,R(double(diff_max))/1.e9));
    density();
    cout<<id<<","<<U;
    pairout(A);pairout(z1);
    cout<<","<<hi6(normz)<<","<<hi6(norml);
    for(int i=1;i<N/1024;i++){zeroz=hull(zeroz,zreg[i]);zerol=hull(zerol,lreg[i]+JJ/A-I0/sqr(A));lastl=hull(lastl,lreg[N-i-1]+2*JJ/A-2*I0/sqr(A));}
    pairout(zeroz);pairout(zerol);pairout(lastl);
    cout<<","<<iw<<endl;
    for(int i=0;i<N;i++){
        cout<<id<<","<<i;
        pairout(fx[i]);pairout(z[i]);pairout(lam[i]);
        cout<<","<<hi6(zz[i])<<","<<hi6(ll[i]);
        if(i>=2&&i<=N-4){
            auto w=D[i];
            check(max({abs(w.J),w.T,w.Q,w.Rm})<1.e9);
            cout<<","<<lo6(R(Blower[i])+R(w.J*h,.000001))<<","<<hi6(R(Bupper[i]))
                <<","<<hi6(R(w.T*h,.000001))<<","<<hi6(R(w.Q*h,.000001))<<","<<hi6(R(w.Rm*h,.000001))<<","<<hi6(R(highsingle[i])+R(w.High*h,.000001));
        }else cout<<",0,0,0,0,0,0";
        cout<<'\n';
    }
}
int main(){
    check(fegetround()==FE_TONEAREST);
    prepare();
    int id;
    try{while(cin>>id)table(id);}catch(exception &e){cerr<<"at "<<id<<" "<<e.what()<<endl;return 1;}
}
