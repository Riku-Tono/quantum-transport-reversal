// First switching test. See README.md.
#define main previous_main
#include "../../ratio_swell/stationary/check.cpp"
#undef main

I sqrtbound(I a){
    require(a.h>0);
    double y=sqrt(a.h)*(1+1e-10);
    require(sq(I(y)).l>a.h);
    return {0,y};
}
I unitpow(double a,int n,int d){
    if(a==0)return 0;
    return 1/fpow(ma(1,1/I(a)),n,d);
}
void static_checks(){
    I w=0;
    for(int i=0;i<256;i++){
        I x=unitpow((i+1.)/256,77,100);
        I lo=unitpow(i/256.,77,100);
        I d=unitpow((256-i)/256.,77,100);
        w=ma(w,sq(d)/(2*sq(p))+x/p-lo*(i/256.)/(1+p));
    }
    require(w.h<1);
    cout<<"H(d) upper bound "<<w.h<<endl;
    require((p-b/(2*sq(p))).l>U(575,1000).h);
    require(root(1024,23,100).h<5);
    require((U(109,25)*U(2296,10000)).l>1);
    const I t=U(1,100), aq=1/root(100,77,100);
    require((fpow(1/(1-t),23,100)*(1+t)).h<U(102,100).l);
    require((fpow(1/(1-t),23,100)).h<U(101,100).l);
    require((fpow(1/(1-2*t),23,100)).h<U(101,100).l);
    require((1/p*(2*t/r+1/(1+r))).h<1);
    require((sq(U(101,100))*(1+t)/p).h<1.5);
    require((1/root(10,27,50)/r).h<U(536,1000).l);
    I massive=1/U(816,10000)-1/r;
    I nested=1/U(816,10000)-2/r+1;
    require((nested/root(10,51,625)).l>U(78,10).h);
    for(I q:{p,I(1)}){
        I ratio=(1/(1-2*s+q)-1/(1-2*U(2296,10000)+q));
        require((ratio/mi(massive,nested)).h<(q.l==1?.1:.15));
    }
    require((s/(2*r-s)).h<.75);
    require((sq(U(1415,1000))).l>2);
}
long long total_count=0;
double worst=-1e10;
void first(I M,I f,int level=0){
    I X=sq(M),X2=sq(X),a=mi(U(1,100),1/fpow(M,100,23));
    I aq=1/fpow(1/a,77,100);
    I u=mi(1,a*fpow(M,109,25)/U(45,1000));
    I kmax=mi(s/r,s/r*(u*(1-1/fpow(M,54,23))+a*X));
    I k=f*kmax,A=1+k, I0=.5+U(525,1000)*k;
    I J=.5+mi(U(15,100)*sq(u),k/2),B=A/2;
    I D=A+a*(X/r-1),D1=A+a*(U(536,1000)*X-U(1,10)),E=ma(1,A-a*X*s/r);
    I P1=M/p,P2=X/r,P3=X*M/(1-3*b),P4=X2/(1-2*s),P1lo=M/(1-U(2296,10000));
    I T=P3/E+(1-1/E)*P1*P2;
    I V1=mi(11.5*k,u*(1/(1-2*s)-2/r+1)
           -(u/fpow(M,100,23)-a)*(X2*(1/(1-2*s)-1)-2*X*(1/r-1)));
    I Z2=mi(V1-sq(k),V1/sq(A)+sq(k)*(1.5*(sq(A)+A+1)/sq(A)-1));
    I bigZ=Z2+sq(k);
    I pos_terms=2*J*(T-P1lo)+4*J*T+(U(101,100)+(1+U(13,10)/(1-a)+U(13,10)*(1+3*aq))*k)*P1
        +2*(B+U(102,100)*a*P1)*P2;
    I rest=(aq*a*(2*P3+U(101,100)*k*P1)+1.5*a*sqrtbound(bigZ*(V1+2*k+1))
            +U(13,10)*sq(2*k/(1-a))*a+(1+3*aq)*bigZ*aq/p)*P1;
    I row=I0-2*J*a*P1-U(15,100)*aq-U(4,10)*a;
    I center=4*row*X2*((1/U(816,10000)-1/r)/sq(D)
             +U(78,10)*(1/sq(D1)-1/sq(D)));
    I side=4*U(118,100)*P2*(a*P2+k*(1-1/D));
    I local=sq(P2-1)+(P4-sq(P2))/sq(E);
    I mix=4*U(82,100)*U(1415,1000)*P2*sqrtbound(Z2*a*local);
    I ans=(pos_terms+rest-center+side+mix)/X2;
    if(ans.h<-.01&&row.l>0){
        ++total_count;worst=max(worst,ans.h);return;
    }
    if(level>=34){
        cout<<"unresolved "<<M.l<<" "<<f.l<<" "<<ans.h<<" "<<k.h<<endl;
        exit(1);
    }
    if((M.h-M.l)/M.l>(f.h-f.l)){
        double c=.5*(M.l+M.h);
        first({M.l,c},f,level+1);first({c,M.h},f,level+1);
    }else{
        double c=.5*(f.l+f.h);
        first(M,{f.l,c},level+1);first(M,{c,f.h},level+1);
    }
}
const I theta=U(1,8);
I mixture(I u,I f,I maxlevel,I tau){
    I a=f*K2,k=u*a,A=1+k,D=1+2*k,X=f*K1,C=u*X;
    I bound=1+X+(u.l>=.5?pos(X+B_extra):I(0));
    I L=mi(L_slope,A);
    bound=bound+(2*X*(1-u)+u+(1-u/2)*C)/D+3*(1-u)/L;
    I c=coeff,R=U(242,100),eps=u/100;
    I log_upper=U(462,100)+pos(2*u-1)/(1-u+eps);
    bound=bound+u*sq(a)*(c+R/log_upper)-R*a*(1-u);
    I tailDen=1+k*(1-tailRatio);
    I n36=(R*(1-u+eps)*2*A/tailDen+c*(A+tailDen))/sq(tailDen);
    I whole=0,partial=0,mass=0,least=0;
    double minus=0,plus=0;
    for(auto v:cells){
        I cap1=v.tail.h>=1?I(1):mi(1,f/(1-v.tail));
        if(v.l.l>=maxlevel.h)cap1=mi(cap1,theta);
        I t=u*v.w*cap1,U=pos(1-u-t);
        I m=A+mi(k,pos(t*(v.l/r-1)));
        I L1=mi(u,pos(1-t));
        I direct=((1-t)*v.z+(u-t)*u*(2*v.z+.5)+L1*(1-t/2-L1/2))/m;
        I om=(1-t)*(1.5/L+(v.z-1)/m);
        I om2=1.5/L*u*U+.5*sq(u)/D*mi(1,(1-u)/(ma(u,.25)*v.w));
        I cost=direct+2*(U*om+om2)/m+I(plus)/(2*v.z);
        I c1=((1-t)*(1+2*U/m)+2*u*(u-t))/m;
        plus=dn(plus+(v.width*c1).l);
        I den=A-mi(k*v.tail,u*K2*(v.tail-(1-theta)*mi(tau,v.tail)));
        I n=(R*(1-u+eps)*2*A/den+c*(A+den))/sq(den);
        minus=up(minus+(n*v.width).h);
        I y=cost-minus;
        whole=whole+v.weight*(y-::U(14,1000)*pos(y));
        if(v.l.l<maxlevel.h){
            mass=mass+v.weight;
            partial=partial+v.weight*y;
            least=mi(least,partial/mass);
        }
    }
    whole=whole-K2*tailRatio*minus-n36*(s/(1-2*s)-K2)/root(36,4,23);
    return bound+a*least+theta*mi(0,whole-U(45,53)*least);
}
void terminal_box(I u,I f,I X,I tau,int level=0){
    I result=mixture(u,f,X,tau);
    if(result.l>0){
        ++sections;minimum_value=min(minimum_value,result.l);return;
    }
    if(level>=24){
        cout<<"terminal unresolved "<<u.l<<" "<<f.l<<" "<<result.l<<endl;
        exit(1);
    }
    if(2*(u.h-u.l)>f.h-f.l){
        double v=(u.l+u.h)*.5;
        terminal_box({u.l,v},f,X,tau,level+1);
        terminal_box({v,u.h},f,X,tau,level+1);
    }else{
        double v=(f.l+f.h)*.5;
        terminal_box(u,{f.l,v},X,tau,level+1);
        terminal_box(u,{v,f.h},X,tau,level+1);
    }
}
void terminal(){
    require((U(45,98)).h<U(4592,10000).l);
    require((1/root(36,4,1035)).l>U(986,1000).h);
    sections=0;minimum_value=1.e10;
    for(int i=0;i<128;i++){
        I u(double(i)/128,double(i+1)/128);
        I D=100*theta*u.h;
        if(D.h<1)continue;
        I X=fpow(ma(1,D),23,50),tau=1/fpow(ma(1,D),27,50);
        I f(0,(1-(1-theta)*tau).h);
        prepare(u,640,1);
        terminal_box(u,f,X,tau);
    }
    cout<<"PASS v/u > "<<theta.h<<" boxes "<<sections<<" minimum terminal margin "<<minimum_value<<endl;
}
int main(){
    require(fegetround()==FE_TONEAREST);
    cout<<setprecision(12);
    static_checks();
    first({1,5},{0,1});
    cout<<"PASS a > 1/100, boxes "<<total_count<<" maximum S/(a M^4) "<<worst<<endl;
    terminal();
    return 0;
}
