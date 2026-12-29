// Large-distance exclusion. See depth.md.
#define main previous_main
#include "../../ratio_swell/stationary/check.cpp"
#undef main

// Additional exclusion for d=log F(v) >= 0.39.
const I theta=U(184,1000),Jfloor=U(544,100),Acut=sq(U(189,128));
const I Kfloor=U(45,53),ratio=U(986,1000);
const I floorMass=Kfloor+(Jfloor-1)*ratio*s/r*(1-1/fpow(Acut,27,23));
I meanF,capF;
I mixture(I u,I f,I maxlevel,I tau){
    I a=f*K2,k=u*a,A=1+k,D=1+2*k,t0=mi(theta,a/floorMass);
    I X=ma(f*K1,t0*U(45,151)+(a-t0*K2)*meanF),C=u*X;
    I extra=u.l>=.5?pos(X+B_extra+capF):I(0);
    I bound=1+X+extra;
    I L=mi(L_slope,A);
    bound=bound+(2*X*(1-u)+u+C+2*extra*pos(1+sq(1-u)/2-sq(3-2*u)/6))/D+3*(1-u)/L;
    if(u.l>=.5)bound=bound+u*sq(f)*s/(2-s)/(2*D);
    I c=coeff,R=U(242,100),eps=u/100;
    I log_upper=U(462,100)+pos(2*u-1)/(1-u+eps);
    bound=bound+u*sq(a)*(c+R/log_upper)-R*a*(1-u);
    I tailDen=1+k*(1-tailRatio);
    I n36=(R*(1-u+eps)*2*A/tailDen+c*(A+tailDen))/sq(tailDen);
    I whole=0,partial=0,mass=0,least=0;
    I base=0,minimum=0;
    double minus=0,plus=0;
    for(auto v:cells){
        I cap1=v.tail.h>=1?I(1):mi(1,f/(1-v.tail));
        if(v.l.l>=maxlevel.h)cap1=mi(cap1,t0);
        I t=u*v.w*cap1,U=pos(1-u-t);
        I capq=mi(k*v.tail,u*(K2*t0*v.tail+(a-t0*Kfloor)*pos(v.tail-tau)/(1-tau)));
        I m=A+mi(k,mi(pos(t*(v.l/r-1)),capq+t*(v.l-1)));
        I gain=0;
        if(v.l.l>1){
            I tailRight=v.tail-v.weight/K2;
            I ratio2=s/(2-s)*(1-sq(tailRight)/v.l.h)/sq(K2*(1-tailRight));
            I rem=pos(k-capq);
            gain=3*rem*pos(rem*ratio2-t);
        }
        I L1=mi(u,pos(1-t));
        I direct=((1-t+gain)*v.z+(u-t)*u*(2*v.z+.5)+L1*(1-t/2-L1/2))/m;
        I om=(1-t)*(1.5/L+(v.z-1)/m);
        I om2=1.5/L*u*U+.5*sq(u)/D*mi(1,(1-u)/(ma(u,.25)*v.w));
        I cost=direct+2*(U*om+om2)/m+I(plus)/(2*v.z);
        I c1=((1-t)*(1+2*U/m)+2*u*(u-t)+gain)/m;
        plus=dn(plus+(v.width*c1).l);
        I den=A-capq;
        I n=(R*(1-u+eps)*2*A/den+c*(A+den))/sq(den);
        minus=up(minus+(n*v.width).h);
        I y=cost-minus;
        whole=whole+v.weight*(y-::U(14,1000)*pos(y));
        if(v.l.h<=sq(I(189./128)).h)base=base+v.weight*(y-::U(14,1000)*pos(y));
        if(v.l.l<maxlevel.h){
            minimum=mi(minimum,y);
            mass=mass+v.weight;
            partial=partial+v.weight*y;
            least=mi(least,partial/mass);
        }
    }
    I tailK=U(79,93),tailV=U(79,14);
    I g0=U(999,1000)*(1+2*sq(u))/(A+U(1,100));
    whole=whole-tailK/root(36,93,79)*minus-n36*(tailV-tailK)/root(36,14,79)
        +g0*U(90,61)/root(36,61,90);
    I weak=a*least+t0*mi(0,whole-Kfloor*least);
    I strong=a*minimum+t0*mi(0,whole+(Jfloor-1)*base-floorMass*minimum);
    return bound+ma(weak,strong);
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
    I ex=1,ey=1;
    for(int j=16;j>0;j--){
        ex=1+U(39,23)*ex/j;
        ey=1+U(78,100)*ey/j;
    }
    require(ex.l>Jfloor.h&&ey.l>Acut.h&&(theta*Jfloor).l>1);
    require(U(79,172).l>U(45927,100000).h);
    require((theta/root(36,50,23)).h<U(1,1000).l);
    require((theta/root(36,27,23)/r).h<U(1,100).l);
    sections=0;minimum_value=1.e10;
    for(int i=0;i<128;i++){
        I u(double(i)/128,double(i+1)/128);
        I D=100*theta*u.h;
        if(D.h<Jfloor.l)continue;
        I X=fpow(ma(1,D),23,50),tau=1/fpow(ma(1,D),27,50);
        I f((floorMass/(8*s/r)).l,(1-(1-theta)*tau).h);
        meanF=(b/p)*(1-1/fpow(D,77,100))/(s/r*(1-tau));
        capF=0;
        if(u.l>=.5&&((1-u.h)/I(u.h)).l>(1/D).h)
            capF=(1-theta)*b/p/fpow(D,77,100);
        prepare(u,640,1);
        terminal_box(u,f,X,tau);
    }
    cout<<"PASS log F(v) < 0.39"<<" boxes "<<sections<<" minimum terminal margin "<<minimum_value<<endl;
}
int main(){
    require(fegetround()==FE_TONEAREST);
    cout<<setprecision(12);
    terminal();
    return 0;
}
