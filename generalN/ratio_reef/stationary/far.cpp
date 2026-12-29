// Terminal moment test for the ratio of the initial and final scales.
#define main previous_main
#include "../../ratio_swell/stationary/check.cpp"
#undef main

I envelope(double right,bool extended){
    if(extended){
        const I theta=U(45,1000),s=U(79,172),r=1-s;
        I D=1024*theta*right;
        I M=fpow(D,79,172);
        require(M.l>4);
        I z=1/fpow(4,172,79);
        return 16*z*(1/(1-2*s)-2/r+1)
            -(1-theta)/D*(sq(M)*(1/(1-2*s)-1)-8*M*(1/r-1));
    }

    const I theta=U(41,1000);
    I D=1600*theta*right;
    I M=fpow(D,23,50);
    require(M.l>4);
    I z=1/fpow(4,50,23);
    return 16*z*(1/(1-2*s)-2/r+1)
        -(1-theta)/D*(sq(M)*(1/(1-2*s)-1)-8*M*(1/r-1));
}
void ratio_box(I u,I f,I target,int depth=0){
    I d=lower(u,f,4)+U(35,100)-target;
    if(d.l>0){++sections;minimum_value=min(minimum_value,d.l);return;}
    if(depth>23){
        cout<<"Unresolved "<<u.l<<" "<<f.l<<" "<<d.l<<endl;
        exit(1);
    }
    if(2*(u.h-u.l)>f.h-f.l){
        double v=(u.l+u.h)*.5;
        ratio_box({u.l,v},f,target,depth+1);
        ratio_box({v,u.h},f,target,depth+1);
    }else{
        double v=(f.l+f.h)*.5;
        ratio_box(u,{f.l,v},target,depth+1);
        ratio_box(u,{v,f.h},target,depth+1);
    }
}
void test_ratio(bool extended){
    require(fegetround()==FE_TONEAREST);
    cout<<setprecision(12);
    require(envelope(.5,extended).h<U(35,100).l);
    cout<<"Upper bound for u <= 1/2: "<<envelope(.5,extended).h<<endl;
    sections=0;minimum_value=1e10;
    for(int i=64;i<128;i++){
        I u(double(i)/128,double(i+1)/128);
        prepare(u,640,4);
        ratio_box(u,{0,1},envelope(u.h,extended));
    }
    cout<<"Upper bound for u <= 1: "<<envelope(1,extended).h<<endl;
    cout<<"Terminal boxes: "<<sections<<" minimum strict margin: "<<minimum_value<<endl;
    cout<<"PASS v / u > "<<(extended?"0.045 (with 1/1024)":"0.041 (with 1/1600)")<<endl;
}
int main(){
    test_ratio(false);
    test_ratio(true);
    return 0;
}
