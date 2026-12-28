"""Certified signs for four breakpoints at the same exponent and size."""
from clipped import (R, b0, b, s, a, q, u0, u, C, A, M4, width, reference, calculate,
                     outer_step, outer_n, inner_step, inner_n)

def require(condition,name):
    if not condition:
        raise ArithmeticError(name)

def verify_constants():
    strip=R("2.4")
    require((strip/2).cos()>R(1)/3,"strip")
    def trap(bound,step):
        return 2*bound/((2*R.pi()*strip/step).exp()-1)
    def tail(bound,g,limit):
        rate=1-g
        return 4*bound*(-rate*limit).exp()/rate
    inner=trap(10**12,inner_step)+tail(4000,s,inner_n*inner_step)
    outer=trap(10**21,outer_step)
    res=outer+tail(4*10**18,R(0),outer_n*outer_step)
    value=outer+tail(2*10**4,3*b,outer_n*outer_step)
    direct=outer+tail(8,b,outer_n*outer_step)
    print("strip+tail (inner, residual, value, I)",*(v.str(9) for v in (inner,res,value,direct)))
    require(inner<R("4e-17") and res<R("7e-28") and value<R("2e-13") and direct<R("7e-28"),"quadrature")
    require(all(w>R(".33") for w in width),"width")
    require((2/R(".33"))**(2*s)*(outer_step+1/(1-2*s)+1)<100,"moment")
    require(R("0.22963")<b<R("0.22964") and R(".666")<u<R(".667"),"range")
    require(C<R("1.1") and 1<A<2 and M4<20,"masses")

def main():
    n=1500
    print("b =",b0,"u =",u0,"m = 2^",n,flush=True)
    verify_constants()
    d2,d1,h=calculate(progress=True)
    eps=((abs(d2).abs_upper().sqrt()+R("4e-16"))**2+R("7e-28")).sqrt()
    endpoint=abs(d1).abs_upper()+R("4e-17")
    error=(C**3/q)*((endpoint+M4.sqrt()*eps)/(A*q)+
                     4*eps/a.sqrt()+eps*(2*(M4-A*A).sqrt()+eps))
    exact=h+R(0,error+R("4e-13"))
    transfer=427704*R(2)**(-n*(R(1)/2-s))
    finite=exact+R(0,transfer)
    print("residual",eps.str(9),"endpoint",endpoint.str(9))
    print("variational error",error.str(9),"transfer",transfer.str(9))
    for name,interval in (("H",exact),("K",2*exact/A**2),("H_m",finite)):
        print(name,"lower",interval.lower().str(14),"upper",interval.upper().str(14))
    require(finite>R("1e-12") if reference else finite<-R("1e-11"),"sign")
    print("PASS", "positive" if reference else "negative")

if __name__=="__main__":
    main()
