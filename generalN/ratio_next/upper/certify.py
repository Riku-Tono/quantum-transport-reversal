"""Run the finite Arb calculation and bound the true continuum and discrete signs."""
from profile import R,Q,b,s,a,q,C,A,M4,calculate,sharp,b0

def require(valid,message):
    if not valid:
        raise ArithmeticError(message)

def quadrature_constants():
    strip=R("2.4")
    require((strip/2).cos()>R(1)/3,"strip")
    def trap(bound,step):
        return 2*bound/((2*R.pi()*strip/step).exp()-1)
    def tail(bound,exponent,limit):
        rate=1-exponent
        return 4*bound*(-rate*limit).exp()/rate
    inner=trap(10**9,R(".3"))+tail(2000,s,R("73.5"))
    outer=trap(10**15,R(".19"))
    res=outer+tail(4*10**12,R(0),100)
    value=outer+tail(10**4,3*b,100)
    print("strip+tail",inner.str(8),res.str(8),value.str(8))
    require(inner<R("1e-12") and res<R("1e-18") and value<R("1e-8"),"quadrature")
    # The positive quadrature norm squared of x^{-s} is <100.
    require(2**(2*s)*3**(2*s)*(R(".19")+1/(1-2*s)+1)<100,"rough moment")
    require(C<R("1.1") and 1<A<2 and M4<20,"masses")

def main():
    exponent_m, margin = (1024,R("0.00000065")) if sharp else (850,R("0.000017"))
    print("b =",b0, "m = 2^",exponent_m,flush=True)
    require(R("0.22963")<b<R("0.22964"),"range")
    quadrature_constants()
    d2,d1,h=calculate(progress=True)
    require(d2<R("1e-15") and abs(d1)<R("1e-8"),"residual samples")
    eps=((abs(d2).abs_upper().sqrt()+R("1e-11"))**2+R("1e-18")).sqrt()
    endpoint=abs(d1).abs_upper()+R("1e-12")
    error=(C**3/q)*((endpoint+M4.sqrt()*eps)/(A*q)+
                     4*eps/a.sqrt()+eps*(2*(M4-A*A).sqrt()+eps))
    # 1e-8 outer + 1e-8 for replacing the inner integrals
    real=h+R(0,error+R("2e-8"))
    print("residual",eps.str(8),"endpoint",endpoint.str(8))
    print("variational error",error.str(8))
    K=2*real/A**2
    print("H bounds",real.lower().str(13),real.upper().str(13))
    print("K bounds",K.lower().str(13),K.upper().str(13))
    require(real < -margin,"continuum sign")
    exponent=R(1)/2-s
    transfer=427704*R(2)**(-exponent_m*exponent)
    print("transfer",transfer.str(8))
    require(transfer<margin,"finite sign")
    print("H_h upper",(real+transfer).upper().str(13))
    print("PASS for b={}, m=2^{} and N=m+1".format("0.22963486" if sharp else "0.229635",exponent_m))

if __name__=="__main__":
    main()
