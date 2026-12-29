"""Check the amplitude criterion and the end corrections using fractions only."""
from fractions import Fraction as Q
def need(test, term):
    if not test: raise ArithmeticError(term)

def main():
    M=Q('11.5')
    p=M*M
    a=Q('.54')
    x=Q(1,32768)
    need(M**100*x**23>1 and 181**2*x<1, "amplitude implies small x")
    for A in (Q(10,9),1/a):
        need((1+Q('.45')*A)**2*Q('.77')**2<Q('1.5')**2*a*A, "I/A")
    need(x**54<(Q('.007')*a)**100 and 1/a+Q('.007')<Q('1.86'),"row mass")
    need(x**77<(Q('.007')/20)**100,"W row")
    K=Q('4.3')
    need(x**8<(K*K*Q('.08')-1)**100,"kernel")
    need(K*Q('2.5')<11 and Q('1.3')**2*Q('2.6')*Q('2.5')**2<Q('5.25')**2,"integrals")
    need((1-x)*Q('2.51')**2>Q('2.5')**2 and (1-x)**23*2**100>1,"far endpoint")
    need(2*Q('.443')*(1-Q('1.86')/p)/Q('1.01')>Q('.86'), "negative term")
    g=Q('.0203')
    need(Q('3.54')**2>Q('12.5') and (Q('3.54')+11/p)/181<g, "difference")
    need((Q('1.01')*Q('8.04'))**2*((K/p)**2+2*g*g+2*g*K/p)<Q('.46')**2,"paired adjoint")
    need((Q('14.5')+Q('1.3')*M+Q('1.86')*Q('.605'))/p<Q('.232'),"other terms")
    direct=(2*2*(Q('2.51')+Q('6.25'))+x*30
            +2*(10+Q('12.5'))+x*(20+2*Q('2.51'))+2*(10+Q('12.5'))+10+2)
    need(direct<140,"three directions")
    need((Q('1.86')*140+Q('1.01')*Q('1.3')*(p+11))/(2*M*p)<Q('.15'),"direct")
    need(Q('.46')+Q('.232')+Q('.15')-Q('.86')<Q('-.01'),"strict sign")
    eps=Q('0.000006')
    need((Q('.666')*65536)**287*(1-eps)**1250>M**1250,"near kink")
    need(Q('2.17')*a*a/2>Q('.31'),"origin")
    need(Q('.06')*eps*eps==Q('2.16e-12'),"height")
    print('PASS D(x) < 0 whenever F(x) >= 11.5, all 0 <= b <= .23')
    print('PASS amplitude at R = 2^-16 and three-point test')
if __name__=='__main__':
    main()
