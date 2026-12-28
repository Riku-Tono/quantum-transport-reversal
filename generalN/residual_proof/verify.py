"""Verify the medium and large gradients, and the additional one-sided bounds."""
from edge import F, check, constants, sharp, loss
from sizes import case

def strong(vals):
    def term(p,q):
        x,y=p
        z,w=q
        return x*z/8+x*w+y*z+F("6.58")*y*w
    f,v,e,d=vals
    return term(f,v)+term(e,d)/2

def down(v):
    return (v.numerator*100000)//v.denominator

def main():
    lo,hi=F(1,10),F(4)
    saved = []
    for n in range(13,212):
        m,v=case(n,0,True)
        saved.append([down(m-f) for f in [loss(v,lo),loss(v,hi),strong(v)]])
    print('13..211 [0.1,4], then [4,infty), margins x 100000:',list(map(min,zip(*saved))),flush=True)
    check(min(map(min,saved))>=10000)
    v=[[F(x),F(y)] for x,y in [('.469','.314'),('.422','.131'),('1.406','.470'),('.259','.250')]]
    print('212..infty [4,infty), margin x 100000:',down(F('2.16')-strong(v)),flush=True)
    check(F('2.16')-strong(v)>F('.1'))
    p=h=F()
    for j in range(1,501):
        p+=h/j**2
        h+=F(1,j)
    check(5*p/F('1.645')**2 > F('2.19'))
    # The LHS in finite.md (2) is larger than 2.19 for every n >= 500.
    for m,ranges in [(160,[(320,'.01','.10')]),(270,[(540,'.0035','.01')]),
                     (315,[(630,'.00292','.0035')]),
                     (380,[(760,'.0024','.00292')]),
                     (460,[(920,'.00191','.0024')]),
                     (570,[(1140,'.0015','.00191')]),
                     (740,[(1480,'.00115','.0015')]),
                     (960,[(1920,'.0009','.00115')]),
                     (1024,[(2048,'.0008','.0009'),(2750,'.00074','.0008'),
                            (3000,'.00067','.00074'),(3300,'.00065','.00067'),
                            (3450,'.00064','.00065'),(4096,'.00062','.00064'),
                            (8192,'.00055','.00062'),(16384,'.00050','.00055')])]:
        c=constants(m,True)
        print("m =",m,"upper bounds x 100000:",[[1+down(k) for k in pair] for pair in c],flush=True)
        for n,l,r in ranges:
            main_lo=F('2.19') if n>=500 else F('2.16')
            profit=[down(main_lo-sharp(n,m,c,F(t))) for t in [l,r]]
            print("n >=",n,"a in",l,r,"margins x 100000:",profit,flush=True)
            check(min(profit)>=1000)

if __name__=='__main__':
    main()
