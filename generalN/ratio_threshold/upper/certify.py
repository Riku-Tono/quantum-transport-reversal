"""Exact polynomial data and interval checks. Only python-flint is required."""
from math import comb
from moments import Q,A,transition,test

p,q=4,3
vector=[
    7455034745588, 3675117018800, -2095076355855, -3226222907600,
    664543849663, 2926135984001, 207858332133, -2576800741450,
    -836801089194, 2146075325497, 1275277250655, -1651585576560,
    -1528904205461, 1133564326753, 1600874143733, -642225704134,
    -1505837188367, 228542590459, 1273933084549, 63578265131,
    -949986290383, -203753035878, 589635557531, 179772357903,
    -253454263526,
]
b=Q(229637,10**6)


def build():
    values=[sum(w*(-1)**k*comb(i+p,i-k)*comb(i+p+q+k,k)
                for i,w in enumerate(vector) if i>=k)
            for k in range(len(vector))]
    return transition(p,q,values,b)


def transfer_check(H):
    exponent=Q(1,2)-2*b
    total=(100 + 600*(8+100)+16*(330+6000) + 200*24+10*3*330
           + 1200*64+32*16*330 + (32*8+10)*4)
    if not (total==427704 and 790*exponent>32+Q(1,6)
            and Q(10,9)**6<2
            and Q(9*total,10*2**32)<Q(9,100000)
            and H<A(-Q(9,100000))):
        raise ArithmeticError("finite transfer failed")
    print("PASS finite transfer for all dyadic scales m=2^j with j>=790")


def main():
    P=build()
    mass=sum(h/(i+1-2*b) for i,h in enumerate(P**2))
    if not (P.degree()==112 and 1<P(1)<Q(11,10) and 1<mass<2 and 0<b<Q(23,100)):
        raise ArithmeticError("profile parameters")
    H,K=test(b,P,D=26,dps=405)
    print("H_lower",H.lower().str(10),"H_upper",H.upper().str(10))
    if not K < 0:
        raise ArithmeticError("check failed")
    transfer_check(H)
    print("PASS")


if __name__=="__main__":
    main()
