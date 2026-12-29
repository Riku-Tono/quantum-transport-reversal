"""No new dual search. Bound the first-cell linear term in every saved cap witness."""
from pathlib import Path
from fractions import Fraction as Q
import csv
import gzip
def need(ok,why):
    if not ok:raise ArithmeticError(why)
b=Q(229,1000)
s=2*b
r=1-2*s
a=1-s
h=Q(1,2**20)
need(h**(-229)>560**500,"short end")
need(Q(3,10)*560>Q(129,10)**2,"square root")
def factor(e,f,t,x):
    return 1-f*r/(e*x*(1-3*b))-12*r/(e*t*a)
# A>=1, A<=2, c>=.52. The unreplaced first-cell tangent has zeta<=.05.
need(factor(Q(21,100),1,168,Q(129,10))>Q(83,100),"refined")
need(factor(Q(26,100),0,70,1)>Q(83,100),"plain")
# 2s * (10^-8)^(r/s) / h^r .
need((2*s/Q('.102'))**(229*250)*Q(1,10**8)**(42*250)<h**(21*229),"cap")
need(Q('.83')*Q('.19') > 1-Q('.97')**2*(1-Q('.102')),"moment")
need(90**2*100==81*100**2,"pointwise sufficient condition")
def audit():
    cuts=[1,2,4,8,12,16,24]+list(range(32,1000,16))+[1004,1012,1018,1021,1023]
    n=0;small=1000;high=0
    for i in range(21):
        path=Path(__file__).resolve().parents[1]/'cap'/'weights'/('witness_%02d.csv.gz'%i)
        with gzip.open(path,'rt',encoding='ascii') as f:
            for row in csv.reader(f):
                if row[9]=='empty':continue
                small=min(small,int(row[4]))
                n+=1
                need(len(row)==10+len(cuts),"weights")
                high=max(high,sum((1024-j)*int(v) for j,v in zip(cuts,row[10:])))
    need(n>0 and small>=125 and high<=5*1024*10**8,"first dual cell")
    print("boxes",n,"min upper pivot / 1000",small,"max numerator / (1024*10^8)",high)
    print("PASS for normalized fourth moment <= 81/100")
if __name__=='__main__':audit()
