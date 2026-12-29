"""Endpoint and coverage-adjacent checks independent of the dual replay."""
from fractions import Fraction as Q
from pathlib import Path
import csv,gzip
import triangle
def verify(ok):
    if not ok:raise ArithmeticError
b=Q(57,250); s=2*b; t=1-b
verify(4**193>(1/(Q(26,100)*t*(1+t)))**250)
verify(4**193>(2/t)**250)
verify(t/(1+t)>Q(1,4))
verify(2*(1-s)**2*Q(1,1000)==Q(591872,10**9))
tab=triangle.load()
low=min(Q(c,10**6)-Q(u-l,1000)*(Q(91,1000)+max(0,Q(21000-105*(u-l),10**6))) for u,l,c in tab)
verify(low>Q(1,2))
print("PASS endpoints and row lower",low)
boxes=empty=use4=0
floors=[]
files=sorted((Path(__file__).resolve().parent/'parts').glob('witness_*.csv.gz'))
verify(len(files)==21)
for file in files:
    with gzip.open(file,'rt',encoding="ascii") as f:
        for line in csv.reader(f):
            v=list(map(int,line[:9]))
            verify(len(v)==9 and all(0<=v[i]<=v[i+4]<=1000 for i in range(4)))
            verify(v[0]<=v[2]<=v[1]<=v[3] and v[4]<=v[6]<=v[5]<=v[7])
            verify(v[8]==0 or 17<=v[8]<=32)
            boxes+=1
            if v[8]:use4+=1
            if line[9]=="empty":
                verify(len(line)==10)
                empty+=1
            else:
                floors.append(int(line[9]))
                weights=list(map(int,line[10:]))
                verify(len(weights)==73 and min(weights)>=0 and sum(weights)<2000*10**8)
verify(min(floors)>100000)
print("PASS files",len(files),"boxes",boxes,"empty",empty,"four pivots",use4,"floor/1e8",min(floors))
