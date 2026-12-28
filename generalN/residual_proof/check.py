"""Validate the scalar inequalities and the coverage of the saved certificates."""
from pathlib import Path
from fractions import Fraction as F
import re
import sys
from math import isqrt

folder=Path(__file__).resolve().parent
def check(cond):
    if not cond:
        raise ArithmeticError("failed check")
def rt(q):
    return F(1+isqrt(int(10**30*F(q))),10**15)

def small():
    an=F('2.25')
    n=500
    h=p=F()
    for i in range(1,n+1):
        p+=h/i**2
        h+=F(1,i)
    check((3-4*h/(500*F('1.642')))*2*p/F('1.645')**2>F('2.60'))
    aa,ad=F('.076')/4+F('.752')/9,F('.183')/4+F('.294')/9
    check(aa<F('.103') and ad<F('.079'))
    check(F('.405')+ad<F('.70')**2)
    check(F('.634')+ad+aa/4<F('.86')**2)
    e=F('4.32')+F(500,499)**2*F('.828')+9*ad
    f=F('2.24')+(rt('.183')+F('.375')*rt('.076'))**2+(rt('.294')+F('.25')*rt('.752'))**2
    check(e*F('2.235')<F('3.625')**2 and f*F('2.235')<F('2.634')**2)
    for y,s,g,cap in [(rt(F('.695')+ad),1,1/F('1.642'),F('.906')),
                      (rt(F('2.27')+aa),-1,0,F('1.585'))]:
        check(y+rt(2)/(n+s)*(F(1,2)+g+rt(F(n,8))*y)<cap)
    bound=(((F('2.634')+F('1.3')*F('.86'))**2+(F('.906')*an)**2)/F('11.2')
           +((F('3.625')+F('2.5')*F('.70'))**2+(F('1.585')*an)**2)/44)
    check(bound<F('2.574'))
    print("small: PASS. penalty at an = 9/4:",bound)

def coverage():
    sizes=[list(map(int,line.split())) for line in (folder/'sizes32.txt').read_text().splitlines()]
    check([i for i,b,x in sizes if b==32 and x>=1000]==list(range(13,541)))
    print("sizes: PASS. rows",len(sizes),"minimum x 100000",min(x for i,b,x in sizes))
    out=(folder/'verify.txt').read_text()
    rows=re.findall(r'n >= (\d+) a in (\S+) (\S+) margins x 100000: \[(\d+), (\d+)\]',out)
    check(len(rows)==16)
    current=F('.10')
    table=[]
    for num,lo,hi,ml,mr in rows:
        check(F(hi)==current and min(int(ml),int(mr))>=1000)
        current=F(lo)
        table.append((int(num),current))
    for n in range(13,3516):
        start=min([F('.1')]+[lo for i,lo in table if n>=i])
        end=F(32,n) if n<=540 else F(9,4*n)
        check(end>=start)
    check(table[-4:]==[(3450,F('.00064')),(4096,F('.00062')),
                      (8192,F('.00055')),(16384,F('.00050'))])
    print("coverage: PASS. n = 13..3515 all gradients. n >= 13 all a >= .00064")

def reduction():
    # Only upper limits, not the two all-index hypotheses of reduction.md.
    norm=lambda d,v: rt(F(d)**2+F('6.4')**2*F(v)**2/3)
    p=F('.481')*norm('.555','.594')+F('.109')*norm('1.155','1.294')
    check(p<F('1.63'))
    k=F('.305')
    c=k*2*F('1.645')
    def z(d,y,even,cap):
        value=rt((c*rt(F(8,3))*F(d)+even*F('5.4')*k)**2
                 +F('3.2')**2*c**2*F(2,5)*F(y)**2)
        check(value<F(cap))
        return F(cap)
    f=z('.532','.218',1,'2.558')
    v=z('.366','.481',0,'1.147')
    e=z('1.321','1.171',1,'4.493')
    d=z('.532','.218',0,'.978')
    check((f*v+e*d/2)/F('3.199')<F('1.62'))
    check(F('3.2')*5000/5001>F('3.199'))
    print("reduction: PASS for limsup constants only. All-index inequalities open.")

if __name__=='__main__':
    if len(sys.argv)>1:
        folder=Path(sys.argv[1]).resolve()
    small()
    coverage()
    reduction()
