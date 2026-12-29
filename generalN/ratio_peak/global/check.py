"""Rational checks for the stationary-point exclusion neighborhood, including all crest density cells."""
from fractions import Fraction as Q
import csv
from pathlib import Path

def need(condition, what):
    if not condition: raise ArithmeticError(what)

def verify():
    base=Path(__file__).resolve().parents[2]/'ratio_crest'/'sensitivity'
    S,N=2**18,8192
    with (base/'density.csv').open(encoding='ascii',newline='') as stream:
        table=list(csv.DictReader(stream))
    need([int(e['cell']) for e in table]==list(range(2,N-3)), 'density coverage')
    lower=[0]*N
    for e in table:
        k=int(e['cell'])
        lower[k]=int(e['lower'])
        need(lower[k]==sum(int(e[t]) for t in ('single','d','t','w')), 'row sum')
    k=5457
    need(k<N*Q('.666197291756451')<N*Q('.666197291756648')<k+1,'location')
    left=N*65//100
    right=(N*68+99)//100
    center=min(lower[left:right])
    need(center>2*S,'central density')
    v=0
    for x in range(k-1,1,-1):
        v+=lower[x]
        if x<=left+1:need(v>Q('.029')*S*N,'left endpoint')
    v=0
    for x in range(k+1,N-3):
        v+=lower[x]
        if x>=right-2:need(v>Q('.029')*S*N,'right endpoint')
    eps=Q('0.000006')
    C3=Q('1.331')
    need(min(Q('.029')-Q('.00003'),Q('.44')-Q('.393')-Q('.00003'))/C3>
         Q('.003')+3000*eps,'outer signs')
    need((2-Q('.5')-Q('.2'))/C3-32000*eps>Q('.7'),'central slope')
    z,l,Ez,El,Ap,P,K,M,T,G=map(Q,('2.1','3.1','2.8','8','1.86','3.54','5.1','2.6','1.8','1.3'))
    A,I=Q('1.5'),Q('.6')
    need(P**2>Q('12.5') and K**2>25 and G**2*Ap<T**2,'kernel L2')
    need(2*M*l**2<El**2 and z*P<Ez**2,'energies')
    zz,ll,e1=13,110,44
    need(2*(P+Ez)<zz,'primary change')
    need(2*El+12*T+2*G*(3*Ez+zz)+7*I*P<ll,'adjoint change')
    need(2*P*z+P*zz+2*Ap<A*e1,'endpoint')
    need(Q('2.01')+eps*zz<z and Q('3.01')+eps*ll<l,'bootstrap')
    change_s=(4+3*(3*(T*z+1)+T*zz+e1)+9*T*(3*z+zz)
              +3*G*(3*Ez**2+2*Ez*zz)+2*P*(2*l+ll)
              +2*(2*Ez*El+zz*El+Ez*ll)+2*I*(7*(P*z+Ap)+P*zz+Ap*e1))
    need(change_s<3000,'uniform S change')
    need(2+K*z<A*9,'row z')
    need(4+2*Ap+2*M*9+K*(2*z+zz)<A*100,'row z change')
    need(8+2*I+2*G*(9*M+K*z)+K*l<80*A,'row adjoint')
    need(24+14*I+2*G*(127*M+K*(3*z+zz))+2*80*M+K*(2*l+ll)<1500*A,'row adjoint change')
    need(4*z*z<18 and 16*z*zz<437,'triangle R')
    remaining=4*(2*(80+10*I+4*z*l)+1500+I*(50+100+e1)+4*(zz*l+z*ll))
    triangles=3*Q('1.4')*(3*(8*18+4*19)+8*200+4*(e1+437))
    change_d=4+remaining+triangles
    need(change_d<32000,'uniform D change')
    need(eps/Q('.2296')*Q('.68')<Q('.00002'),'new breakpoint')
    need(Q('0.7')/(4*Q('.23')/Q('.65'))>Q('.49'),'weighted moment')
    need(1/Q('.49')+(Q('.23')/Q('.65'))**2/Q('.01')<1/Q('.06'),'radius')
    need(Q('.003')>Q('.12')*eps,'outer return')
    print('cells',len(table),'central lower',Q(center,S))
    print('dS upper',change_s,'dD upper',change_d)
    print('excluded weighted radius',eps,'height lower',Q('.06')*eps**2)
    print('PASS stationary exclusion, coercivity, mountain-pass height')
if __name__=='__main__':verify()
