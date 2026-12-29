"""Recheck the uniform exclusion around the entire breakpoint family."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'ratio_swell'/'branch'))
from verify import R,probe,need

def main():
    m=R('0.00002')
    T=(m*R('1.5')).exp()
    need(T<R('1.00004'),'scale')
    need(R('.605')*R('1.009')*R('3.704')<R('2.27'),'small T')
    need(R('1.3')+R('.031')+R('2.31')+R('.013')+R('8.4')+R('2.27')+R('.08')-R('18.59')<-4,'small S')
    for n,bound in [('.13','.707'),('.70','.63')]:
        lower=min(probe(R(2*j+1,1)*R(n)/1024)[2] for j in range(-512,512))
        print('abs(t) <=',n,'h derivative ratio >',lower.str(11))
        need(lower>R(bound),'normalized derivative')
    need(R('.13')*R('.0395')>R('.005001') and R('.70')*R('.0395')>R('.027501'),'central widths')
    p2=(1+R('.01')*R('.92')/R('.08'))*(4*m).exp()
    need(p2<R('1.057')**2 and p2-1<R('.34')**2,'small moments')
    need(R('1.45')+3*R('.738')+R('.605')*R('1.057')+R('1.64')*R('.34')<R('4.9'),'small adjoint')
    for key,x,e,y,j,p,I,C,v,gamma,Y,cap in [
        ('global','2.332','2.332','8.04','8.04','3.54','1.122','.605','5.872','1.30','71','618'),
        ('small','.34','.34','4.9','4.9','1.057','1.122','.605','1.397','1.30','14','95'),
        ('central','1.77','2.14','2.29','3.70','3','.86','.56','3','.86','27','276')]:
        x,e,y,j,p,I,C,v,gamma=map(R,[x,e,y,j,p,I,C,v,gamma])
        q=R('.82')*x*e
        p0=(R('.3')+2*q) if key=='central' else (1+I*R('.86')+3*R('1.05')*x+q)
        K=p*y+e*j
        g=R('1.5')*p0+2*I+K
        h=R('2.25')*p0+12*I+K
        W=R('1.5')*R('4.60')+R('3.5')*C*p+3*R('.82')*x+j
        B=h+W*(v+p+e)+2*gamma*v*(p+e)+R('1.5')*g
        need(g<R(Y) and B<R(cap),key)
        print(key,'G',g.str(10),'B',B.str(10))
    need(T*m*71<R('2')/1155,'terminal')
    need(R('.23')*R('.00275')/R('.663')+2*m<R('.001'),'isolation')
    need(R('.23')*R('.01')/R('.656')+2*m<R('.01'),'central distance')
    P=R('.02').exp()*(R('.667')/R('.656'))**R('.46')
    need(P*(1+R('2.9')*R('.344')*R('1.77'))<3,'central response')
    bounds=[
        (95,R('4')/1600),
        (618,R('.0146')),
        (618,R('.626')*R('.17')*R('.0275')/R('.23')),
        (618,R('.638')*R('.63')*R('.01')/R('.23')),
        (276,R('.656')*R('.63')*R('.005')/R('.23')),
        (276,R('.661')*R('.707')*R('.00275')/R('.23'))]
    for c,d in bounds:
        need(d>c*T*m,'margin')
    print('Minimum sign margin',min(d-c*T*m for c,d in bounds).str(11))
    print('PASS every other nonconstant stationary point has log(F(v)/F(0.998)) > 0.00002')
if __name__=='__main__':
    main()
