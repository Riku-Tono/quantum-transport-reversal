"""Assemble the uniform bounds using outward-rounded intervals."""
from theta import A,check,m,L,t,one,R
Z=A.pi()**2/6
k=A('.305')
D=list(map(A,('1.321','.532','.366')))
dc=list(map(A,('1.611','.714','.635')))
err=list(map(A,('.738','.327','.384')))
lin=list(map(A,('.642','.172','.314')))
rect=list(map(A,('.278','.145','.146')))
c=list(map(A,('5.5','2.75','2.167')))
b=list(map(A,('1','.5','.5')))
om=list(map(A,('1','0','.5')))
ca=list(map(A,('.158','.0882','.116')))
cb=list(map(A,('.0078','.002','.0036')))
cr=list(map(A,('.0055','.0031','.004')))
two=A(2).sqrt()
Q=A('2.26')

def main():
    mu=(2*L+1)/(6*L)
    check(Z-1/m>R and 1/(2*R)<k)
    # All edge matrices are rescaled by alpha_m.
    u,y,w,ea=[],[],[],[]
    for i,s in enumerate('bdv'):
        tau=A('1.5') if i==2 else one
        rem=m/L*(4*k*tau*Z+8*k*tau*(m*Z).sqrt()/L)/m.sqrt()
        u.append(m/L*2/A(3).sqrt()*dc[i]+rem+ca[i])
        y.append(lin[i]+cb[i])
        w.append((2*(rect[i]+cr[i])**2+(k*c[i])**2/m).sqrt())
        ea.append(m/L*err[i]+2*mu.sqrt()*D[i]/L+rem+ca[i])
        print(s,'remainder',rem,'u',u[i],'y',y[i],'tail',w[i],'A-error',ea[i])
    # Toeplitz coefficient loss for Q0 at distances r/m.
    h=t+A('.58')
    z=(2*(4*k)**2*(h*h+h*h+2*h+2)/m).sqrt()
    check(4*k>2/Z and z<A('.297'))
    print('Toeplitz weight loss',z)
    qa=[a-z*d-Q*e for a,d,e in zip([A('-.444'),A('.707')],D,ea)]
    qb=A('.988')/3-z*m/(2*L)*(A('1.171')+A('.218'))-Q*(A('.145')+cb[0]+cb[1])
    mu3=m/(4*L)
    ab=mu3*(D[1]*A('.218')-A('.071'))+ea[1]*y[1]+2*mu.sqrt()*D[1]*(A('.074')+cb[1])
    print('QA lower',qa,'QB lower',qb,'AdBd upper',ab)
    # r=m/(n-1). Only its upper bound is used here.
    r=A('.475')
    scale=A('1.0001')
    check(Z/(Z-1/(2*m))<scale)
    check(m/(m*A('6.75')/A('3.2')-1)<r)
    g=(2*two*k*(t+A(2).log()+A('.58'))+A('5.46'))*m.sqrt()/(2*m-1)
    x0,y0,E,J=[],[],[],[]
    for name,i,even in [('f',1,True),('v',2,False),('e',0,True),('d',1,False)]:
        l=k*om[i]*A('1.14')/m.sqrt()
        j=A('.81')*2/(2*m-1) if even else k*(b[i]+om[i])/m
        sq=2*(u[i]**2+2*w[i]**2+2*u[i]*k*c[i]/m.sqrt())
        if even:
            check(qa[i]<0)
            sq+=r*((Q*scale)**2*(1+1/(2*m-1))-4*qa[i]*scale)+4*w[i]*Q*scale*(r*(1+1/(2*m-1))).sqrt()
        x0.append(sq.sqrt()+l+(g if even else 0))
        y0.append(two*y[i]+2*two*k*b[i]/(m*L).sqrt()+j)
        E.append(l+two*k*c[i]/m.sqrt()+(g if even else 0))
        J.append(2*two*k*b[i]/(m*L).sqrt()+j)
        print(name,'X,Y,E,J',x0[-1],y0[-1],E[-1],J[-1])
    def pair(i,j):
        def norm(i):
            return (x0[i]**2+A('3.2')**2*y0[i]**2).sqrt()
        return norm(i)*norm(j)/A('3.199'),E[i]*y0[j]+x0[i]*J[j]+E[j]*y0[i]+x0[j]*J[i]
    a1,b1=pair(0,1)
    a2,b2=pair(2,3)
    raw=a1+a2/2
    ce=4*ab+r*scale*max(A(0),(-qb).upper())+b1+b2/2
    low=A('2.219')-(raw+ce)/2
    print('norm products',raw,'negative mixed term',ce,'Delta F / a lower',low)
    check(raw<A('3.054') and ce<A('.718') and low>A('.333'),low)
    print('PASS')

if __name__=='__main__':
    main()
