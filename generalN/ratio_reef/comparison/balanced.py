"""At b=b*, verify the two-sided comparison and the necessary moment inequality."""
from pathlib import Path
from check import R, HERE, csv, need, ceil, floor, load, side_weights, np, u, beta, N, S, up, sys

def stationarity():
    path=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"pairs.txt"
    table=np.loadtxt(path,dtype=np.int64)
    need(max(table[:,4])+10<=8490000 and abs(table[:,5:7]).max()+1<=358000
         and abs(table[:,7:9]).max()+1<=2397000,'sensitivity norms')
    s=R('.05')
    f=1+s
    g=1-s
    p=R('2.92')
    a,c,d=R('.346'),R('.358'),R('2.397')
    C=R('.532')
    need(R('4.125')*f**R('1.5')/(6*g**3)<1,'product derivative')
    need(2*R('.832')*(R('1.71')**2+R('.554')**2)<R('5.38'),'positive and negative mass')
    need(d*((a+s*C)/g+(c+s*a)/g**2)<R('1.94'),'endpoint derivative')
    D=R('4.98')
    need(p+(R('2.48')*R('1.71')).sqrt()<D and R('8.49')+R('1.84')*D<R('17.66'),'residual')
    need(D/g<R('5.25') and D/g**2<R('5.52'),'inverse response')
    need(R('.715')*f**R('1.5')<R('.77') and R('.77')*R('1.5')/g<R('1.22'),'quadratic response')
    need(R('5.12')+p*(R('.3186')+2*c)/R('.90')<R('8.5'),'second residual')
    need(R('8.76')+p*((C*f+a)/g+(a*f+2*c)/g**2)<R('15.1'),'second residual derivative')
    bound=(R('5.38')+R('1.94')+(R('8.5')+s*R('15.1'))*R('5.25')+R('1.22')*R('5.25')**2
           +(R('17.66')+s*R('8.5')+R('1.54')*R('5.25'))*R('5.52'))
    need(bound<236,'remainder derivative')
    for m,cap in ((R('.01'),17),(R('.02'),23),(R('.05'),53)):
        need(R('12.16')+R('280.6')*m<cap*(1-R('9.5')*m)*(1-m),'stationary moment')
    print('stationarity derivative < 236, moment constants 17, 23, 53')

def density():
    with (HERE.parents[1]/'ratio_crest'/'sensitivity'/'density.csv').open(encoding='ascii') as f:
        rows=list(csv.DictReader(f))
    c=5457
    a=[0]*8192
    for row in rows:
        i=int(row['cell'])
        a[i]=int(row['lower'])
        x=R(i)/8192
        if x<=u+R('.1') and (x+R(1)/8192)>=u-R('.1'):

            # On each half the comparison uses its own slope. At a straddling
            # cell the maximum over both halves occurs at the left endpoint.
            y=8*(u-x) if x<u else -10*(x-u)
            need(a[i]/R(2**18)>R('1.324')*(R('1.67')+y),'pointwise trial',i)
    need(R('.00003')/R('1.324')<R('.000023'),'primitive error')
    acc=[0]*8193
    for i in range(c-1,1,-1):acc[i]=acc[i+1]+a[i]
    for i in range(c+1,8192-3):acc[i+1]=acc[i]+a[i]
    x=acc[8:ceil((u-R('.1'))*8192)+1]+acc[floor((u+R('.1'))*8192):ceil(R('.998')*8192)+1]
    need(min(x)/R(2**31)>R('1.324')*R('.1')+R('.00003'),'farther intervals')
    need(u/beta>R('2.9') and R('2.17')<1/(2*beta)<R('2.18'),'spread')
    need(u*((R('.024')/beta).exp()-1)<R('.1'),'angular range')
    need(R('1.67')*R('.1')-5*R('.1')**2-R('.000023')>R('.1'),'junction')
    need(R('.698')<R('.92483153259',R('.00000000011'))*u**(3*beta)<R('.700'),'B')

def border(left,right):
    def F(i):
        if i:
            return (u*N/i)**beta if R(i)/N<u else R(1)
        return (u*N)**beta/(1-beta)
    f=[F(i) for i in range(N)]
    a=np.cumsum(np.array([0]+[ceil(S*f[i]*f[N-1-i]/N) for i in range(N)],dtype=np.int64))
    x=np.array([a[i] for i,j in left],dtype=np.int64)
    y=np.array([a[j] for i,j in right],dtype=np.int64)
    y[-1]+=700000
    return up(104*(y[None,:]-x[:,None]),100)-715450

def gain(k):
    # Lower Riemann sums for z measured outward from the switch.
    n=5000
    j=np.arange(n,dtype=np.int64)
    g=29*j*(1000000*n-218*k*j)//(10*n*n)
    f=29*j*(1000000*n+217*(k-1)*j)//(10*n*n)
    l=167*g//100+(4*(k-1)*g*g)//(10000*S)
    r=167*f//100-(5*k*f*f+10000*S-1)//(10000*S)
    loss=up(230000,k-1)
    return [np.cumsum(np.minimum(4*S,np.maximum(0,a-loss))) for a in (l,r)]

def run():
    density()
    left,right,cost=load()
    stationarity()
    sl,_,W=side_weights(left,True)
    sr,_,Y=side_weights(right,False)
    active=((W[:,None]>0)|(np.arange(len(left))[:,None]==0)) & ((Y[None,:]>0)|(np.arange(len(right))[None,:]==len(right)-1))
    interior=active.copy()
    interior[0,:]=False
    interior[:,-1]=False
    for k,limit in ((0,6080000),(1000,8310000)):
        bound=int((cost(k)-4*(sl[:,None]+sr[None,:]))[active].max())
        need(bound<limit,'linear estimate',k,bound)
        print('linear comparison',k,bound)
    e=border(left,right)
    # Minimum ratio in percent, maximum m in ten-thousandths.
    tests=((85,40),(90,110),(94,150),(97,180),(99,200),(100,220))
    record={rho:S for rho,stop in tests}
    for k in range(5,221):
        price=cost(k)+e-(np.maximum(0,10000*sl-4*k*S)[:,None]+np.maximum(0,10000*sr-4*k*S)[None,:])//k
        p0=int(price[interior].max());p1=int(price[active].max())
        l,r=gain(k)
        for rho,stop in tests:
            if k>stop:continue
            j=50*rho-1
            v=min(int(l[-1]+r[j]),int(l[j]+r[-1]))*(10000-k)//(5000*10000)
            z=v-up(rho*p0+(100-rho)*p1,100)
            record[rho]=min(record[rho],z)
    for rho,stop in tests:
        print('balance',rho,'to',stop,'floor /1e6',record[rho])
        need(record[rho]>0,'ratio',rho)
    print('PASS')
if __name__=='__main__':
    run()
