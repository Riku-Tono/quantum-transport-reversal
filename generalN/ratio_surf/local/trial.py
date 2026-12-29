"""Optional trial for d2z/dt2-2 dz/dt, fixing the earlier v and w at u=.666197292."""
from pathlib import Path
import sys
import json
base=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(base/"ratio_break"/"upper"))
from choose import Clip,grid,np

def fit(n=90,q=.21,nh=340,qh=.21):
    b,u=.229634852894985,.666197292
    p=Clip(b,u,10,4,5)
    a,s,C,A=p.a,p.s,p.C,p.A
    L,D=p.L,p.D
    Ad=2*C*(1-u)
    r0=-Ad/A
    r2=2*r0*r0
    X,rhs,w=p.matrix(n,q,nh,qh)
    v=np.array(json.loads((base/"ratio_wave"/"variation"/"right.json").read_text("ascii"))[1])/1e15
    z,r,_=grid(n,q)
    t,hv,wt=grid(nh,qh)
    for i in range(3):
        for l,(x,c) in enumerate(zip(z,r)):
            row=i*len(z)+l
            dd=Ad*([c,0,x][i])
            rhs[row]=-2*dd*(v[i]@p.basis(x,c))
            if i==0:
                xp=D[0]*x
                rhs[row]+=(-r2*(xp**a/a-C*xp)+4*r0*C*xp)*xp**(-s)/A
            for j in range(3):
                for S in [1,-1]:
                    if S==1:y,cy,dt,wt1=x+c*t,c*hv,c*t,c*wt
                    else:y,cy,dt,wt1=x*hv,c+x*t,x*t,x*wt
                    dist=D[i]*dt if i==j else (
                        D[i]*c+D[j]*y+(D[1] if j-i==2 else 0) if i<j else
                        D[i]*x+D[j]*cy+(D[1] if i-j==2 else 0))
                    ww=np.minimum(dist,u)**(-s)*wt1*D[j]
                    if j==0:rhs[row]+=ww@(D[0]*y)**(-s)*r2/A
                    if (j-i)*S==2:
                        rhs[row]+=4*ww@(v[j]@p.basis(y,cy)+(D[0]*y)**(-s)/A*r0*(j==0))
    coef = np.linalg.lstsq(X,rhs,rcond=1e-14)[0]
    print("estimated residual:",(w@(X@coef-rhs)**2)**.5)
    co = np.rint(coef.reshape(3,-1)*1e15).astype('int64')
    print("coefficient norms:",abs(co).sum(axis=1)/1e15)
    return co.tolist()

if __name__=="__main__":
    data=fit()
    if '--save' in sys.argv[1:]:
        Path(__file__).with_name('trial.json').write_text(json.dumps(data),encoding='ascii')
    else:
        print(json.dumps(data))
