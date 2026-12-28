"""Optional construction of trial functions. Only the integers in the JSON files enter the proof."""
from pathlib import Path
import sys
import json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"upper"))
from choose import Clip,grid,np

def fit(b,u,n=90,q=.21,nh=340,qh=.21):
    p = Clip(b,u,9,4,4)
    a,s,C,A = p.a,p.s,p.C,p.A
    L,D = p.L,p.D
    Ad=2*C*(1-u)
    X,rhs,w = p.matrix(n,q,nh,qh)
    def solve(rhs):
        coef = np.linalg.lstsq(X,rhs,rcond=1e-12)[0]
        print("estimated residual:",(w@(X@coef-rhs)**2)**.5)
        co = np.rint(coef.reshape(3,-1)*1e15).astype('int64')
        print("coefficient norms:",abs(co).sum(axis=1)/1e15)
        return co
    base=solve(rhs)
    v=base/1e15
    z,r,_=grid(n,q)
    t,hv,wt=grid(nh,qh)
    for i in range(3):
        for l,(x,c) in enumerate(zip(z,r)):
            row=i*len(z)+l
            dd=Ad*([c,0,x][i])
            rhs[row]=(i==2)*2*C-Ad-dd*(v[i]@p.basis(x,c))
            if i==0:
                xp=D[0]*x
                rhs[row]+=(xp**a/a-C*xp)*xp**(-s)*Ad/A**2+2*C*xp**a/A
            for j in range(3):
                for S in [1,-1]:
                    if S==1:y,cy,dt,wt1=x+c*t,c*hv,c*t,c*wt
                    else:y,cy,dt,wt1=x*hv,c+x*t,x*t,x*wt
                    dist=D[i]*dt if i==j else (
                        D[i]*c+D[j]*y+(D[1] if j-i==2 else 0) if i<j else
                        D[i]*x+D[j]*cy+(D[1] if i-j==2 else 0))
                    ww=np.minimum(dist,u)**(-s)*wt1*D[j]
                    if j==0:rhs[row]-=ww@(D[0]*y)**(-s)*Ad/A**2
                    if (j-i)*S==2:
                        rhs[row]+=2*ww@(v[j]@p.basis(y,cy)+(D[0]*y)**(-s)/A*(j==0))
    return [base.tolist(),solve(rhs).tolist()]

if __name__=="__main__":
    for label,u in [("a",.66619),("b",.66620),("c",2/3)]:
        print("u",u)
        data=fit(.229634852896,u)
        Path(__file__).with_name(label+".json").write_text(json.dumps(data,indent=2)+"\n",encoding="ascii")
