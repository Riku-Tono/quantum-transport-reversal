"""Numerical search, not part of the sign proof. Requires NumPy."""
from choose import Clip,grid,np
def evaluate(clip,coeff,nx=160,hx=.35,ny=100,hy=.4):
    b,s,u,a,C,A=clip.b,clip.s,clip.u,clip.a,clip.C,clip.A
    C=C**.5
    L,D=clip.L,clip.D
    q=1-b
    def G(p,y,d):
        m=C*b/(q*(2-b))*np.maximum(u-d,0.)**(2-b)
        return np.where(y<=u,(p*y)**q/q,np.where(p<=u,m+C*p**q*(2*p/(2-b)+d/q),m+C**2*(p*y+b*u*u/(2-b)+b*u*d/q)))
    def F(x):return np.minimum(x,u)**(-b)
    def val(t,r):
        A1=clip.basis(t,r)
        z=np.tensordot(coeff,A1,axes=1)
        z[0]+=(D[0]*t)**(-s)/A
        return z
    end=coeff[2]@clip.basis(np.float64(1),np.float64(0))
    x,r,wx=grid(nx,hx)
    x=x[:,None];r=r[:,None]
    t,v,wt=grid(ny,hy)
    xp=L[:,None,None]+D[:,None,None]*x
    xr=L[::-1,None,None]+D[:,None,None]*r
    zx=val(x,r)
    E=0
    for sign in [1,-1]:
        if sign==1:y,cy,dt,wt1=x+r*t,r*v,r*t,r*wt
        else:y,cy,dt,wt1=x*v,r+x*t,x*t,x*wt
        yp=L[:,None,None]+D[:,None,None]*y
        yr=L[::-1,None,None]+D[:,None,None]*cy
        zy=val(y,cy)
        for i in range(3):
            for j in range(3):
                dist=D[i]*dt if i==j else (
                    D[i]*r+D[j]*y+(D[1] if j-i==2 else 0) if i<j else
                    D[i]*x+D[j]*cy+(D[1] if i-j==2 else 0))
                if i<j or (i==j and sign==1):
                    W=G(yr[j],xr[i],dist)-G(xp[i],yp[j],dist)
                    J=dist
                else:
                    W=G(xr[i],yr[j],dist)-G(yp[j],xp[i],dist)
                    J=-dist
                W=F(dist)*(J*F(yp[j])*F(xp[i])*(2*zx[i]-zx[2-i,::-1])-zx[i]*W*(zx[i]-zy[j]))
                E+=D[i]*D[j]*(wx@(W*wt1).sum(axis=1))
    X=xp[:,:,0];R=xr[:,:,0];Z=zx[:,:,0]
    B=C*F(X)*F(R)/2
    T=F(R)*G(X,1,R)
    T0=(T@wx)@D
    corr=1/(1-2*s)-((X**(-2*s)@wx)@D)
    H=((B+T*(Z-end))@wx)@D+E-T0*corr/A**2
    return H

def search(b,u):
    p=Clip(b,u,12,4,6)
    cf=np.array(p.fit(1e-15))/1e16
    v=evaluate(p,cf,300,.35,180,.37)
    print(f"{b:.12f},{u:.12f},{v:.13e},{2*v/p.A**2:.13e}",flush=True)
    return v

if __name__=="__main__":
    print("b,u,H_approx,K_approx")
    b=.229634852896
    center=.6662
    step=.0001
    points=[center-step,center,center+step]
    hm,h0,hp=[search(b,u) for u in points]
    minimum=center+step*(hm-hp)/(2*(hp+hm-2*h0))
    search(b,minimum)
    search(b,.6661973)
    search(b,2/3)
    search(b,.666)
    search(b,.6665)
