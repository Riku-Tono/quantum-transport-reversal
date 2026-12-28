"""One finite matrix correction at each end of a chain of arbitrary length."""
from sizes import D,F,check,guard,isqrt,np,product,split,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'toeplitz_proof'))
from finite import sqrt_up, tails, S as scale
root = sqrt_up
def size(A):
    # upward rounding to a multiple of 2**-24
    check(A.dtype==np.int64 and np.max(abs(A))<=20*D)
    t=(abs(A)+(1<<30)-1)>>30
    v=t*t
    check(v.max()<=2**62//A.shape[-1])
    return F(isqrt(sum(map(int,v.sum(axis=-1).reshape(-1))))+1,2**24)

def flows(m):
    x=np.arange(1,m+1)
    r=x[:,None]-x
    C=1/(abs(r)+np.eye(m))-np.eye(m)
    J=np.sign(r)*C**2
    t=1/x
    L,V=np.linalg.eigh(C)
    q=t@V/V[0]
    S=V[1:].T@V[:-1]
    U=(S-S.T)/(q[:,None]+q)
    def repair(A):
        y=np.diag(-np.cumsum(np.sum(C*A,axis=1))[:-1],1)
        return A+y-y.T
    f=(m-x)/(m-1)
    matrices=[]
    for W in (2*(t@t)*(V@U@V.T),2*V@(q[:,None]*U*q)@V.T):
        H=repair(f[:,None]*repair(W-J)*f)
        check(np.all(np.isfinite(H)) and np.max(abs(H))<1.99)
        H=np.triu(np.rint(D*H).astype(np.int64),1)
        matrices.append(H-H.T)
    term=np.triu(matrices[0]//2,1)
    return matrices+[matrices[1]+term-term.T]

def constants(m, detailed=True):
    check(16<=m<=1024)
    K=8*m
    i=np.arange(1,m+1,dtype=np.int64)
    h,t=tails(2),tails(3)
    # w and h scaled by D. Bounds are certified from the two ends.
    def values(seq):
        z=[(a*D//scale,-((-b*D)//scale)) for a,b in seq[:K+2]]
        check(max(y-x for x,y in z)<=16384)
        return np.array([(x+y)//2 for x,y in z],dtype=np.int64)
    hh=values(h)
    wd=np.array([0]+[k*(t[k+1][0]*D)//scale for k in range(1,K+1)],dtype=np.int64)
    check(max(k*(t[k+1][1]-t[k+1][0])*D//scale for k in range(1,K+1))<2**20)
    wb=wd.copy()
    wb[1:]-=hh[2:K+2]
    res=[]
    parts=[]
    for H,w,factor,dcoef,cst,cy in zip(flows(m),[wb,wd,wd+wb//2],
            [2,2,3],[0,2,2],[F('5.5'),F('2.75'),F('2.167')],[F(1),F('.5'),F('.5')]):
        guard(H,8)
        check(np.array_equal(H,-H.T))
        head=0
        for a in range(1,K+1,m):
            j=np.arange(a,a+m,dtype=np.int64)[:,None]
            r=j-i
            ct=D//np.maximum(1,abs(r))
            ct[r==0]=0
            ch=product(split(ct),H)
            if a==1:
                check(np.max(abs(ch.diagonal()))<=2**20)
                ch=ch+ch.T
            z=factor*(hh[i]-hh[j])//(2*np.maximum(1,r))-dcoef*D//(i*j)
            z+=np.where(r>1,(w[j-1]-w[i])//np.maximum(1,r-1),0)
            z+=(w[i-1]-w[j])//np.maximum(1,r+1)
            z+=ch
            z[r<=0]=0
            if a==1:
                core=root(2*size(z)**2)+F(1,10000)
                X=z+z.T
            else:
                head+=size(z)**2
        # The tail j>K by summation by parts.
        A=np.zeros((m+2,m),dtype=np.int64)
        A[1:-1]=H
        A[0]-=dcoef*D//i
        A[i,i-1]+=factor*hh[i]//2
        A[i+1,i-1]-=w[i]
        A[i-1,i-1]+=w[i-1]
        P=A.cumsum(axis=0)
        length=K-m-1
        far=(size(P[-1])+F(1,100000))/root_low(length)
        far+=(root(F(m+1))*(size(P[:-1])+F(1,100000))
              +root(F(m))*(factor+2*cy))/root_low(3*length**3)
        # tail i>m, plus repair and rounding
        tail=root(2*(head+far**2)+(cst/m)**2)+F(1,10000)
        x=root(2*(core**2+2*tail**2+2*core*cst/m))
        R=(i[:,None]-i)*H
        R[i[:-1]-1,i[:-1]]-=w[1:m]
        R[i[:-1],i[:-1]-1]-=w[1:m]
        y=size(R)+F(1,10000)+2*cy/root_low(m-1)
        res.append((x,y))
        parts.append((core,tail,X,R))
    if detailed:
        dist=abs(i[:,None]-i)
        harmonic=np.r_[np.int64(0),(D//i).cumsum()]
        Q=4*(hh[dist+1]-harmonic[np.maximum(0,dist-1)]//np.maximum(1,dist))
        np.fill_diagonal(Q,0)
        prove_signs(parts,Q,m)
        return [(x,y,c,t) for (x,y),(c,t,_,_) in zip(res,parts)]
    return res

def dot(a,b):
    # Round to integers in units of 2^-28. Accumulate with Python integers.
    t=2**28
    aa,bb=a//2**26,b//2**26
    check(int(abs(aa).max())*int(abs(bb).max())<2**62)
    val=F(sum(map(int,(aa*bb).reshape(-1))),t*t)
    e=F(len(a),t)
    return val,e*(size(a)+size(b)+e)

def prove_signs(parts,Q,m):
    (_,_,b,B),(_,_,d,D0),(_,_,v,V)=parts
    def lower(a,c):
        val,e=dot(a,c)
        return val-e
    check(lower(b,Q)>F('-5.9') and lower(d,Q)>F('5.6'))
    check(2*lower(-d,V)+2*lower(-v,D0)+lower(b,D0)+lower(d,B)>F('.5'))
    check(2*lower(Q,V)+lower(-Q,D0)>m)

def sharp(n,m,coeff,a):
    check(n>=2*m and m>=128 and n>=320)
    h=sum(F(1,j) for j in range(1,n+1))
    k=F('.305')
    w=k*F('5.4')*root(F(2*n))/(n-1)
    g=(k*2*root(F(2))*h+F('5.46'))/(n-1)
    def cap(i,even):
        x,y,core,tail=coeff[i]
        om=[1,0,F(1,2)][i]
        cy=[1,F(1,2),F(1,2)][i]
        cst=[F('5.5'),F('2.75'),F('2.167')][i]
        lam=2*k*om*F('1.14')/n
        ex=lam+k*root(F(2))*cst/m
        X=k*x
        Y=k*root(F(2))*y
        ey=k*2*root(F(2))*cy/root_low(m-1)
        if even:
            X=root(X**2+w**2+4*k**2*(6 if i==0 else F('-5.5'))/(n-1)+4*k*tail*w)
            X+=g
            ex+=g
            term=F('.81')*root(F(2*n))/(n-1)
        else:
            term=k*(cy+om)*root(F(2,n))
        return X+lam,Y+term,ex,ey+term
    def pair(i,j):
        x,y,ex,ey=cap(i,True)
        z,w,ez,ew=cap(j,False)
        corr=ex*w+x*ew+ez*y+z*ey
        return (root((x*x+a*a*y*y)*(z*z+a*a*w*w))/a+corr)/2
    return pair(1,2)+pair(0,1)/2

def root_low(n):
    return F(isqrt(n*10**24),10**12)

def loss(vals,a):
    def pair(p,q):
        x,y=p
        z,w=q
        return (root((x*x+a*a*y*y)*(z*z+a*a*w*w))+a*(x*w+y*z))/(2*a)
    f,v,e,d=vals
    return pair(f,v)+pair(e,d)/2
