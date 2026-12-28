"""Floating-point cross-check only.  No data from this script enter the proof."""
import numpy as np


def check(n):
    j = np.arange(1,n+1,dtype=float)
    x = j-j.mean()
    r = x[:,None]-x
    t = 1/j
    C = 1/(abs(r)+np.eye(n))-np.eye(n)
    lam,O = np.linalg.eigh(C)
    O *= np.sign(O[0,:])
    A = np.eye(n)[0]
    H = [np.outer(A,A), np.outer(t,t)/(t@t)]
    V, L, D, G = [], [], [], []
    seq = []
    def eq(z,y):
        err = np.max(np.abs(z-y))/(1+np.max(np.abs(y)))
        seq.append(err)
        if err > 1e-8:
            raise ArithmeticError((n,err))
    for h,eps in zip(H,[-1,1]):
        f = h-h[::-1,::-1]
        hhat = O.T@f@O
        U = O@(hhat/(lam[:,None]-lam+np.eye(n)))@O.T
        U = (U-U.T)/2
        eq(C@U-U@C,f)
        v = r*U
        w = (x[:,None]+x)*U/(n+eps)
        l = n*(h+h[::-1,::-1]+C@w-w@C)-2*np.eye(n)
        y = np.diag(np.cumsum(np.diag(l))[:-1]/2,1)
        y -= y.T
        g = C@y-y@C
        d = np.diag(l)
        eq(np.diag(v@C-C@v,1),-(n+eps)*np.diff(d)/(2*n))
        eq(np.diag(l+g),np.zeros(n))
        eq(np.sum(C*v*(x[:,None]+x)**2), -4*np.dot(x**3,np.diag(f))/3-np.sum(abs(r)*v)/3)
        V.append(v)
        L.append(l)
        G.append(g)
        D.append(d)
    for i,eps in enumerate([-1,1]):
        for k in [0,1]:
            eq(np.sum(V[i]*G[k]), -(n+eps)*np.dot(D[i],D[k])/(2*n))
    eq(np.sum((V[1]+V[0]/2-.45*C)*G[1])-.5*np.sum((V[1]-.30*C)*G[0]),
       -(n+1)*np.dot(D[1],D[1])/(2*n)+np.dot(D[0],D[1])/(2*n))
    def rotate(M):
        return O.T@M@O
    def off(M):
        return M-np.diag(np.diag(M))
    p = O[0,:]
    ell = t@O
    eq(np.diag(rotate(L[0])),2*n*p*p-2)
    eq(np.diag(rotate(L[1])),2*n*ell*ell/(t@t)-2)
    for i,sign in enumerate([-1,1]):
        lv, vv = map(lambda m: off(rotate(m)),[L[i],V[i]])
        if min(np.min(sign*lv),np.min(sign*vv)) < -1e-8:
            raise ArithmeticError('unexpected off-diagonal sign')
        eq(np.diag(rotate(G[i])),np.zeros(n))
    eq(np.sum(C*V[0]),n-1)
    eq(np.sum(C*V[1]),n+1-2*np.sum(t)/(t@t))
    print('n =',n,'maximum scaled error %.3g' % max(seq))


if __name__ == '__main__':
    for size in [3,8,13,32,127,256]:
        check(size)

