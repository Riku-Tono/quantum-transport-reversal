"""Search proposal only. The certificate freezes the integer vector."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np
from math import comb, factorial, sqrt


def propose(p,q,n,c):
    A=np.zeros((n+2,n+1))
    for i in range(n+1):
        z=2*i+p+q
        A[i,i]=(1+(p*p-q*q)/(z*(z+2)))/2-c
        j=i+1
        offdiag=-sqrt(j*(j+p)*(j+q)*(j+p+q)/((z+1)*(z+3)))/(z+2)
        A[i+1,i]=offdiag
        if i<n:
            A[i,i+1]=offdiag
    direction=np.linalg.eigh(A.T@A)[1][:,0]
    if direction[0]<0:
        direction=-direction
    vector=[]
    for i,v in enumerate(direction):
        h=factorial(i+p)*factorial(i+q)/((2*i+p+q+1)*factorial(i)*factorial(i+p+q))
        vector.append(round(float(10**12*v/sqrt(h))))
    return vector


def expand(p,q,vector):
    return [sum(w*(-1)**k*comb(i+p,i-k)*comb(i+p+q+k,k) for i,w in enumerate(vector) if i>=k)
            for k in range(len(vector))]


if __name__=="__main__":
    print(propose(4,3,24,.444))
