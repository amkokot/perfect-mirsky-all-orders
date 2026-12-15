"""Optional numerical search. Only verify1216.py checks the resulting constants."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import json
import numpy as np
from scipy.optimize import minimize
from math import *
def tryit(h,H,T,z,opt=None,val=.001):
 L=2*pi/(h-1)-pi/H;R=3*pi/h
 c=cos(pi/H);D=cos(pi/h)
 k=np.arange(h); other=np.nonzero(k!=1)[0]
 U=np.exp(2j*pi*np.outer(k,k)/h)
 F=np.zeros((h,h,h),complex)
 for i in k:F[i]=np.outer(U[i].conj(),c*U[i]-np.exp(-1j*L)*U[(i+1)%h])
 def mat(w,A,B,u=None):
    if u is None:u=w*0
    vprice=D*w+c*u;w=np.exp(-1j*R)*w+np.exp(-1j*L)*u
    C=[]
    A=A.copy();B=B.copy()
    for j in k:B[j,j]=vprice[j]-A[j,j]
    for j in other:
        a,b=(U[l,1-j]for l in (1,2))
        u,v=((w[j]*U[l,1]+w[1].conjugate()*U[l,-j])/2 for l in (1,2))
        B[j,1]=(v-u)/(b-a)
        B[1,j]=B[j,1].conjugate()
        A[j,1]=u-a*B[j,1]
        A[1,j]=A[j,1].conjugate()
    if h%2:
        r=(h+1)//2
        for j in other:
            if j==r:continue
            A[j,r]=(w[j]*U[2,r] + w[r].conjugate()*U[2,-j])/2-U[2,r-j]*B[j,r]
            A[r,j]=A[j,r].conjugate()
    for l in k:
        M=A+B*np.outer(U[l].conj(),U[l])-np.outer(w,U[l])
        if l in (1,2):assert np.max(np.abs((M+M.T.conj())[:,1]))<1e-10
        C.append(M)
    C.append(B)
    C.append(A)
    out=np.zeros((h+2,h+2,h+2),complex)
    out[:,:h,:h]=np.array(C)
    out[-1,:h,h]=-w
    return (out+out.transpose(0,2,1).conj())/2
 Z=np.zeros((h,h),complex)
 W=np.eye(h)
 base=mat(W[1],Z,Z);mats=[];bounds=[]
 for j in other:mats.append(mat(W[j],Z,Z));bounds.append((0,6))
 for j in other:mats.append(mat(W[0]*0,Z,Z,W[j]));bounds.append((0,0 if j==(h+1)/2 else 6))
 for a in range(h):
    E=Z.copy();E[a,a]=1
    mats.append(mat(W[0]*0,E,Z));bounds.append((None,None))
 for a in other:
  for b in other:
   if a<b:
    for s in [1,1j]:
     E=Z.copy();E[a,b]=s;E[b,a]=s.conjugate()
     mats.extend([mat(W[0]*0,E,Z),mat(W[0]*0,Z,E)]);bounds.extend([(None,None)]*2)
 ix=len(mats)
 for j in range(h+2):
    if j in (1,2):continue
    for a in k:
        M=base*0;M[j,:h,:h]=(F[a]+F[a].T.conj())/2;mats.append(M);bounds.append((0,None))
    for a in k:
        for j0 in [-1,1]:
            M=base*0;M[j,:h,:h]=j0*np.outer(U[a].conj(),U[a]);M[j,-1,-1]=-j0*(1 if j0==1 else z*z);mats.append(M);bounds.append((0,None))
    M=base*0;M[j,:h,:h]=-np.eye(h);M[j,-1,-1]=1/{(8,7):1.192,(7,12):1.146,(7,6):1.259,(6,10):1.193,(6,5):1.39}[h,H];mats.append(M);bounds.append((0,None))
 M=base*0;M[-1,-1,-1]=-T*T;M[-1,h,h]=1;mats.append(M);bounds.append((0,None))
 M=base*0;M[-1,-1,-1]=1;M[-2,-1,-1]=-1;mats.append(M);bounds.append((None,None))
 mats=np.array(mats)
 target=base.copy()
 for j in range(h+2):
    if j in (1,2):target[j,1,1]=1;target[j,-1,-1]=1
    if j!=h+1:target[j,h,h]=1
 if h%2:target[2,(h+1)//2,(h+1)//2]+=1
 target-=val*np.eye(h+2)
 x0=np.zeros(len(mats)); x0[:h-1]=1; x0[2*h-2:h*3-2]=D*.5
 if opt is not None:x0=opt
 def fn(x):
    Y=target+np.tensordot(x,mats,axes=1)
    eig,Q=np.linalg.eigh(Y)
    eig=np.minimum(eig,0)
    V=(Q*eig[:,None,:])@Q.transpose(0,2,1).conj()
    return .5*(eig*eig).sum(),np.real(mats.reshape(len(mats),-1)@V.conj().flatten())
 opt=minimize(fn,x0,method="L-BFGS-B",jac=True,bounds=bounds,options={'maxiter':2300,'ftol':1.e-16,'gtol':1.e-9,'maxcor':25})
 x=opt.x;Y=target+np.tensordot(x,mats,axes=1)
 print(h,H,T,opt.nit,round(np.linalg.eigvalsh(Y).min()+val,7),round(opt.fun,8),np.round(x[:h-1],3))
 return x

if __name__=="__main__":
 rows=[]
 for h,H,z,T in [(6,5,.635,.10),(6,10,.823,.27),(7,6,.722,.30),(7,12,.861,.42),(8,7,.781,.43)]:
    x=tryit(h,H,T,z,val=.0004)
    rows.append(np.rint(x*10**8).astype(int).tolist())
 with open("prices1216.json","x")as f:json.dump(rows,f,separators=(',',':'))
