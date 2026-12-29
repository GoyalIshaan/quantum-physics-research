"""MSB-first conventions. Run with python3 -B."""
import os
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.optimize import minimize
from scipy.special import xlogy
from scipy.linalg import hadamard
from scipy.fft import dct
from functools import lru_cache
assert __debug__
I,X,Y,Z=P=np.array([[[1,0],[0,1]],[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
PP=np.einsum('aij,bkl->abikjl',P,P).reshape(16,16)
def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)
def fourier(n):
    return np.fft.ifft(np.eye(n),axis=0,norm='ortho')
def mode(n,kind='FT'):
    if kind=='FT': return fourier(n)
    if kind=='DCT': return dct(np.eye(n),type=2,axis=0,norm='ortho')
    assert kind=='WH'
    return hadamard(n)/np.sqrt(n)
def fock(F):
    n=len(F)
    U=np.zeros((2**n,2**n),complex)
    U[0,0]=1
    for r in range(1,n+1):
        ind=[x for x in range(2**n) if x.bit_count()==r]
        occ=np.array([[j for j in range(n) if x>>(n-1-j)&1] for x in ind])
        U[np.ix_(ind,ind)]=np.linalg.det(F[occ[:,None,:,None],occ[None,:,None,:]])
    return U
def wall(n,step=1):
    x=np.arange(2**n)
    return np.eye(2**n)[:,x^(x>>step)]
def ghz(word,phase=1):
    cols={'Z':I,'X':fourier(2),'Y':np.diag([1,1j])@fourier(2),'0':I[:,[0,0]]}
    v=np.array([[1,phase]],complex)
    for a in word:
        v=np.einsum('ia,ja->ija',v,cols[a]).reshape(-1,2)
    return v.sum(axis=1)/np.sqrt(2)
def wallword(n):
    if n==4:return 'XZXZ',1j
    return ('Z'+'Y'*(n%2)+'X'*(n-1-n%2)),1
def entropy(r):
    p=np.clip((1-r)/2,0,1)
    return -(xlogy(p,p)+xlogy(1-p,1-p))/np.log(2)
@lru_cache(None)
def index(n,s):
    a=np.arange(2**n).reshape([2]*n)
    return np.stack([np.moveaxis(a,(s,j),(0,1)).reshape(4,-1) for j in range(n) if j!=s])
def frame(v,idx,u):
    # Pauli expansion of each sender-receiver reduction
    w=v[idx]
    R=((w@w.conj().transpose(0,2,1)).reshape(-1,16)@PP.conj().T).real.reshape(-1,4,4)
    b=R[:,0,1:]
    r=np.linalg.norm(b,axis=1)
    q=np.einsum('ja,jab->jb',u,R[:,1:])
    t=R[:,0,None,:]+np.array([1,-1])[None,:,None]*q[:,None,:]
    p=np.maximum(t[:,:,0],1e-15)
    y=t[:,:,1:]/p[:,:,None]
    a=np.linalg.norm(y,axis=2)
    score=entropy(r)-.5*(p*entropy(a)).sum(axis=1)
    def slope(x):
        return -np.arctanh(np.minimum(x,1-2e-15))/(np.log(2)*np.maximum(x,1e-20))
    d=slope(a)
    G=np.empty_like(t)
    G[:,:,1:]=d[:,:,None]*y
    G[:,:,0]=entropy(a)-d*a*a
    g=(G[:,1]-G[:,0])*.5
    B=np.empty_like(R)
    B[:,0]=-G.mean(axis=1)
    B[:,0,1:]+=slope(r)[:,None]*b
    B[:,1:]=u[:,:,None]*g[:,None,:]
    gu=np.einsum('jab,jb->ja',R[:,1:],g)
    h=(B.reshape(-1,16)@PP).reshape(-1,4,4)@w
    gv=(np.bincount(idx.ravel(),h.real.ravel())+1j*np.bincount(idx.ravel(),h.imag.ravel()))*2
    return score,gv,gu
def fit(U,s,t,rng,common=False,start=None,chart=None,steps=200):
    D=len(U); n=D.bit_length()-1; m=n-1
    ids=index(n,s),index(n,t)
    k=1 if common else m
    if start is None:
        v=unit(rng.normal(size=D)+1j*rng.normal(size=D))
        axes=unit(rng.normal(size=(2,k,3)))
    else:v,axes=start
    if chart is not None:v=chart.seed(rng)
    x=np.r_[v.view(float),axes.ravel()]
    def fun(x,read=False):
        z=x[:-6*k].view(complex)
        raw,back=(z,None) if chart is None else chart.map(z)
        v=unit(raw)
        a=x[-6*k:].reshape(2,k,3)
        u=unit(a)
        c,g,h=frame(v,ids[0],np.broadcast_to(u[0],(m,3)))
        d,j,l=frame(U@v,ids[1],np.broadcast_to(u[1],(m,3)))
        if read:return (c.sum()+d.sum())/m,v,u
        g=g+U.conj().T@j
        g=(g-v*np.vdot(v,g).real)/np.linalg.norm(raw)
        if back is not None:g=back(g)
        h=np.stack((h,l))
        if common:h=h.sum(axis=1,keepdims=True)
        h=(h-u*(h*u).sum(axis=-1,keepdims=True))/np.linalg.norm(a,axis=-1,keepdims=True)
        return -(c.sum()+d.sum()),-np.r_[g.view(float),h.ravel()]
    if steps==0:return x,fun
    result=minimize(fun,x,jac=True,method='L-BFGS-B',options=dict(maxiter=steps,ftol=1e-13,gtol=1e-8,maxcor=7))
    out=fun(result.x,True)
    assert -1e-9<=out[0]<=2+1e-9
    return out
