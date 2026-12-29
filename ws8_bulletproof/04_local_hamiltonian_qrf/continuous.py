"""Continuous feasible Holevo scores for independent Haar U(4) gates."""
assert __debug__, "use python3 -B"
import os
for k in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from scipy.optimize import minimize
from scipy.special import xlogy
import csv,sys

I,X,Y,Z=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
xyz=np.array([X,Y,Z])
def haar(k,rng):
    a=rng.normal(size=(k,k))+1j*rng.normal(size=(k,k))
    q,r=np.linalg.qr(a)
    v=q*(r.diagonal()/abs(r.diagonal()))
    assert np.allclose(v.conj().T@v,np.eye(k),atol=2e-13)
    return v

def circuit(n,d,rng):
    size=2**n
    u=np.eye(size,dtype=complex)
    for layer in range(d):
        for i in range(layer%2,n-1,2):
            v=haar(4,rng)
            if d==1:
                f=np.kron(Y,Y)
                ev=np.linalg.eigvals(f@v.T@f@v)
                assert min(abs(a-b) for j,a in enumerate(ev) for b in ev[:j])>1e-9
            u=np.einsum('ab,lbr->lar',v,u.reshape(2**i,4,-1)).reshape(size,size)
    assert np.max(abs(u.conj().T@u-np.eye(size)))<2e-13
    return u

def normalize(t):
    norm=np.linalg.norm(t,axis=-1,keepdims=True)
    assert norm.min()>1e-12
    return t/norm,norm

def unpack(x,size):
    psi,r=normalize(x[:2*size].view(complex))
    axes,s=normalize(x[2*size:].reshape(2,-1,3))
    return psi,r,axes,s

def entropy_gradient(a):
    # -tr A log A + tr A log tr A, derivative -log(A/tr A)
    w,v=np.linalg.eigh(a)
    assert w.min()>-1e-12
    l=-np.log2(w.clip(1e-15)/w.sum(-1,keepdims=True).clip(1e-15))
    return (w*l).sum(-1),(v*l[...,None,:])@v.conj().swapaxes(-1,-2)

def objective(u):
    size=len(u)
    n=size.bit_length()-1
    idx=np.stack([np.arange(size).reshape((2,)*n).swapaxes(1,j).reshape(2,2,-1) for j in range(1,n)])
    back=idx.reshape(n-1,-1).argsort(axis=1)
    dirs=np.array([0,1,-1])
    def fn(x):
        psi,r,axes,s=unpack(x,size)
        both=np.stack([psi,u@psi])
        w=both[:,idx].reshape(-1,2,2,size//4)
        p=np.einsum('ki,iab->kab',axes.reshape(-1,3),xyz)
        proj=(I+dirs[None,:,None,None]*p[:,None,:,:])/2
        proj[:,0]=I
        pw=np.einsum('ktab,kbcr->ktacr',proj,w)
        rho=np.einsum('ktacr,kadr->ktcd',pw,w.conj())
        ent,grad=entropy_gradient(rho)
        val=(ent[:,0]-ent[:,1:].sum(1)).sum()
        grad[:,1:]*=-1
        dw=np.einsum('ktcd,ktadr->kacr',grad,pw).reshape(2,n-1,size)
        db=np.take_along_axis(dw,back[None],axis=-1).sum(1)
        dp=db[0]+u.conj().T@db[1]
        dx=2*(dp-psi*np.vdot(psi,dp).real)/r
        gw=np.einsum('kcd,kbdr->kbcr',(grad[:,1]-grad[:,2])/2,w)
        ga=np.einsum('kab,iab->ki',np.einsum('kacr,kbcr->kab',w.conj(),gw),xyz).real.reshape(axes.shape)
        da=(ga-(ga*axes).sum(-1,keepdims=True)*axes)/s
        return -val/(n-1),-np.r_[dx.view(float),da.ravel()]/(n-1)
    return fn

def entropy(a):
    w=np.linalg.eigvalsh(a).clip(0,1)
    return -xlogy(w,w).sum()/np.log(2)
def direct(psi,axes):
    # Independent evaluation by projecting amplitudes in sender eigenbases
    n=len(axes)+1
    assert abs(np.vdot(psi,psi)-1)<1e-11
    vals=[]
    for j,axis in enumerate(axes,1):
        assert abs(axis@axis-1)<1e-10
        v=np.linalg.eigh(sum(a*b for a,b in zip(axis,xyz)))[1]
        t=np.moveaxis(psi.reshape((2,)*n),j,1).reshape(2,-1)
        b=(v.conj().T@t).reshape(2,2,-1)
        rows=b@b.conj().transpose(0,2,1)
        val=entropy(rows.sum(0))
        for mat in rows:
            p=mat.trace().real
            if p>1e-15: val-=p*entropy(mat/p)
        vals.append(val)
    assert min(vals)>-1e-10 and max(vals)<1+1e-10
    return np.mean(vals)

def start(n,u,rng,k):
    # random LU-GHZ seeds in alternating frames
    pairs=[haar(2,rng) for _ in range(n)]
    a,b=1,1
    for v in pairs:
        a,b=np.kron(a,v[:,0]),np.kron(b,v[:,1])
    psi=(a+b)/np.sqrt(2)
    if k%2: psi=u.conj().T@psi
    psi=psi+.012*(rng.normal(size=len(u))+1j*rng.normal(size=len(u)))/np.sqrt(len(u))
    axes=[]
    for v in [psi,u@psi]:
        for j in range(1,n):
            w=np.moveaxis(v.reshape((2,)*n),j,1).reshape(4,-1)
            t=np.einsum('ab,ijba->ij',w@w.conj().T,correlators).real
            axes.append(np.linalg.svd(t)[0][:,0])
    return np.r_[psi.view(float),np.ravel(axes)/np.sqrt(2*n-2)]
correlators=np.array([[np.kron(a,b) for b in xyz] for a in xyz])

def fit(n,d,i,starts=6):
    rng=np.random.default_rng([80104,n,d,i])
    u=circuit(n,d,rng)
    fn=objective(u)
    best=-1
    for k in range(starts):
        x=start(n,u,rng,k)
        if i==0 and k==0:
            test=np.random.default_rng(31).normal(size=len(x))
            test/=np.linalg.norm(test)
            err=(fn(x+1e-6*test)[0]-fn(x-1e-6*test)[0])/2e-6-fn(x)[1]@test
            assert abs(err)<1e-6,err
        res=minimize(fn,x,jac=True,method='L-BFGS-B',options=dict(maxiter=180,ftol=1e-12,gtol=1e-8))
        psi,_,axes,_=unpack(res.x,len(u))
        a,b=direct(psi,axes[0]),direct(u@psi,axes[1])
        assert abs(a+b+res.fun)<1e-10 and a+b>=-fn(x)[0]-1e-10
        if a+b>best:
            best=a+b
            record=[n,d,i,a,b,best,k,res.nit,int(res.success)]
            witness=res.x.copy()
    assert best>=1-1e-8
    return record,witness

if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 16
    data={}
    with open('haar.csv','w',newline='') as out:
        wr=csv.writer(out)
        wr.writerow(['n','depth','sample','c1_feasible','c2_feasible','sum','start','iterations','success'])
        for n in range(4,8):
            for d in range(1,5):
                vals=[]
                for i in range(N):
                    row,data[f'w{n}_{d}_{i}']=fit(n,d,i)
                    wr.writerow(row)
                    vals.append(row[5])
                out.flush()
                print(n,d,np.mean(vals),np.std(vals,ddof=1),flush=True)
    np.savez_compressed('witnesses.npz',**data)
