"""Feasible joint state/axis optimization. Run with python3 -B haar.py."""
assert __debug__
import sys
if sys.flags.optimize:
    raise RuntimeError("assertions required")
import os
for key in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp
import time, csv

pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def normal(rng,shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)
def haar(rng,d):
    q,r=np.linalg.qr(normal(rng,(d,d)))
    z=np.diag(r)
    return q*(z/abs(z))
def ghz(d):
    g=np.zeros((d,1),complex)
    g[[0,-1]]=2**-.5
    return g
def unit(a):
    return a/np.linalg.norm(a)
def normalize(v):
    return v/np.linalg.norm(v,axis=-1,keepdims=True)
def indices(n):
    return np.array([np.arange(2**n).reshape((2,)*n).swapaxes(1,j).reshape(4,-1)
                     for j in range(1,n)])
def pack(x,v):
    return np.r_[x.ravel().view(float),v.ravel()]
def unpack(z,m):
    return z[:-6*m].view(complex).reshape(2**(m+1),-1),z[-6*m:].reshape(2,m,3)
def entlog(r):
    # Homogeneous conditional entropy -Tr R log(R/Tr R), and its negative gradient
    e,u=np.linalg.eigh(r)
    e=np.maximum(e,1e-16)
    logs=np.log2(e/e.sum(axis=-1,keepdims=True))
    return -(e*logs).sum(axis=-1),(u*logs[...,None,:])@u.conj().swapaxes(-1,-2)
class Problem:
    def __init__(self,U,n):
        self.U=U
        self.m=n-1
        self.idx=indices(n)
        self.inv=self.idx.reshape(self.m,-1).argsort(axis=1)
    def evaluate(self,z,weights,temperature=0):
        m=self.m
        x,v=unpack(z,m)
        y,a=unit(x),normalize(v)
        b=np.stack([y,self.U@y])[:,self.idx].reshape(2,m,4,-1)
        r=(b@b.conj().swapaxes(-1,-2)).reshape(2,m,2,2,2,2)
        P=(np.eye(2)+np.einsum('fmi,iab,s->fmsab',a,pauli,[1,-1]))/2
        rr=np.einsum('fmsab,fmbiaj->fmsij',P,r)
        se,L=entlog(rr.sum(axis=2))
        sc,C=entlog(rr)
        scores=(se-sc.sum(axis=2)).mean(axis=1)
        if temperature:
            t=-weights*scores/temperature
            val=-temperature*logsumexp(t)
            w=weights*np.exp(t-logsumexp(t))
        else:
            val=weights@scores
            w=weights
        H=C-L[:,:,None]
        op=np.einsum('fmsab,fmsij->fmaibj',P,H).reshape(2,m,4,4)
        gv=np.einsum('kab,fmji,fmbiaj->fmk',pauli,H[:,:,0]-H[:,:,1],r).real*.5
        gv-=a*(a*gv).sum(axis=-1,keepdims=True)
        gv*=w[:,None,None]/(m*np.linalg.norm(v,axis=-1,keepdims=True))
        gb=(op@b).reshape(2,m,len(y),-1)
        gy=np.take_along_axis(gb,self.inv[None,:,:,None],axis=2).mean(axis=1)
        gx=w[0]*gy[0]+w[1]*(self.U.conj().T@gy[1])
        gx=(gx-y*np.vdot(y,gx).real)*2/np.linalg.norm(x)
        return -val,-pack(gx,gv),scores
    def solve(self,start,w,temp,steps):
        x,v=unpack(start,self.m)
        z=pack(unit(x),normalize(v))
        for t in temp:
            sol=minimize(lambda a:self.evaluate(a,w,t)[:2],z,method='L-BFGS-B',jac=True,
                options=dict(maxiter=steps,ftol=3e-12,gtol=2e-7,maxcor=15))
            assert np.isfinite(sol.fun)
            x,v=unpack(sol.x,self.m)
            z=pack(unit(x),normalize(v))
        return z,self.evaluate(z,w)[2]
def independent(U,n,z):
    x,v=unpack(z,n-1)
    assert abs(np.linalg.norm(x)-1)<1e-10 and np.max(abs(np.linalg.norm(v,axis=-1)-1))<1e-10
    def S(mat):
        ev=np.linalg.eigvalsh(mat)
        assert min(ev)>-1e-10
        ev=ev[ev>1e-15]
        return -ev@np.log2(ev)
    out=[]
    for y,axes in zip([x,U@x],v):
        c=[]
        for j,u in enumerate(axes,1):
            a=y.reshape((2,)*n+(-1,)).swapaxes(1,j).reshape(2,2,-1)
            b=np.einsum('ab,bik->aik',np.linalg.eigh(sum(u[:,None,None]*pauli))[1].conj().T,a)
            cond=[q@q.conj().T for q in b]
            c.append(S(sum(cond))-sum(S(q) for q in cond)+S(np.diag([np.trace(q) for q in cond])))
        out.append(np.mean(c))
    return np.array(out)
def check_grad():
    rng=np.random.default_rng(81)
    for n in (3,5,7):
        prob=Problem(haar(rng,2**n),n)
        for r in (1,2,4):
            z=pack(unit(normal(rng,(2**n,r))),normalize(rng.normal(size=(2,n-1,3))))
            for t in (0,.01):
                w=np.array([.31,.82])
                val,g,s=prob.evaluate(z,w,t)
                assert np.max(abs(s-independent(prob.U,n,z)))<1e-10
                h=unit(rng.normal(size=z.shape))
                fd=(prob.evaluate(z+1e-6*h,w,t)[0]-prob.evaluate(z-1e-6*h,w,t)[0])/2e-6
                assert abs(fd-g@h)<1e-7
def run(n,trial):
    rng=np.random.default_rng([817229,n,trial])
    d=2**n
    U=haar(rng,d)
    assert np.linalg.norm(U@U.conj().T-np.eye(d))<1e-10
    prob=Problem(U,n)
    g=ghz(d)
    f=U.conj().T@g
    axes=np.zeros((2,n-1,3));axes[:,:,2]=1
    def rand(r):
        return pack(unit(normal(rng,(d,r))),normalize(rng.normal(size=axes.shape)))
    out={'U':U}
    rows=[]
    def record(label,z,s):
        assert np.max(abs(independent(U,n,z)-s))<1e-9
        assert min(s)>-1e-10 and max(s)<1+1e-10
        out[label]=z
        x,_=unpack(z,n-1)
        purity=np.linalg.norm(x.conj().T@x)**2
        rows.append([n,trial,label,*s,purity])
    def lift(z):
        x,v=unpack(z,n-1)
        return pack(unit(np.c_[x,.08*unit(normal(rng,(d,1)))]),v)
    for rank in (1,2):
        label='pure' if rank==1 else 'mix'
        starts=[rand(rank) for _ in range(4 if rank==1 else 2)]
        starts.append(pack(unit(g+f if rank==1 else np.c_[g,f]),axes))
        if rank==2:
            starts.append(lift(out['pure_sym']))
        def best(starts,w,temps,steps):
            choices=[prob.solve(z,w,temps,steps) for z in starts]
            return max(choices,key=lambda a:min(a[1]*w) if temps[0] else a[1]@w)
        z,s=best(starts,np.ones(2),[.04,.002,.00002,2e-7],90)
        record(label+'_sym',z,s)
        for side in (0,1):
            prev=z
            for i in (1,2):
                w=np.ones(2);w[side]=[.6,.25][i-1]
                key='_ray%d%d'%(side,i)
                init=[prev]
                if rank==2: init.append(lift(out['pure'+key]))
                prev,sc=best(init,w,[.01,.0001,1e-6],65)
                record(label+key,prev,sc)
        center=best([z,rand(rank)]+([lift(out['pure_w45'])] if rank==2 else []),
                    np.ones(2),[0],170)
        record(label+'_w45',*center)
        for side in (0,1):
            prev=center[0]
            for deg in ([30,15,0] if side==0 else [60,75,90]):
                w=np.array([np.cos(np.deg2rad(deg)),np.sin(np.deg2rad(deg))])
                w[w<1e-12]=0
                key='_w%d'%deg
                init=[prev,pack(unit((g,f)[side] if rank==1 else np.c_[(g,f)[side],.03*(f,g)[side]]),axes)]
                if rank==2: init.append(lift(out['pure'+key]))
                prev,sc=best(init,w,[0],130)
                record(label+key,prev,sc)
    np.savez_compressed('haar_%d_%d.npz'%(n,trial),**out)
    return rows
if __name__=='__main__':
    check_grad()
    print('independent score and directional derivatives PASS',flush=True)
    with open('haar.csv','w',newline='') as file:
        writer=csv.writer(file)
        writer.writerow(['n','draw','search','c1','c2','purity'])
        for trial in range(4):
            for n in range(3,8):
                t=time.time()
                rows=run(n,trial)
                writer.writerows(rows);file.flush()
                print(n,trial,round(time.time()-t,2),[tuple(round(float(v),7) for v in r[3:]) for r in rows if 'sym' in r[2]],flush=True)
