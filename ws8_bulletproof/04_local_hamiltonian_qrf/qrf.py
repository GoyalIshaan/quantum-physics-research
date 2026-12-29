"""Finite-coordinate QRF changes. The old frame may be relabelled or kept as a slot."""
assert __debug__, "use python3 -B"
from functools import reduce
from itertools import product
import numpy as np
from scipy.special import xlogy
from continuous import entropy
from clifford import identity,check,push,optimum

def verify_state(psi,bases,p):
    n,d=len(bases),len(p)
    assert abs(np.vdot(psi,psi)-1)<1e-11
    target=-xlogy(p,p).sum()/np.log(2)
    for j in range(1,n):
        b=np.moveaxis(psi.reshape((d,)*n),j,1).reshape(d,-1)
        assert abs(entropy(b@b.conj().T)-target)<1e-10
        w=(bases[0].conj().T@b).reshape(d,d,-1)
        sigma=w@w.conj().transpose(0,2,1)
        assert np.allclose(sigma,np.einsum('s,as,bs->sab',p,bases[j],bases[j].conj()),atol=1e-12)
        assert abs(entropy(sigma.sum(0))-target)<1e-10
        assert sum(t*entropy(r/t) for r,t in zip(sigma,p) if t>0)<1e-10

def qrf(n,d):
    omega=np.exp(2j*np.pi/d)
    z=np.eye(d)
    f=omega**np.outer(np.arange(d),np.arange(d))/np.sqrt(d)
    assert np.allclose(f.conj().T@f,z)
    points=np.array(list(product(range(d),repeat=n)))
    for control,sign,neg,swap,skip in [(0,1,1,False,False),(0,-1,-1,False,False),
                                       (0,-1,-1,True,False),(0,-1,-1,True,True),
                                       (1,-1,-1,True,True),(0,1,1,True,False)]:
        a=np.full(n,sign)
        a[control]=0
        if skip:a[1-control]=0
        y=points+points[:,control,None]*a
        y[:,control]*=neg
        inp=[f]*n
        inp[control]=z
        out=inp.copy()
        out[control]=z[:,(neg*np.arange(d))%d]
        if swap:
            y[:,[0,1]]=y[:,[1,0]]
            out[0],out[1]=out[1],out[0]
        perm=np.ravel_multi_index((y%d).T,(d,)*n)
        assert np.array_equal(np.sort(perm),np.arange(d**n))
        columns=lambda bases:np.array([reduce(np.kron,[b[:,j] for b in bases]) for j in range(d)])
        rays=columns(inp)
        target=columns(out)
        phases=omega**(-a.sum()*np.arange(d)**2)
        assert np.allclose(rays,phases[:,None]*target[:,perm],atol=1e-12)
        for p in [np.ones(d)/d,np.arange(1,d+1)*2/(d*(d+1)),np.array([.99,.01]+[0.]*(d-2))]:
            alpha=np.sqrt(p)*np.exp(.31j*np.arange(d))
            v=alpha@rays
            w=np.empty_like(v)
            w[perm]=v
            verify_state(v,inp,p)
            verify_state(w,out,p)
            assert np.isclose(entropy(np.diag(p))/np.log2(d),1)==np.allclose(p,1/d)
def binary(n):
    m=n-1
    unit=np.eye(n,dtype=int)
    fan=unit.copy()
    fan[1:,0]=1
    wall=unit+np.eye(n,k=-1,dtype=int)
    prefix=np.tri(n,dtype=int)
    ones=np.ones(n,dtype=int)
    for M,inv in ((fan,fan),(wall,prefix),(prefix,wall)):
        assert np.array_equal((M@inv)%2,unit)
        cols=[]
        for j in range(n):
            cols.extend([sum(int(M[k,j])<<(2*k) for k in range(n)),
                         sum(int(inv[j,k])<<(2*k+1) for k in range(n))])
        u=check(tuple(cols))
        for a,L in [(1,M),(2,inv.T)]:
            even=all(push(u,a^(a<<(2*i))).bit_count()%2==0 for i in range(1,n))
            assert even==np.array_equal((L.T@ones)%2,ones)
            assert even==(M is fan and a==1 and n%2==1)
        if M is fan:
            assert all(push(u,2^(1<<(2*j)))==2^(1<<(2*j)) for j in range(1,n))
            assert push(u,1)==sum(1<<(2*j) for j in range(n))
            if n<=7:assert optimum(u)==2*m
        if M is wall:
            assert push(u,2<<(2*m))==sum(2<<(2*j) for j in range(n))
            assert push(u,2^(2<<2))==2<<2
            assert all(push(u,1<<(2*j)).bit_count()==(1 if j==m else 2) for j in range(n))
            if n<=7:assert optimum(u)==(2*m if n<=4 else n+m//2)
if __name__=='__main__':
    for n in range(3,17):binary(n)
    for d in range(2,9):
        for n in range(3,9):
            if d**n<=5000:qrf(n,d)
        print('checked QRF d',d,flush=True)
