"""Independent attack on W2. Also tests the W1 entropy constants."""
assert __debug__
import numpy as np
from scipy.special import entr
from numpy.linalg import norm, eigh
from functools import reduce

rng=np.random.default_rng(876401)
I,X,Y,Z=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])])
pa=[X,Y,Z]
def kron(seq): return reduce(np.kron,seq)
def local(a,j,n): return kron([a if k==j else I for k in range(n)])
def rand(*s): return rng.normal(size=s)+1j*rng.normal(size=s)
def unit(v): return v/norm(v,axis=-1,keepdims=True)
def H(x): return entr(np.maximum(0,x))/np.log(2)
def F(x): return 1-H((1+x)/2)-H((1-x)/2)
def G(x):
    u=(1-x)/2
    return np.where(x<=1/3,x-F(x),F(x)+u-2*F(u))
def MI(t):
    return H(t.sum(-1)).sum(-1)+H(t.sum(-2)).sum(-1)-H(t).sum((-1,-2))
def table(p,b,d):
    return np.stack([1+p+b+2*d,1-p+b,1-p-b,1+p-b-2*d],-1).reshape(np.shape(p)+(2,2))/4

def scalar():
    N=65000
    p=rng.random((N,1))
    assert np.all(p!=.5)
    q=1-p
    a,b=[unit(rng.normal(size=(N,3)))*rng.random((N,1))**.15 for _ in range(2)]
    R=lambda x:norm(x,axis=1,keepdims=True)
    e=1+F(R(p*a+q*b))-p*F(R(a))-q*F(R(b))
    for v in [R(p*a-q*b)**2,p*q*R(a-b)**2]:
        margin=2*np.log(2)*e-1+v
        print('W1 mixed',N,margin.min())
        assert margin.min()>-1e-12
    N=130000
    p=rng.random(N)
    p[:4]=[0,1,1/3,.5]
    u=1-p
    t=u*rng.random(N)
    t[::5]=u[::5]/2
    b=2*np.sqrt(t*(u-t))*rng.uniform(-1,1,N)
    b[::3]=2*np.sqrt(t*(u-t))[::3]
    d=p*rng.uniform(-1,1,N)
    d[::4]=np.clip(-b/2,-p,p)[::4]
    j=MI(table(p,b,d))
    B=F(p)+u/2*F(np.divide(b,u,out=np.zeros(N),where=u!=0))-2*F(b/2)
    for z in [B,G(p),F(p+t)]:
        print('W2 slack',N,(z-j).min(),(z-j).mean())
        assert min(z-j)>-2e-12
    assert np.max(abs(MI(table(p,u,-np.minimum(p,u/2)))-G(p)))<1e-12
    x=rng.uniform(.001,.999,N)
    Q=rng.uniform(.0001,1,N)/(1+x*x)
    def D(y):return (1+x)*np.log1p(x)-(1-x)*np.log1p(-x)-x*np.log(2/y-1-x*x)-2*np.arctanh(y*x)
    assert D(Q).max()<1e-12 and np.max(abs(D(1)))<1e-12
    assert min(D(Q+1e-6)-D(Q))>-1e-12
    for z in [.1,.25,.5,.75,.9]:print(z,F(z),G(z))

def reduced(r,n,j):
    v=np.moveaxis(r.reshape([2]*(2*n)),[0,j,n,n+j],[0,1,2,3])
    return np.trace(v.reshape(4,4,2**(n-2),-1),axis1=2,axis2=3)
def compression():
    n=6
    D=2**n
    sites=range(1,n)
    M=[sum(local(a,j,n) for j in sites)/(n-1) for a in pa]
    W=sum(v@v for v in M)
    l,U=eigh(W)
    for eta in [1e-8,.23,.69,1.6]:
        P=U[:,l>eta]@U[:,l>eta].conj().T
        if eta==1e-8: assert norm(P-np.eye(D))<1e-10
        if eta==1.6: assert norm(P)<1e-10
        assert P.trace().real/D<=3/(eta*len(sites))+1e-9
        for a in [I,*pa]:
            for v in M:
                z=local(a,0,n)@v
                assert norm(z-P@z@P,2)<=2*np.sqrt(eta)+1e-10
        for k in [1,4,D]:
            v=rand(D,k)
            rho=v@v.conj().T/norm(v)**2
            R=rho-P@rho@P
            N=np.trace(R.reshape(2,D//2,2,-1),axis1=1,axis2=3)
            E=sum(reduced(R,n,j) for j in sites)/len(sites)-np.kron(N,I/2)
            assert norm(E,'nuc')<=np.sqrt(48*eta)+1e-10
    print('compression checked including zero and full P')

def paths():
    # Use a single Haar draw for both roots, all words and adaptive tests.
    h=4
    for D in [128,256,512]:
        d=D//2
        U,R=np.linalg.qr(rand(D,D))
        U*=np.sign(R.diagonal().real)
        def root():
            v=np.linalg.qr(rand(d,2))[0]
            return np.kron(I,v)
        roots=[root(),U.conj().T@root()]
        P,Q=[r@r.conj().T for r in roots]
        mx=[]
        for rep in range(3):
            def axis():
                return np.kron(sum(x*a for x,a in zip(unit(rng.normal(size=3)),pa)),np.eye(d))
            A=axis()
            B=U.conj().T@axis()@U
            blocks=roots.copy()
            for i in range(2*h):
                blocks.append(([B,A][(i+i//2)%2])@blocks[i])
            V=np.column_stack(blocks)
            L,E=eigh(V.conj().T@V)
            Z=V@(E/np.sqrt(L))@E.conj().T
            delta=norm(Z-V,2)
            W=np.hsplit(Z,len(blocks))
            mx.append(max(norm(v.conj().T@w,2) for i,v in enumerate(blocks) for w in blocks[:i]))
            assert norm(Z.conj().T@Z-np.eye(len(L)),2)<1e-10
            for i in range(2*h):
                assert norm([B,A][(i+i//2)%2]@W[i]-W[i+2],2)<=2*delta+1e-10
            for k in [1,3,8]:
                y=rand(D,k)/np.sqrt(D)+Z@rand(Z.shape[1],k)/np.sqrt(len(L))
                y/=norm(y)
                c=[w.conj().T@y for w in W]
                mass=np.array([norm(v)**2 for v in c])
                stop=2*(2+mass[2:].reshape(-1,2).sum(1).argmin())
                terminal=mass[stop-2:stop].sum()
                assert terminal<=1/h+1e-10
                res=y-sum(w@v for w,v in zip(W[:stop],c))
                r=norm(res)**2
                cost=[]
                for color,(op,proj) in enumerate([(A,P),(B,Q)]):
                    edges=[i for i in range(stop-2) if (i+i//2)%2!=color]
                    t=r/2+sum(mass[i+2] for i in edges)
                    cost.append(t)
                    bound=2*np.sqrt(t*(1-mass[color]-t))
                    paired=2*sum(np.vdot(c[i],c[i+2]).real for i in edges)
                    rem=np.vdot(res,op@res).real
                    assert abs(rem)<=r+1e-12 and abs(paired+rem)<=bound+1e-10
                    y0=y-proj@y
                    b=np.vdot(y0,op@y0).real
                    # root projection error <=2 delta, matched columns <=2 delta
                    assert abs(b-paired-rem)<=10*delta+3*np.sqrt(terminal)+1e-10
                assert abs(sum(cost)+sum(mass[:2])-1)<1e-10
        print('two paths, D, largest block cosine',D,max(mx))
    # Adversarial saturation of BOTH residual terms, alternating matching.
    m=rng.dirichlet(np.full(23,.22),size=50000)
    ts=0
    for col in [0,1]:
        i=np.array([l for l in range(20) if (l+l//2)%2!=col])
        t=m[:,-1]/2+m[:,i+2].sum(1)
        ts+=t
        b=m[:,-1]+2*np.sqrt(m[:,i]*m[:,i+2]).sum(1)
        assert np.max(b*b-4*t*(1-m[:,col]-t))<1e-12
    assert np.max(abs(ts+m[:,0]+m[:,1]-1))<1e-12
    print('50000 simultaneous matching tests')

if __name__=='__main__':
    scalar()
    compression()
    paths()
