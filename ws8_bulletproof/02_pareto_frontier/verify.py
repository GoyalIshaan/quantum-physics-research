"""Numerical stress tests of proof ingredients. No numerical certification of limits."""
assert __debug__
import sys
if sys.flags.optimize: raise RuntimeError("assertions required")
from haar import *
from clifford import sample,sp,standard,apply
from itertools import combinations
from scipy.special import xlogy
from scipy.linalg import expm
from math import comb
rng=np.random.default_rng(835109)
def h(x):
    x=np.clip(x,0,1)
    return -(xlogy(x,x)+xlogy(1-x,1-x))/np.log(2)
def F(x):return 1-h((1+x)/2)
def info(p,b,d):
    w=(1+b+d)/2
    v=1-w
    return w*F((p+d)/(2*np.maximum(w,1e-16)))+v*F((p-d)/(2*np.maximum(v,1e-16)))-F(d)
def G(p):
    return info(p,1-p,-np.minimum(p,(1-p)/2))
def balance(p,b):
    u=1-p
    return F(p)+u/2*F(b/np.maximum(u,1e-16))-2*F(b/2)
def scalar():
    p=np.linspace(0,1,10001)
    assert np.all(np.diff(G(p))>0)
    assert abs(F(.5)-.18872187554086717)<1e-14 and abs(G(.5)-.347589881390797)<1e-12
    for b in np.linspace(-1,1,81):
        t=(1-p)*(1-np.sqrt(1-b*b))/2
        v=b*(1-p)
        assert np.max(balance(p,v)-F(p+t))<1e-12
        assert np.max(info(p,v,np.clip(-v/2,-p,p))-G(p))<1e-12
    p,b,d=rng.uniform(size=(3,100000))
    b=(2*b-1)*(1-p);d=(2*d-1)*p
    I=info(p,b,d)
    assert np.max(I-balance(p,b))<1e-12 and np.max(I-G(p))<1e-12
    x,Q=rng.uniform(.001,.999,(2,100000))
    def deriv(Q):
        return ((1+x)*np.log1p(x)-(1-x)*np.log1p(-x)
                -x*np.log(2/Q-1-x*x)-2*np.arctanh(Q*x))
    assert max(abs(deriv(1)))<1e-11 and max(deriv(Q))<1e-12
    assert np.min(1/(Q*(2-Q*(1+x*x)))-1/(1-Q*Q*x*x))>-1e-12
    for _ in range(2000):
        p=rng.uniform();b=rng.uniform(-1,1)*(1-p);d=rng.uniform(-1,1)*p
        s=np.array([p+d,p-d])/2;w=s+np.array([1-p+b,1-p-b])/2
        r=normalize(rng.normal(size=(2,3)))*rng.uniform(size=(2,1))
        chi=w@F(s*np.linalg.norm(r,axis=1)/w)-F(np.linalg.norm(s@r))
        assert chi<=info(p,b,d)+1e-12
    print('scalar bounds PASS',F(.5),G(.5))
def opnorm(A):return np.linalg.norm(A,2)
def kron_site(n,j,M):
    return np.kron(np.eye(1<<j),np.kron(M,np.eye(1<<(n-j-1))))
def gt():
    for n in (3,4,5):
        m=n-1;D=2**n
        for _ in range(6):
            U=haar(rng,D)
            v=unit(normal(rng,(D,2)))
            for beta in (1.,1.1,2.,4.):
                ops=[]
                for y in (v,U@v):
                    K=np.zeros((D,D),complex)
                    cost=0;bound=2.;sh=0
                    for j,a in enumerate(y[indices(n)].reshape(m,4,-1),1):
                        R=(a@a.conj().T).reshape(2,2,2,2)
                        basis=haar(rng,2)
                        factors=[];local=np.zeros((4,4),complex)
                        for col in basis.T:
                            P=np.outer(col,col.conj())
                            C=np.einsum('ab,biaj->ij',P,R)
                            weight=np.trace(C).real
                            c,T=np.linalg.eigh(C/weight)
                            s=(1-1/n)*c+.5/n
                            L=(T*np.log(s))@T.conj().T
                            local+=np.kron(P,L)
                            K+=np.kron(P,kron_site(n-1,j-1,L))
                            cost+=weight*c@np.log(s)
                            sh+=weight*h(c[0])
                            factors.append(sum(s**beta))
                        assert opnorm(local)<=np.log(2*n)+1e-12
                        ptr=np.einsum('aibi->ab',expm(beta*local).reshape(2,2,2,2))
                        assert abs(opnorm(ptr)-max(factors))<1e-11
                        assert max(factors)<=1+1e-12
                        bound*=max(factors)
                        assert np.exp(beta*np.linalg.eigvalsh(K)).sum()<=bound*2**(m-j)+1e-10
                    assert abs(np.vdot(y,K@y).real-cost)<1e-10
                    assert cost>=-sh*np.log(2)+m*np.log(1-1/n)-1e-11
                    assert -beta*cost+np.log(bound/2)>=sh*np.log(2)-1e-10
                    ops.append(beta*K)
                A,B=ops
                a,X=np.linalg.eigh(A);b,Y=np.linalg.eigh(B)
                s=np.max(abs(Y.conj().T@U@X))**2
                lhs=np.exp(np.linalg.eigvalsh(A+U.conj().T@B@U)).sum()
                rhs=np.trace(expm(A)@U.conj().T@expm(B)@U).real
                assert lhs<=rhs+1e-10 and rhs<=s*sum(np.exp(a))*sum(np.exp(b))+1e-10
    lam=np.array([1.,.5]*10)
    for beta in (1.,1.5,2.,7.):
        logs=np.log2(lam**beta+(1-lam)**beta)
        assert abs(sum(beta*h(lam)+logs)-10)<1e-12
    print('GT PASS')
def project(M,t):
    e,V=np.linalg.eigh(M)
    return V[:,e>t]@V[:,e>t].conj().T
def compression():
    for n in range(3,8):
        m=n-1;D=2**n
        F2=sample(n,rng)
        I=standard(n)
        S=np.array([[(-1)**sp(a,b) for b in sum(F2[1:],())] for a in sum(I[1:],())])
        def means(frame):
            out=[]
            for group in [range(1,1+m//2),range(1+m//2,n)]:
                for ax in range(3):
                    T=sum(np.stack([apply(frame[j][ax],v) for v in np.eye(D)],axis=1) for j in group)
                    out.append(T/len(group))
            return out
        M,N=means(I),means(F2)
        size=m//2
        for group in (M,N):
            W=sum(a@a for a in group)
            assert abs(np.trace(W).real/D-3*(1/size+1/(m-size)))<1e-10
            P=project(W,.42)
            assert np.trace(P).real<=np.trace(W).real/.42+1e-9
            for a in group:
                assert opnorm(a@(np.eye(D)-P))<=np.sqrt(.42)+1e-10
                y=unit(normal(rng,(D,3)))
                for axis in [np.eye(D)]+[kron_site(n,0,p) for p in pauli] if group is M else [np.eye(D)]:
                    assert abs(np.vdot(y,(axis@a-P@axis@a@P)@y))<=2*np.sqrt(.42)+1e-10
        for a,b in zip(M,N):
            assert opnorm(a@b)<=opnorm(S)/size+1e-10
        W,Z=[sum(a@a for a in group) for group in (M,N)]
        assert opnorm(project(W,.42)@project(Z,.42))<=opnorm(W@Z)/.42**2+1e-9
    for m in (32,128,512):
        # A commuting block of each color, length floor(sqrt(m)).
        s=int(np.sqrt(m))
        pairs=[]
        def J(x):return x.reshape(m,2)[:,::-1].flatten()
        def new():
            v=rng.integers(0,2,(2*m,),dtype=np.int8)
            for a,b in pairs:
                v^=a*int((v@J(b))%2)^b*int((v@J(a))%2)
            return v
        for i in range(s):
            a=new()
            while not a.any():a=new()
            b=new()
            while not (a@J(b))%2:b=new()
            pairs.append((a,b))
        H=np.array([a for a,b in pairs])
        assert not ((H@np.stack([J(a) for a in H]).T)%2).any()
        sign=1.-2*H[:,1:2*s:2]
        assert opnorm(sign)<=6*np.sqrt(s)
        print('sign block',m,s,opnorm(sign)/s)
    print('compression PASS')
def benchmark():
    with open('ghz.csv','w',newline='') as out:
        w=csv.writer(out);w.writerow(['n','draw','p','type','c1_Z','c2_Z','worst_pair_trace_distance'])
        for n in (4,6,8,10,12,14):
            D=1<<n;g=ghz(D);idx=indices(n)
            axes=np.zeros((2,n-1,3));axes[:,:,2]=1
            def marginal(y):
                a=y[idx].reshape(n-1,4,-1)
                return a@a.conj().swapaxes(-1,-2)
            for i in range(5):
                # Joint law of (U^dag g, U g) by disintegrating the common scalar.
                y=unit(normal(rng,g.shape))
                x=normal(rng,g.shape);a=np.vdot(g,y)
                x=a.conjugate()*g+np.sqrt(1-abs(a)**2)*unit(x-g*np.vdot(g,x))
                assert abs(np.vdot(g,x)-np.vdot(y,g))<1e-12
                def zscore(r):
                    def S(M):
                        e=np.linalg.eigvalsh(M)
                        assert np.min(e)>-1e-9
                        return -np.sum(xlogy(np.maximum(e,0),np.maximum(e,0)),axis=-1)/np.log(2)
                    R,T=r[:,:2,:2],r[:,2:,2:]
                    return np.mean(S(R+T)-S(R)-S(T)+h(R.trace(axis1=1,axis2=2).real))
                for p in (0,.25,.5,.75,1):
                    for kind in ('mix','pure'):
                        scores=[];dist=[]
                        for vec,t in [(x,p),(y,1-p)]:
                            state=np.c_[np.sqrt(t)*g,np.sqrt(1-t)*vec]
                            if kind=='pure':state=unit(state.sum(axis=1,keepdims=True))
                            r=marginal(state);scores.append(zscore(r))
                            ideal=np.diag([1+t,1-t,1-t,1+t])/4
                            assert abs(zscore(np.array([ideal]))-F(t))<1e-12
                            e=np.max(abs(np.linalg.eigvalsh(r-ideal)).sum(axis=1))/2
                            dist.append(e)
                            # S(B), S(A) and S(AB) after Z measurement, via entropy continuity.
                            assert abs(scores[-1]-F(t))<=3*h(min(e,.5))+e*np.log2(3)+1e-9
                        w.writerow([n,i,p,kind,*scores,max(dist)])
                        if n==14: assert max(dist)<.05
    print('GHZ PASS')
def locking(U,n):
    m=n-1;k=m//2
    D=len(U)
    def lock(s):
        words=np.arange(D)
        for j in s:
            words=words[((words>>(n-1-j))^(words>>(n-1)))%2==0]
        assert len(words)==D>>k
        return words
    sets=[lock(s) for s in combinations(range(1,n),k)]
    P=np.eye(D)[:,sets[0]]
    Q=U.conj().T@P
    cosine=opnorm(Q.conj().T@P)
    if n<=8:
        mx=max(opnorm(U[np.ix_(i,j)]) for i in sets for j in sets)
        assert cosine<=mx+1e-10 and mx<=1+1e-10
        assert abs(np.linalg.eigvalsh(P@P.T+Q@Q.conj().T)[-1]-1-cosine)<1e-9
        assert np.linalg.matrix_rank(np.c_[P,Q],tol=1e-10)==min(D,2*(D>>k))
    else:mx=''
    # Simultaneously rotate all sites in both frames for one extra angle check.
    def rotated():
        L=haar(rng,2)
        for _ in range(m):L=np.kron(L,haar(rng,2))
        return L@P
    angle=opnorm(rotated().conj().T@U@rotated())
    assert angle<1+1e-10
    return k,D>>k,cosine,mx,angle
def paths(U,n):
    D=len(U);s=4
    P=np.eye(D)[:,[0,D//2]]
    Q=U.conj().T@P
    A=kron_site(n,0,pauli[0])
    B=U.conj().T@kron_site(n,0,pauli[1])@U
    T=[A,B]
    roots=[P,Q]
    blocks=roots.copy()
    edges=[[],[]]
    for j in range(1,s+1):
        for r in (0,1):
            col=(r+j)%2
            edges[col].append((len(blocks)-2,len(blocks)))
            blocks.append(T[col]@blocks[-2])
    H=np.hstack(blocks)
    error=opnorm(H.conj().T@H-np.eye(H.shape[1]))
    X,_,Y=np.linalg.svd(H,full_matrices=False)
    O=X@Y
    assert opnorm(O-H)<=error+1e-10
    V=np.split(O,len(blocks),axis=1)
    # Compare exact biases against the orthogonal chain model with residual.
    for _ in range(10):
        y=unit(O@normal(rng,(O.shape[1],2))+unit(normal(rng,(D,2))))
        pieces=[v@(v.conj().T@y) for v in V]
        z=y-sum(pieces)
        mass=[np.linalg.norm(t)**2 for t in pieces]
        ts=[];limits=[]
        for c in (0,1):
            t=sum(mass[j] for i,j in edges[c])+np.linalg.norm(z)**2/2
            u=1-mass[c]
            ts.append(t)
            ideal=sum(2*np.vdot(pieces[j],T[c]@pieces[i]).real for i,j in edges[c])+np.vdot(z,T[c]@z).real
            assert abs(ideal)<=2*np.sqrt(max(0,t*(u-t)))+1e-10
            rem=y-pieces[c]
            bias=np.vdot(rem,T[c]@rem).real
            # Summed perturbation of internal edges and the unpaired shell.
            assert abs(bias-ideal)<=12*len(V)*error+3*np.sqrt(sum(mass[-2:]))+1e-9
            limits.append(F(mass[c]+t))
            b=min(u,abs(ideal))
            assert balance(mass[c],b)<=limits[-1]+1e-9
        assert abs(sum(ts)+sum(mass[:2])-1)<1e-10
    return error
def geometry():
    with open('geometry.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['n','k','dim','cos','subset_max_Z','cos_rotated','path_gram_error'])
        for n in (4,5,6,7,8,9,10):
            U=haar(rng,2**n)
            w.writerow([n,*locking(U,n),paths(U,n) if n>=5 else ''])
    for n in (50,100,200):
        k=(n-1)//2;D=2**n;r=D>>k
        tail=4*r*np.log(9)-16*r*(D-1)/D
        mesh=2.**(-n)
        # subsets, check signs and local U(2) nets of real ambient dimension 8
        assert tail+2*n*(np.log(4)+8*np.log1p(2/mesh))<-r
        assert 2*n*mesh<np.sqrt(r/D)
    print('geometry PASS')
if __name__=='__main__':
    scalar();gt();compression();benchmark();geometry()
