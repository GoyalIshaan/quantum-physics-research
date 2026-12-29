#!/usr/bin/env python3
"""Seeded finite-dimensional tests for the operator and net arguments."""
from math import comb, log, exp
from fractions import Fraction
import numpy as np
from scipy.linalg import expm

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
assert __debug__
rng = np.random.default_rng(20261230)
tol = 2e-10
eye, kron, eig = np.eye, np.kron, np.linalg.eigvalsh
X,Y,Z = np.array([[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]])


def random_matrix(n,k):
    return rng.normal(size=(n,k))+1j*rng.normal(size=(n,k))


def unitary(n,k=None):
    Q,R = np.linalg.qr(random_matrix(n,k or n))
    return Q*(R.diagonal()/abs(R.diagonal()))


def state(n,k):
    M = random_matrix(n,k)
    A = M@M.conj().T
    return A/np.trace(A)


def logm(M):
    w,u = np.linalg.eigh(M)
    assert min(w)>0
    return (u*np.log(w))@u.conj().T


def entropy(M):
    assert min(eig(M))>-tol
    return -sum(x*log(x) for x in eig(M) if x>1e-15)


def tr(M):
    z = np.trace(M)
    assert abs(z.imag)<tol
    return z.real


def close(A,B):
    assert np.max(np.abs(A-B)) < tol


def reorder(M,dims,order):
    n = len(dims)
    return M.reshape(dims*2).transpose(list(order)+[i+n for i in order]).reshape(M.shape)


def marginal(R,dims,j):
    order = [0,j]+[i for i in range(1,len(dims)) if i!=j]
    D = dims[0]*dims[j]
    return np.einsum('aibi->ab',reorder(R,dims,order).reshape(D,-1,D,len(R)//D))


def trE(M,q,d):
    return np.einsum('aibi->ab',M.reshape(q,d,q,d))


def effects(q,k):
    V = unitary(k,q)
    return [np.outer(v.conj(),v) for v in V]


def frame(R,dims,s,k,basis=False):
    order = [s]+[i for i in range(len(dims)) if i!=s]
    R = reorder(R,dims,order)
    q,d = dims[s],dims[order[1]]
    dims = [dims[i] for i in order]
    assert all(e==d for e in dims[1:])
    m = len(dims)-1
    eps = .07
    L = log(1+d*(1-eps)/eps)
    reg = -log(1-eps+eps/d)
    K = np.zeros((q,q),complex)
    count_zero = 0
    score = 0.
    for j in range(1,m+1):
        r = marginal(R,dims,j).reshape(q,d,q,d)
        re = np.einsum('aiaj->ij',r)
        mats = [np.diag(v) for v in eye(q)] if basis else effects(q,k)
        close(sum(mats),eye(q))
        H = np.zeros((q*d,q*d),complex)
        W = np.zeros_like(H)
        chi = entropy(re)
        mean = 0.
        for M in mats:
            T = np.einsum('ab,biaj->ij',M,r)
            p = tr(T)
            assert p>=-tol
            if p==0:
                close(T,0)
                count_zero+=1
                C = eye(d)/d
            else:
                C = T/p
            S = (1-eps)*C+eps*eye(d)/d
            close(C@S,S@C)
            Y0 = logm(S)
            assert -tr(C@Y0)-entropy(C) <= reg+tol <= -log(1-eps)+tol
            chi -= p*entropy(C)
            mean += p*tr(C@Y0)
            H += kron(M,Y0)
            W += kron(M,S)
        score += chi
        close(mean,tr(H@r.reshape(q*d,q*d)))
        assert -tol<=chi<=log(min(q,d))+tol
        assert mean>=chi-log(d)-reg-tol
        assert eig(H)[0]>=log(eps/d)-tol and eig(H)[-1]<=-reg+tol
        assert np.linalg.norm(H+(reg+L/2)*eye(q*d),2)<=L/2+tol
        G = logm(W)
        assert min(eig(G-H))>=-tol
        close(trE(expm(G),q,d),eye(q))
        if k==q:
            close(H,G)
            close(trE(expm(H),q,d),eye(q))
        size = d**(j-1)
        K0 = kron(K,eye(d))
        def add_site(A):
            return reorder(kron(A,eye(size)),[q,d,size],[0,2,1])
        Hfull,Gfull = add_site(H),add_site(G)
        old = tr(expm(K))
        K = K0+Hfull
        assert tr(expm(K)) <= tr(expm(K0+Gfull))+tol <= tr(expm(K0)@expm(Gfull))+2*tol
        close(tr(expm(K0)@expm(Gfull)),old)
        assert tr(expm(K))<=q+tol
    assert tr(K@R) >= score-m*(log(d)+reg)-tol
    return reorder(K,dims,np.argsort(order)),score/m,count_zero


def pairs():
    for q,d,m in [(2,2,1),(2,2,3),(2,2,4),(3,3,2),(4,4,1),(2,4,2),(3,2,2)]:
        D = q*d**m
        dims = [q]+[d]*m
        senders = range(m+1) if q==d else [0]
        for rank in [1,D]:
            for k in sorted({q,q+1,q*q}):
                U = unitary(D)
                R = state(D,rank)
                left = [frame(R,dims,s,k) for s in senders]
                right = [frame(U@R@U.conj().T,dims,s,k) for s in senders]
                for A,c,_ in left:
                    for B,f,_ in right:
                        C = A+U.conj().T@B@U
                        av,va = np.linalg.eigh(A)
                        bv,vb = np.linalg.eigh(B)
                        za,zb = sum(np.exp(av)),sum(np.exp(bv))
                        weights = np.exp(bv[:,None]+av[None,:])/(za*zb)
                        overlaps = abs(vb.conj().T@U@va)**2
                        z = np.sum(weights*overlaps)
                        rhs = tr(expm(A)@U.conj().T@expm(B)@U)
                        close(rhs,z*za*zb)
                        assert z <= overlaps.max()+tol and rhs <= q*q*z+tol
                        assert tr(R@C)<=eig(C)[-1]+tol
                        assert exp(eig(C)[-1])<=tr(expm(C))+tol<=rhs+2*tol
                        reg = -log(.93+.07/d)
                        assert c+f <= log(d)+(log(q*D*z)+2*m*reg)/m+tol
                        a = 1/D
                        assert max(z-a,0)<=np.sum(weights*np.maximum(overlaps-a,0))+tol
                        for t in [2,3,7]:
                            assert z**t<=np.sum(weights*overlaps**t)+tol
    for d in (2,3,4):
        dims = [d]*3
        v = np.zeros(d**3)
        v[::d*d+d+1] = 1/np.sqrt(d)
        for s in range(3):
            _,c,_ = frame(np.outer(v,v),dims,s,d,True)
            close(c,log(d))
            _,c,nzero = frame(np.diag([1]+[0]*(len(v)-1)),dims,s,d,True)
            close(c,0.)
            assert nzero==2*(d-1)


def vec():
    v = rng.normal(size=3)
    return v/np.linalg.norm(v)


def pauli(v):
    return np.einsum('i,ijk->jk',v,[X,Y,Z])


def net():
    for _ in range(250):
        L = rng.uniform(3,10)
        h = rng.uniform(.01,.5)
        r = rng.uniform(.01,.5)
        eps = 2/(1+exp(L))
        n = vec()
        W = state(4,1 if rng.random()<.5 else 4)
        def perturb(u,t,rad):
            v = u+vec()*t*rng.random()
            return v*min(1,rad/np.linalg.norm(v))
        def op(axis,logs):
            return sum(kron((eye(2)+a*pauli(axis))/2,H) for a,H in zip([1,-1],logs))
        def H(v):
            return pauli(v)-eye(2)*np.logaddexp(np.linalg.norm(v),-np.linalg.norm(v))
        old,new = [],[]
        for sign in [1,-1]:
            P = (eye(2)+sign*pauli(n))/2
            C = np.einsum('ab,biaj->ij',P,W.reshape(2,2,2,2))
            C /= tr(C)
            G = logm((1-eps)*C+eps*eye(2)/2)
            v = np.array([tr(G@A)/2 for A in [X,Y,Z]])
            close(G,H(v))
            v1 = perturb(v,h,L/2)
            assert np.linalg.norm(v1-v)<=h+tol
            assert np.linalg.norm(H(v1)-G,2)<=2*h+tol
            assert -entropy(C)-tr(C@H(v1))<=log(1+exp(2*h-L))+h*h/2+tol
            old.append(G)
            new.append(H(v1))
        v = perturb(n,r/2,1)
        v /= np.linalg.norm(v)
        assert np.linalg.norm(n-v)<=r+tol
        assert np.linalg.norm(op(n,old)-op(v,new),2)<=2*h+L*r/2+tol
        b = np.array([tr(W@kron(A,new[0]-new[1]))/2 for A in [X,Y,Z]])
        assert np.linalg.norm(b)<=L/2+tol
        best = b/np.linalg.norm(b)
        v = perturb(best,r/2,1)
        v /= np.linalg.norm(v)
        assert tr(W@(op(n,new)-op(v,new)))<=L*r*r/4+tol
        # Frobenius sphere support construction for a two-point convex hull.
        P,Q = op(n,old),op(v,new)
        if tr(W@P)<tr(W@Q):
            P,Q = Q,P
        center = -np.logaddexp(L/2,-L/2)*eye(4)
        u = W/np.linalg.norm(W)
        a = tr(u@(P-center))
        t = -a+np.sqrt(a*a+4*L*L-np.linalg.norm(P-center)**2)
        y = P+t*u
        assert t>=L-tol
        close(np.linalg.norm(y-center),2*L)
        yp = y+h/2*state(4,4)-center
        yp = center+2*L*yp/np.linalg.norm(yp)
        assert np.linalg.norm(yp-y)<=h+tol
        alpha = np.clip(tr((yp-P)@(Q-P))/np.linalg.norm(Q-P)**2,0,1)
        A = P+alpha*(Q-P)
        assert tr(W@(P-A))<=h*h/(4*L)+tol
        assert tr(expm(A))<=2+tol


def moments():
    for D in [2,4,7,16]:
        for k in range(1,16):
            m = Fraction(1,comb(D+k-1,k))
            assert m==sum((-1)**j*comb(k,j)*Fraction(D-1,D-1+j) for j in range(k+1))
            if k>1:
                assert m/prev==Fraction(k,D+k-1)
            prev=m
        samples = abs(random_matrix(40000,D))**2
        x = samples[:,0]/samples.sum(axis=1)
        a = 1/D
        assert abs((x>a).mean()-(1-a)**(D-1)) < .012
        assert abs(np.maximum(x-a,0).mean()*D-(1-a)**D)<.02
        for k in range(1,4):
            assert abs((x**k).mean()*comb(D+k-1,k)-1)<.14



def auxiliary():
    for d in (2,3,4):
        for k in (3,4):
            for _ in range(15):
                M = effects(2,k)
                S = [state(d,d)+.02*eye(d) for A in M]
                S = [C/tr(C) for C in S]
                P = rng.dirichlet(np.ones(k))
                avg = sum(p*C for p,C in zip(P,S))
                G = logm(avg)
                rel = [logm(C)-G for C in S]
                weights = [tr(expm(C)) for C in rel]
                assert np.dot(P,weights)<=d+tol
                assert P@np.log(weights)<=log(d)+tol
                for t,C in zip(weights,rel):
                    close(tr(expm(C-log(t)*eye(d))),1.)
                K = sum(kron(A,logm(C)) for A,C in zip(M,S))
                W = sum(kron(A,C) for A,C in zip(M,S))
                assert eig(logm(W)-K)[0]>-tol
                assert tr(expm(K))<=2+tol
                # Verify the resolvent order used in compression of the logarithm.
                for t in (0.,.1,1.):
                    lhs = sum(kron(A,np.linalg.inv(C+t*eye(d))) for A,C in zip(M,S))
                    assert eig(lhs-np.linalg.inv(W+t*eye(2*d)))[0]>-tol
        A,B = -state(d,d),-state(d,d)
        a = np.linalg.norm(A,2)+np.linalg.norm(B,2)
        last=tr(expm(A)@expm(B))
        for power in (2,4,8,16,32):
            Z0 = expm(A/power)@expm(B/power)
            left = np.linalg.matrix_power(Z0,power)
            bound = np.linalg.matrix_power(Z0.conj().T@Z0,power//2)
            close(tr(bound),last)
            assert tr(expm(A+B))-tol<=tr(left)<=last+tol
            assert np.linalg.norm(left-expm(A+B),2)<=a*a*exp(a)/power+tol
            assert np.linalg.norm(Z0-expm((A+B)/power),2)<=a*a*exp(a/power)/power**2+tol
            last=tr(left)
    # Reduce a non-extremal measurement along linear dependencies.
    for q in (2,3):
        M = effects(q,q*q+5)
        w = np.array([tr(A) for A in M])
        rays = [A/t for A,t in zip(M,w)]
        R = state(2*q,2*q).reshape(q,2,q,2)
        C = [np.einsum('ab,biaj->ij',A,R) for A in rays]
        cost = np.array([tr(A)*entropy(A/tr(A)) for A in C])
        assert entropy(sum(t*A for t,A in zip(w,C)))>=cost@w-tol
        while len(w)>q*q:
            flat = np.array(rays).reshape(len(w),-1)
            _,_,vh = np.linalg.svd(np.c_[flat.real,flat.imag].T)
            direction = vh[-1]
            if direction@cost>0:
                direction = -direction
            neg = direction < -1e-12
            step = min(-w[neg]/direction[neg])
            new = w+step*direction
            assert min(new)>-tol and new@cost<=w@cost+tol
            keep = new>1e-12
            w,cost = new[keep],cost[keep]
            rays = [A for A,ok in zip(rays,keep) if ok]
            close(sum(a*P for a,P in zip(w,rays)),eye(q))
    # Generic differential rank of the eight-parameter projective family.
    def chart(z):
        axis = np.r_[z[:2],1.]
        axis /= np.linalg.norm(axis)
        def H(v):
            return pauli(v)-eye(2)*np.logaddexp(np.linalg.norm(v),-np.linalg.norm(v))
        return (kron((eye(2)+pauli(axis))/2,H(z[2:5]))+
                kron((eye(2)-pauli(axis))/2,H(z[5:]))).ravel()
    point = rng.normal(size=8)
    jac = np.array([(chart(point+t)-chart(point-t))/2e-6 for t in eye(8)*1e-6])
    assert np.linalg.matrix_rank(np.c_[jac.real,jac.imag],tol=1e-6)==8


if __name__=='__main__':
    auxiliary()
    pairs()
    net()
    moments()
    print('PASS mixed states, sender pairs, qudits, POVMs, nets and moments')
