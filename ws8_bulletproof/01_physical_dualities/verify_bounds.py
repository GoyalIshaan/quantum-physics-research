"""Stress tests of quantitative proof steps. No finite sample certifies a limit."""
from verify_physics import *
assert __debug__
K=2*np.log(2)
tol=2e-9
def le(x,y):
    assert np.max(np.asarray(x)-y)<tol,(np.max(np.asarray(x)-y),)
def entropy_tests():
    N=200000
    p,r,s,t=rng.random((4,N));q=1-p;t=2*t-1
    r[:50000]=1;s[:25000]=1;t[:75000]=-1
    x,y=p*r,q*s
    b=x*x+y*y+2*x*y*t;v=x*x+y*y-2*x*y*t
    e=1-entropy(np.sqrt(np.maximum(0,b)))+p*entropy(r)+q*entropy(s)
    le(r*r/K,1-entropy(r));le(1-r*r,entropy(r))
    le(1-v,K*e)
    le(1-p*q*(r*r+s*s-2*r*s*t),K*e)
    le(1-(x+y)**2,(x-y)**2+K*(1-x*x/p-y*y/q))
    le((p-x)*(1+q+x),(x-q)**2+K*(p-x)*(1+x/p))
    for t in np.linspace(0,1,1001):
        le(min(1,2*(1-np.sqrt(1-t))),4*t/3)
def tensor_trade():
    for _ in range(350):
        v=unit(rng.normal(size=16)+1j*rng.normal(size=16))
        a,b=unit(rng.normal(size=(2,3)))
        R=pauli_data(v,0)
        u,w=R[0,1:,1:]@a,R[1,1:,1:]@b
        C=pauli_data(v,1)[1,1:,1:]
        q=a@C@b
        for sign in [-1,1]:le(np.linalg.norm(u+sign*w),1+sign*q)
        le(u@u+w@w,1+q*q)
        if u@w<0:b=-b;w=-w
        D=2-u@u-w@w
        le(1+np.sqrt(max(0,1-D)) if D<1 else 0,np.linalg.norm(u+w))
        # Conditional two-qubit spin test, any state and directions
        for sign in [-1,1]:
            x=unit(rng.normal(size=8)+1j*rng.normal(size=8))
            rho=x.reshape(4,2)@x.reshape(4,2).conj().T
            Q=np.kron(X,X)
            B=np.einsum('k,kij->ij',a,P[1:]);C=np.einsum('k,kij->ij',b,P[1:])
            ref=np.kron((I+sign*B)/2,(I+sign*C)/2)
            diff=np.trace(rho@Q).real-a[0]*b[0]
            le(diff**2,4*(1-np.trace(rho@ref).real))
            le(4*(1-np.trace(rho@ref).real),2*(2-sign*np.trace(rho@(np.kron(B,I)+np.kron(I,C))).real))
    for N in range(2,16):
        bits=1-2*((np.arange(2**N)[:,None]>>np.arange(N))&1)
        p=rng.random(len(bits));p/=p.sum()
        mu=rng.uniform(-1,1)
        avg=bits.mean(1)-mu
        cond=[]
        for i in range(N):
            q=p[np.arange(len(p))^(1<<i)]
            cond.append(p@((bits[:,i]*(p-q)/(p+q)-mu)**2))
        le(p@(avg**2),np.mean(cond)+4/N)
def gaussian():
    for n in range(3,9):
        M=majoranas(n)
        c=(M[::2]+1j*M[1::2])/2
        F=fourier(n);U=fock(F)
        for rep in range(6):
            chart=Chart(n,rep%2)
            v=unit(chart.map(chart.seed(rng))[0])
            if rep==0:v=paritycat(np.ones(n),1)
            ss=0;ee=0;es=[]
            for w in (v,U@v):
                A=(c.conj().transpose(0,2,1)@w).conj()@(c@w).T
                N=(c@w).conj()@(c@w).T-.5*np.eye(n)
                close(np.linalg.norm(A)**2+np.linalg.norm(N)**2,n/4)
                if not es:A0=A;N0=N
                else:close(A,F@A0@F.T);close(N,F.conj()@N0@F.T)
                es.append(np.array([np.linalg.norm(np.diag(a,1))**2 for a in (A,N)]))
                G=((M@w).conj()@(M@w).T).imag
                close(G@G,-np.eye(2*n))
                s=rng.integers(n)
                R=pauli_data(w,s)
                cov=R[:,3,3]-R[:,3,0]*R[:,0,3]
                le(abs(cov).sum(),1-R[0,3,0]**2)
                axes=unit(rng.normal(size=(n-1,3)))
                score=frame(w,index(n,s),axes)[0]
                b=np.linalg.svd(R[:,1:3,1:3],compute_uv=False)[:,0]
                le(1-K*(1-score),b*b+abs(cov))
                ee+=(1-score).sum()
                ids=list(range(n));ids.remove(s)
                for i,j in enumerate(ids):
                    le(abs(cov[i]),.5*np.linalg.norm(G[2*s:2*s+2,2*j:2*j+2])**2)
                    if j+1 not in ids:continue
                    g=np.linalg.norm(pauli_data(w,j)[j,1:3,1:3],ord=2)
                    le(g,2*(abs(A[j,j+1])+abs(N[j,j+1])))
                    le(b[i]**2+b[i+1]**2,1+g*g)
                    ss+=g*g
            eps=min(1,np.sqrt(8/n))
            le(sum(es)[0],(1+eps)*np.linalg.norm(A0)**2/2)
            le(sum(es)[1],np.linalg.norm(N0)**2)
            le(2*(n-3)-2*K*ee-4,ss);le(ss,(3+eps)*n/2)
    for n in range(4,100):
        k=np.arange(n)
        W=(np.exp(2j*np.pi*(2*k[:,None]+1)*k/n)
           *(np.exp(2j*np.pi*(k+1)/n)-np.exp(2j*np.pi*k/n))[:,None]/n)
        le(np.linalg.norm(W,2),min(1,np.sqrt(8/n)))
        # The observed ordinary path is contained in this cyclic edge projection.
        x=rng.normal(size=n)+1j*rng.normal(size=n)
        le(np.linalg.norm(W@x)**2,8/n*np.linalg.norm(x)**2)
def order():
    # Ordered string signs, four-group inequality on actual wall states
    for n in (6,8,10):
        idx=np.arange(2**n);dest=idx^(idx>>1)
        def action(j,p):
            mask=1<<(n-1-j)
            def apply(v):
                return (p[0]*v[idx^mask]+(1-2*((idx&mask)>0))*(p[2]*v-1j*p[1]*v[idx^mask]))
            return apply
        def dual(j,p):
            f=action(j,p)
            return lambda v:f(v[np.argsort(dest)])[dest]
        for _ in range(40):
            v=unit(rng.normal(size=len(idx))+1j*rng.normal(size=len(idx)))
            T=[action(j,unit(np.r_[0,rng.normal(size=2)])) for j in range(n)]
            S=[dual(j,unit(np.r_[rng.normal(size=2),0])) for j in range(n)]
            for i in range(n):
                for j in range(n):
                    if j<i-1 or j>i:
                        close(T[j](S[i](v)),(1 if j<i else -1)*S[i](T[j](v)))
            def avg(ops):
                return lambda v:sum(f(v) for f in ops)/len(ops)
            a,b,c,d=T[0],S[2],T[3],S[5]
            if n==10:a,b,c,d=avg(T[:2]),avg(S[3:5]),avg(T[5:7]),avg(S[8:])
            err=np.linalg.norm(a(v)-c(v))+np.linalg.norm(b(v)-d(v))
            le(np.linalg.norm(a(d(v))),err)
            t=np.linalg.norm(a(v))**2+np.linalg.norm(d(v))**2
            le(t*t,t+2*err**2)
            for A in (avg(T),avg(S)):
                w=A(v);x=action(0,unit(rng.normal(size=3)))(v)
                le(abs(x.conj()@w-(x.conj()@v)*(v.conj()@w))**2,(1-abs(x.conj()@v)**2)*(w.conj()@w-abs(v.conj()@w)**2).real)
    for n in (12,30,300):
        # coefficient counting in the weighted local deficit
        e=rng.random((2,n))
        g=e[:,1:-1].sum(0)+4/3*(e[:,1:-1].sum(0)+e[0,:-2]+e[1,2:])
        le(g.sum(),11/3*e.sum())
if __name__=='__main__':
    entropy_tests();tensor_trade();gaussian();order()
    print('bounds passed; asymptotic DW, Gaussian FT:',2-3/(11*K),2-1/(4*K))
