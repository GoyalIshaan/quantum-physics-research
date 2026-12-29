"""W1 exact Fourier checks, Gaussian tests, wall, W4 dense dynamics and gates."""
assert __debug__
from frontier import np,rng,rand,I,X,Y,Z,pa,kron,local,norm,reduced,F
from itertools import product,combinations
from math import comb
from scipy.linalg import expm
H=(X+Z)/np.sqrt(2)
def four(n):
    return np.exp(2j*np.pi*np.outer(np.arange(n),np.arange(n))/n)/np.sqrt(n)
def check(a,b,tol=1e-10):
    assert np.max(abs(a-b))<tol,(a,b)
def qft():
    # Exact Z[t]/(t^8+1) correlation sums
    ex=[[3*b+4*c+8*a*(b+c)+2*y*(4*a+2*b+c) for a,b,c in product(range(2),repeat=3)] for y in range(8)]
    for d in (1,2,4):
        for s,t in product([0,d],repeat=2):
            z=np.zeros(8,int)
            for i in range(8):
                if i&d:continue
                for a,b in product(ex[i+s],ex[i+t]):
                    q,r=divmod(a-b,8)
                    z[r]+=(-1)**(q%2)
            assert list(z)==[32*(s==t)]+[0]*7
    for L in (4,8,16,32):
        D=4*L
        x=rand(D)
        out=four(L).conj().T@(four(D)@x).reshape(L,4)
        check(out.T,np.exp(.5j*np.pi*np.outer(np.arange(4),np.arange(L))/L)*(four(4)@x.reshape(4,L)))
        for _ in range(50):
            r,s=rng.normal(size=2)
            v,w=[a/norm(a)*np.hypot(1,y) for y,a in zip((r,s),rng.normal(size=(2,3)))]
            G=(I-1j*X)/np.sqrt(2)@(r*I+sum(a*u for a,u in zip(pa,v)))
            B=s*I+sum(a*u for a,u in zip(pa,w))
            for theta in np.arange(L)*np.pi/(2*L):
                D2=np.diag([1,np.exp(2j*theta)])
                M=np.linalg.solve(B,D2@G@D2.conj().T)
                check(np.linalg.det(M),1)
                check(M.trace().imag,np.sqrt(2)*(s*v[0]-r*(w[0]*np.cos(2*theta)+w[1]*np.sin(2*theta))))
        for b in range(L):
            for h in [1<<j for j in range(L.bit_length()-1)]:
                if b&h:continue
                roots=np.exp(.5j*np.pi*np.array([b,b+h,L-1-b,L-1-b-h])/L)
                assert sum(a*b for a,b in combinations(roots,2)).imag>0
    swap=np.eye(4)[[0,2,1,3]]
    check(four(4),swap@np.kron(I,H)@np.diag([1,1,1,1j])@np.kron(H,I))
    for i,j in product(range(2),repeat=2):
        P=kron([H[:,i,None],np.eye(4),I[:,j,None]])
        Q=kron([H[:,j,None],np.eye(4),I[:,i,None]])
        d=lambda i:np.diag(np.exp(1j*np.pi*i*np.arange(4)/4))
        M=Q.conj().T@four(16)@P
        check(M,np.exp(2j*np.pi*i*j/16)*d(j)@four(4)@d(i))
        check(M@np.kron(I,Z)@M.conj().T,np.kron([X,Y][j],I))
    print('QFT exact witness and all endpoint maps OK')
def wedge(n):
    sets=[[i for i in range(n) if k>>(n-1-i)&1] for k in range(1<<n)]
    f=four(n)
    U=np.array([[np.linalg.det(f[np.ix_(a,b)]) if len(a)==len(b) else 0 for b in sets] for a in sets])
    check(U.conj().T@U,np.eye(1<<n))
    x=np.zeros(1<<n)
    x[[0,-1]]=1/np.sqrt(2)
    check(abs(U@x),x)
    return sets,U
def modes():
    for n in range(3,8):
        sets,U=wedge(n)
        gam=np.array([kron([Z]*j+[a]+[I]*(n-j-1)) for j in range(n) for a in [X,Y]])
        def cov(x):
            y=gam@x
            return (y.conj()@y.T).imag
        if n<=4:
            z=np.array([1,np.exp(2j*np.pi/3),1] if n==3 else [1,1,1,-1])
            v=np.array([np.prod(z[a])*(len(a)%2) for a in sets])/np.sqrt(2**(n-1))
            for x in [v,U@v]:
                check(cov(x)@cov(x).T,np.eye(2*n))
                check(abs(x),abs(v))
                if n==4:
                    vals=[x[1<<i]*x[15^(1<<i)] for i in range(4)]
                    check(np.array(vals),vals[0])
        for rep in range(6):
            v=np.eye(1<<n,dtype=complex)[rep%2]
            for _ in range(12*n):
                a,c=rng.choice(2*n,2,replace=False)
                t=rng.normal()
                v=np.cos(t)*v+np.sin(t)*(gam[a]@(gam[c]@v))
            charges=0
            for x in [v,U@v]:
                g=cov(x)
                check(g@g.T,np.eye(2*n))
                z=np.array([local(Z,j,n)@x for j in range(n)])
                means=(z.conj()@x).real
                covar=(z.conj()@z.T).real-np.outer(means,means)
                for i in range(n):
                    for j in range(i):
                        check(abs(covar[i,j]),abs(np.linalg.det(g[2*i:2*i+2,2*j:2*j+2])))
                    assert abs(covar[i]).sum()<=2*(1-means[i]**2)+1e-9
                rho=np.outer(x,x.conj())
                for j in range(n-1):
                    R=reduced(rho,n,j+1) if j==0 else reduced(np.outer((y:=x.reshape([2]*n).swapaxes(j,0).flatten()),y.conj()),n,j+1)
                    charges+=norm(np.array([[np.trace(R@np.kron(a,b)) for a in [X,Y]] for b in [X,Y]]),2)**2
            assert charges<=(3+min(1,np.sqrt(8/n)))*n/2+1e-9
    for n in range(5,90):
        f=four(n)
        edge=np.roll(f,-1,axis=1)
        plp=f*np.roll(edge,-1,axis=0)-edge*np.roll(f,-1,axis=0)
        assert norm(plp,2)<=min(1,np.sqrt(8/n))+1e-12
        for r in range(n):assert any((r-2*k)%n not in (0,1,n-1) for k in range(n))
    print('mode witnesses, Gaussian covariances, edge bounds through 89 OK')
def star():
    obs=np.array([np.kron(a,b) for a in [I,*pa] for b in [I,*pa]])
    for n in range(4,8):
        m=n-1
        bits=np.array(list(product(range(2),repeat=n)))
        z=1-2*bits
        sign=(-1)**(bits[:,1:]*bits[:,:-1]).sum(1)
        for t in np.r_[0,np.pi/4,rng.uniform(-5,5,97)]:
            v=expm(-1j*t*np.diag(z[:,0]*z[:,1:].sum(1)))@np.ones(2**n)/np.sqrt(2**n)
            w=v*sign
            C,S=abs(np.cos(2*t)),abs(np.sin(2*t))
            a=S*C**(m-1)
            s=a*a
            for j in range(1,n):
                p=reduced(np.outer(v,v.conj()),n,j)
                check(norm([np.trace(p@o) for o in obs[1:4]]),C)
                check(np.linalg.det(p[:2,:2]),0)
                check(np.linalg.det(p[2:,2:]),0)
                u=reduced(np.outer(w,w.conj()),n,j)
                A=abs(np.einsum('iab,ba->i',obs,u)).reshape(4,4)
                T=np.zeros((4,4))
                T[0,0]=1
                T[2,0]=a
                T[1,3]=C**m if j==1 else S*S*C**(m-2)
                if j==1:T[1,2]=S*C**(m-2)
                elif j==2:T[2,1]=S*C**(m-2)
                elif j==m:T[1,1]=S*S*C**(m-3)
                else:T[2,1]=S**3*C**(m-4)
                check(A,T)
                s+=norm(A[1:,1:],2)**2
            assert s<=1+(2*S**4*C**2 if m==3 else 0)+1e-10
        print('star',n,'99 times')
    for m in range(4,1001):
        assert all(x<=comb(m,i) for i,x in enumerate((1,3,m+2,m-2,m-3)))
def qrf():
    from math import gcd
    count=0
    for d in range(2,10):
        n=3
        bits=np.indices([d]*n).reshape(n,-1)
        omega=np.exp(2j*np.pi/d)
        for r,lam in product([0,1],range(1,d)):
            if gcd(d,lam)!=1:continue
            targets=[j for j in range(n) if j!=r]
            for a in product(range(d),repeat=2):
                inc=np.zeros(n,int)
                inc[targets]=a
                b=bits+inc[:,None]*bits[r]
                b[r]*=lam
                z=rand(d)
                z/=norm(z)
                v=z[bits[r]]*omega**(bits[r]*bits[targets].sum(0))/d
                for perm in [[0,1,2],[1,0,2]]:
                    idx=np.ravel_multi_index(b[perm]%d,[d]*n)
                    assert len(set(idx))==d**n
                    out=np.zeros_like(v)
                    out[idx]=v
                    test=sum(z[s]*omega**(-s*s*sum(a))*kron([np.eye(d)[lam*s%d] if i==r else four(d)[:,s] for i in perm]) for s in range(d))
                    check(out,test)
                    count+=1
    print('QRF maps',count)
def magic():
    # Takagi basis for YY spin-flip
    yy=np.kron(Y,Y)
    l,U=np.linalg.eigh(yy)
    W=U*np.sqrt(l+0j)
    check(yy@W.conj(),W)
    for _ in range(200):
        a,c=[np.linalg.qr(rng.normal(size=(4,4)))[0] for _ in range(2)]
        phases=rng.random(4)*np.pi
        for degenerate in [False,True]:
            if degenerate:phases[1]=phases[0]
            D=np.exp(1j*phases)
            V=a@np.diag(D)@c.T
            M=V.T@V
            gate=W@V@W.conj().T
            check(W.conj().T@yy@gate.T@yy@gate@W,M)
            z=c@np.array([1,1j,0,0])/np.sqrt(2)
            check(np.linalg.det((W@z).reshape(2,2)),0)
            check(abs((V@z).T@(V@z)),abs(D[0]**2-D[1]**2)/2)
            if degenerate:check(abs(np.vdot((V@z).conj(),V@z.conj())),1)
            else:
                B=np.vstack([np.ones(4),D**2,D.conj()**2])
                root=np.sqrt(np.linalg.svd(B)[2][-1].conj())
                for signs in product([1,-1],repeat=3):
                    y=c@(root*[1,*signs])
                    for p in (y,V@y,V@y.conj()):check(p.T@p,0)
    print('magic gates, product rays OK')
if __name__=='__main__':
    qft()
    modes()
    star()
    qrf()
    magic()
