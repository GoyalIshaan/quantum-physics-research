"""Exact witnesses, structural obstructions, implementation and saved ray checks."""
from core import *
from search import check,verify
from fermions import Chart,majoranas,pure_gaussian
from itertools import product,combinations
from collections import Counter
assert __debug__
rng=np.random.default_rng(6723)
def close(x,y):
    assert np.max(abs(np.asarray(x)-y))<2e-9
def tensor(xs):
    v=1
    for x in xs:v=np.kron(v,x)
    return v
def pauli_data(v,s):
    a=v[index(len(v).bit_length()-1,s)]
    return ((a@a.conj().transpose(0,2,1)).reshape(-1,16)@PP.conj().T).real.reshape(-1,4,4)
def full(v):
    n=len(v).bit_length()-1
    for j in range(n):
        R=pauli_data(v,j)
        close(R[:,1:,0],0)
        T=R[:,1:,1:]
        a=np.linalg.svd(T[0])[0][:,0]
        close(check(v,[a],j),1)
def paritycat(z,odd):
    n=len(z)
    v=tensor([np.array([1,t]) for t in z])
    v[[i for i in range(len(v)) if i.bit_count()%2!=odd]]=0
    return unit(v)
def modes(n):
    M=majoranas(n)
    c=(M[::2]+1j*M[1::2])/2
    v=ghz('Z'*n)
    full(v)
    assert not pure_gaussian(v,M)
    for kind in ['FT','DCT']+(['WH'] if n in (4,8) else []):
        F=mode(n,kind)
        U=fock(F)
        close(U.conj().T@U,np.eye(len(U)))
        close(U.conj().T@c@U,np.einsum('ij,jab->iab',F,c))
        close(U@v,ghz('Z'*n,np.linalg.det(F)))
        full(U@v)
    U=fock(fourier(n))
    if n%2==0:
        ids=[j for j in range(2**n) if j.bit_count()==n//2]
        assert np.max(abs(U[np.ix_(ids,ids)]))<=2**(-n/4)+1e-12
        if n>4:assert np.sqrt(2)*2**(-n/4)<1/np.sqrt(2)
    if n<=4:
        z=[1,np.exp(2j*np.pi/3),1] if n==3 else [1,1,1,-1]
        w=paritycat(z,1)
        full(w);full(U@w)
        assert pure_gaussian(w,M)
        if n==3:
            # even holes, (-1)^j times a flat vector with flat inverse DFT
            w=np.zeros(8,complex);w[0]=.5
            w[[3,5,6]]=np.array(z)*[.5,-.5,.5]
            full(w);full(U@w)
            assert pure_gaussian(w,M)
    for _ in range(3):
        w=paritycat(np.exp(2j*np.pi*rng.random(n)),rng.integers(2))
        full(w)
        assert pure_gaussian(w,M)
        a=c@w
        A=((c.conj().transpose(0,2,1)@w).conj()@a.T)
        k=np.arange(n)
        edges=A[k,(k+1)%n]
        close(abs(edges),.25)
        if n>=4: close(np.abs(A).sum(),n/2)
        F=fourier(n)
        close(F@A@F.T,(F[:,0][None,:]*0+1)*(F[:,1][None,:]-F[:,1][:,None])*np.fft.ifft(edges,norm='ortho')[(k[:,None]+k)%n])
    if n>=5:
        for r in range(n):
            assert any((r-2*i)%n not in (0,1,n-1) for i in range(n))
def walls(n):
    U=wall(n)
    v=ghz(*wallword(n));w=U@v
    if n<=4:full(v);full(w)
    if n==4:
        for x0,x1,x2,x3 in product(range(2),repeat=4):
            label=x0^x1
            close(w[8*x0+4*x1+2*x2+x3],(x2==x3)*(1j**label)*(-1)**(label*(x0+x3+1))/np.sqrt(8))
    if n==7:
        ray=ghz('ZZXYXXX')
        close(check(ray,[[1,0,0]],6).sum(),6)
        close(check(wall(n,2)@ray,[[1,0,0]],6).sum(),5)
    k=2*(n-1) if n<=4 else 3*(n-1)//2+1
    a,b=(X if n==4 else Z),(Y if n==4 else Z)
    u=np.array([[np.trace(x@p).real/2 for p in P[1:]] for x in (a,b)])
    close(check(v,[u[0]],0),1)
    close(check(w,[u[1]],0).sum(),k-n+1)
    for j in range(n):
        R=pauli_data(w,j)
        if j==0:continue
        if n>=5 and j!=1 and (n-1-j)%2:close(R[0,1:,1:],0)
    for step in (1,2):
        W=wall(n,step)
        x=np.arange(2**n);y=x.copy()
        for i in range(step,n,step):y^=x>>i
        close(W.T,np.eye(len(W))[:,y])
        if step==2 and n<=6:
            word=['']*n
            for start in (0,1):
                ids=list(range(start,n,2))
                word[start::2]=['Z','ZX','ZYX'][len(ids)-1]
            a=ghz(word)
            full(a);full(W@a)
    # JW ordering change: odd sites followed by even sites (fermionic permutation).
    order=list(range(1,n,2))+list(range(0,n,2))
    F=np.eye(n)[order]
    full(fock(F)@ghz('Z'*n))
def qft3():
    # Exact arithmetic in Z[t]/(t^8+1), t=exp(i pi/8), amplitudes scaled by 8.
    def reduce16(a):
        z=np.zeros(8,int)
        for i,w in a.items():z[i%8]+=(-1 if (i//8)%2 else 1)*w
        return z
    p=[]
    for y in range(8):
        p.append(reduce16(Counter(3*b+4*c+8*a*(b+c)+2*y*(4*a+2*b+c)
                                  for a,b,c in product(range(2),repeat=3))))
    for mask in (1,2,4):
        for a,b in product(range(2),repeat=2):
            h=Counter()
            for x in range(8):
                if not x&mask:
                    for i,j in product(range(8),repeat=2):
                        h[i-j]+=p[x+a*mask][i]*p[x+b*mask][j]
            assert np.array_equal(reduce16(h),[32*(a==b)]+[0]*7)
    v=np.kron(np.kron(I,np.diag([1,np.exp(3j*np.pi/8)])),I)@ghz('ZXY')
    full(v);full(fourier(8)@v)
    close(np.array(p)@np.exp(1j*np.pi*np.arange(8)/8),8*(fourier(8)@v))
def qft(n):
    L=2**(n-2)
    f=fourier(4);F=fourier(L)
    z=np.exp(2j*np.pi*np.arange(L)/(4*L))
    for _ in range(30):
        def pair():return np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
        def code():
            A,B=pair(),pair()
            return np.einsum('ia,ja->ija',A,B).reshape(4,2)
        V=f@code();W=code()
        B=unit(rng.normal(size=(2,L))+1j*rng.normal(size=(2,L)))
        x=(f.conj().T@V@B).ravel()
        cols=z[None,:]**np.arange(4)[:,None]*(V@B)
        close((fourier(4*L)@x).reshape(L,4),F@cols.T)
        for T in (V,W):
            for rows in ([0,2],[1,3]):
                assert abs(np.linalg.det(T[rows]))>1e-10
        chosen=np.sort(rng.choice(L,4,replace=False))
        tau=np.angle(z[chosen])
        H=np.array([np.cos(tau),np.sin(tau),np.cos(2*tau),np.sin(2*tau)]).T
        assert abs(np.linalg.det(H))>1e-12
        assert abs(sum(z[a]*z[b] for a,b in combinations(chosen,2)))>1
        if L>=5:
            t=np.angle(z[rng.choice(L,5,replace=False)])
            assert np.linalg.matrix_rank(np.array([np.ones(5),np.cos(t),np.sin(t),np.cos(2*t),np.sin(2*t)]))==5
        # Ratio graphs with unit determinant after stripping phases.
        r,s=rng.normal(size=2)
        v,w=[unit(rng.normal(size=3))*np.hypot(1,k) for k in (r,s)]
        R=(I-1j*X)/np.sqrt(2)
        G=R@(r*I+np.einsum('a,aij->ij',v,P[1:]))
        B=s*I+np.einsum('a,aij->ij',w,P[1:])
        phi=rng.uniform(-3,3)
        for t in tau:
            D=np.diag([1,np.exp(2j*t)])
            A=np.linalg.inv(B)@D@G@D.conj().T
            close(np.linalg.det(A),1)
            close(np.linalg.det(np.exp(1j*(t+phi))*A-I),np.exp(1j*(t+phi))*(2*np.cos(t+phi)-A.trace()))
            close(A.trace().imag,np.sqrt(2)*(s*v[0]-r*(w[0]*np.cos(2*t)+w[1]*np.sin(2*t))))
        for t in (np.pi/4,-np.pi/4):
            close((np.diag([1,np.exp(1j*t)])@X@np.diag([1,np.exp(-1j*t)])),np.cos(t)*X+np.sin(t)*Y)
        # Singularity sign changes and complementary-branch inner products.
        signs=[(-1)**b.bit_count() for b in range(4)]
        assert signs==[1,-1,-1,1]
        h=rng.integers(1,L)
        u=z[h]
        assert abs((1+u**2)*(1-u))>1e-5
        # Four-qubit conditional maximally entangled test.
        M=pair()/np.sqrt(2)
        for sign in (-1,1):
            for i in (0,1):
                for j in (0,1):
                    K=np.diag(np.exp(sign*2j*np.pi*j*np.arange(4)/8))@fourier(4)
                    if sign<0:K=np.diag(np.exp(-2j*np.pi*j*np.arange(4)/8))@fourier(4).conj()
                    D=np.diag(np.exp(sign*2j*np.pi*i*np.arange(4)/8))
                    close(K.conj().T@np.kron(np.cos(np.pi*j/2)*X+sign*np.sin(np.pi*j/2)*Y,I)@K,np.kron(I,Z))
                    C=fourier(2)@(D@M.ravel()).reshape(2,2)
                    p=C.copy();p[1,1]*=sign*1j
                    close(abs(np.linalg.det(p)),abs(np.linalg.det((K@D@M.ravel()).reshape(2,2))))
                    close(abs((p@p.conj().T)[0,1]),np.sqrt(2)*abs(C[0,0]*C[1,0]))
        # Compression at both ends of the integer QFT
        i,j=rng.integers(0,2,2)
        A=fourier(4*L).reshape(2,L,2,2,L,2)
        block=np.einsum('a,axby,b->xy',fourier(2)[:,j],A[:,:,i,:,:,j],fourier(2)[:,i])
        b=np.arange(L)
        close(block,np.exp(2j*np.pi*(2*j*b[:,None]+2*i*b[None,:]+i*j)/(4*L))*F)
    for b in range(L):
        d=L-1-b
        assert abs(F[:,b].conj()@F[:,d])<1e-10
        assert sum(abs(1+np.exp(2j*np.pi*(d-b)/2**i))<1e-9 for i in range(1,n-1))==1
def gradients():
    for n in (3,5,7):
        for chart in (None,Chart(n),Chart(n,True),Chart(n,True,False)):
            for common in (True,False):
                x,f=fit(fourier(2**n),1,2,rng,common,chart=chart,steps=0)
                a=unit(rng.normal(size=len(x)));h=1e-6
                assert abs((f(x+h*a)[0]-f(x-h*a)[0])/(2*h)-f(x)[1]@a)<2e-7
def archives(n):
    d=np.load('strings%d.npz'%n)
    for step in (1,2):
        v,u=d['v%d'%step],d['u%d'%step]
        s,t=d['pair%d'%step]
        grid=d['grid%d'%step]
        close(grid.max(),grid[s,t])
        verify(wall(n,step),s,t,(grid.max(),v,u))
    for name in ('search','refined','fermions'):
        d=np.load(name+str(n)+'.npz')
        for key in d:
            if not key.endswith('v'):continue
            v=d[key];u=d[key[:-1]+'u']
            s,t=d[key[:-1]+'pair'] if key[:-1]+'pair' in d else (0,0)
            U=wall(n) if key.startswith('wall') else fourier(2**n) if key[0] in 'qc' else fock(mode(n))
            a,b=check(v,u[0],s),check(U@v,u[1],t)
            val=a.mean()+b.mean()
            assert 0<=val<=2+1e-9
            if key.startswith('G'):assert pure_gaussian(v,majoranas(n))
            if name!='search' or key[0] in 'Fw':print(n,key,round(float(val),9))
if __name__=='__main__':
    gradients();qft3()
    for n in range(3,9):
        modes(n);walls(n)
        if n>=4:qft(n)
        if n<=7:archives(n)
    print('physics checks passed')
