"""Dense and combinatorial checks of GT, graph locality and explicit cats."""
assert __debug__
from physical import np,rng,rand,I,X,Y,Z,H,pa,kron,local,norm,check,reduced,product,combinations
from scipy.linalg import expm
def graph():
    for n in range(2,7):
        edges=list(combinations(range(n),2))
        count=np.zeros(n,int)
        for mask in range(1<<len(edges)):
            neigh=[set() for _ in range(n)]
            L=C=0
            for k,(a,b) in enumerate(edges):
                if mask>>k&1:
                    neigh[a].add(b)
                    neigh[b].add(a)
                    L=max(L,b-a)
                else:C=max(C,b-a)
            count[L]+=1
            def image(x,z):
                # commute through one CZ at a time
                z=set(z)
                for a in x:
                    for b in neigh[a]:
                        if b in z:z.remove(b)
                        else:z.add(b)
                return x|z
            def stats(xs):
                return max(map(len,xs)),max(max(a)-min(a) for a in xs)
            bonds=[{i,i+1} for i in range(n-1)]
            tf=[image({i},set()) for i in range(n)]+bonds
            w,r=stats(tf)
            assert w==max(2,1+max(map(len,neigh))) and max(1,L)<=r<=max(1,2*L)
            xx=[image(B,set()) for B in bonds]
            assert xx==[image(B,B) for B in bonds]==[B|(neigh[i]^neigh[i+1]) for i,B in enumerate(bonds)]
            assert min(C,L)<=stats(xx)[1]<=1+2*min(C,L)
            if C==0: assert xx==bonds
            if n<=4:
                z=np.array(list(product([0,1],repeat=n)))
                phase=(-1)**sum((z[:,i]*z[:,j] for i,j in edges if j in neigh[i]),np.zeros(len(z),int))
                for B in bonds:
                    a,c=sorted(B)
                    for p,q in product(pa,repeat=2):
                        u=local(p,a,n)@local(q,c,n)
                        U=phase[:,None]*u*phase
                        T={j for j in range(n) if any(norm(U@(s:=local(g,j,n))-s@U)>1e-8 for g in [X,Z])}
                        assert T==image({i for i,v in [(a,p),(c,q)] if v is not Z},{i for i,v in [(a,p),(c,q)] if v is not X})
                        if not C and p is q and p is not Z:
                            h=X if p is Y else Y
                            check(U,local(h,a,n)@local(h,c,n))
        for r in range(n):
            assert count[:r+1].sum()==2**(len(edges)-(n-r-1)*(n-r)//2)
        print('graphs',n,count.sum())
def cat(word,phase=1):
    v={'Z':I,'X':H,'Y':np.diag([1,1j])@H}
    return (kron([v[i][:,0] for i in word])+phase*kron([v[i][:,1] for i in word]))/np.sqrt(2)
def records(v):
    n=len(v).bit_length()-1
    rho=np.outer(v,v.conj())
    T=np.array([np.kron(x,y) for x in pa for y in pa])
    return [i for i in range(1,n) if max(abs(np.einsum('aij,ji->a',T,reduced(rho,n,i))))>1-1e-10]
def witnesses():
    for n in range(3,10):
        s=np.arange(1<<n)
        x=cat('XZXZ',1j) if n==4 else cat('Z'+('Y' if n%2 else '')+'X'*(n-1-n%2))
        out=np.empty_like(x)
        out[s^(s>>1)]=x
        print('wall witness',n,records(out))
        assert len(records(out))==(3 if n==4 else 1+(n-1)//2)
        if n==4:
            for j,b in enumerate([-Y,Z,Z],1):check(local(Y,0,4)@local(b,j,4)@out,out)
        if n in [5,6,7]:
            bits=np.array(list(product([0,1],repeat=n)))
            cz=lambda i:(-1)**(bits[:,i]*bits[:,i+1])
            w=cz(1)*(kron([I,H,H]+[I]*(n-3))@(cz(0)*cz(2)*cat('ZXZZ'+'X'*(n-4))))
            assert records(w)==list(range(2,n))
            if n==5:
                w=cz(1)*cz(3)*(kron([I,H,H,H,I])@(cz(0)*cz(2)*cat('XYYZX')))
                basis=kron([{'Y':np.diag([1,1j])@H,'Z':I}[a] for a in 'YZYYY'])
                ids=np.flatnonzero(abs(basis.conj().T@w)>1e-9)
                print('111',ids)
                assert len(ids)==2 and ids.sum()==31 and len(records(w))==4
def herm(a,f):
    d,v=np.linalg.eigh(a)
    return (v*f(d))@v.conj().T
def density(n,k):
    a=rand(n,k)
    return a@a.conj().T/norm(a)**2
def gt():
    def trace(a):return np.trace(a).real
    def ptr(a):return np.trace(a.reshape(2,2,2,2),axis1=1,axis2=3)
    for trial in range(200):
        L=rng.uniform(.1,10)
        eps=2/(1+np.exp(L))
        logs=[]
        for j in range(3):
            u=np.linalg.qr(rand(4,2))[0]
            effects=[np.outer(x.conj(),x) for x in u]
            rho=density(4,1+trial%4)
            states=[np.trace((np.kron(a,I)@rho).reshape(2,2,2,2),axis1=0,axis2=2) for a in effects]
            states=[(1-eps)*a/trace(a)+eps*I/2 for a in states]
            K=sum(np.kron(a,herm(b,np.log)) for a,b in zip(effects,states))
            W=sum(np.kron(a,b) for a,b in zip(effects,states))
            G=herm(W,np.log)
            assert min(np.linalg.eigvalsh(G-K))>=-1e-9
            check(ptr(expm(G)),I)
            x=rand(4,4)
            x=(x+x.conj().T)/3
            h=np.kron(x,I)
            def lift(v):
                return np.kron(v,I).reshape([2]*6).transpose(0,2,1,3,5,4).reshape(8,8)
            assert norm(h@lift(K)-lift(K)@h)>1e-9
            assert trace(expm(h+lift(K)))<=trace(expm(h+lift(G)))+1e-8<=trace(expm(x))+2e-8
            logs.append(K)
        # Frobenius projection onto a finite sub-hull. Solve the triangle
        # problem exactly by checking each face, including vertices.
        def vec(x):return np.r_[x.real.ravel(),x.imag.ravel()]
        A=np.array([vec(x+(np.log1p(np.exp(-L))+L/2)*np.eye(4)) for x in logs])
        u=vec(rho)/norm(rho)
        p=A[np.argmax(A@u)]
        t=np.sqrt((p@u)**2+4*L**2-p@p)-p@u
        assert t>=L-1e-10
        y=rand(4,4)
        y=vec(y+y.conj().T)
        y=2*L*y/norm(y)
        for k in [1,2,3]:
            for idx in combinations(range(3),k):
                B=A[list(idx)]-y
                w=np.linalg.solve(B@B.T,np.ones(k))
                w/=w.sum()
                if min(w)>=0 and (k==1 and idx==(0,) or norm(w@B)<best):
                    best=norm(w@B)
                    z=y+w@B
        assert u@(p-z)<=norm(y-p-t*u)**2/(4*L)+1e-9
        # Q rounding at adversarial directions, reoptimize the sender
        def direction():
            v=rng.normal(size=3)
            return v/norm(v)
        def spin(u):return sum(x*a for x,a in zip(u,pa))
        axis=direction()
        h,r=rng.uniform(.001,1,2)
        terms=[]
        lower=0
        for s in [-1,1]:
            proj=(I+s*spin(axis))/2
            d=np.trace((np.kron(proj,I)@rho).reshape(2,2,2,2),axis1=0,axis2=2)
            q=trace(d)
            d/=q
            vals=np.maximum(np.linalg.eigvalsh(d),1e-300)
            lower+=q*(vals@np.log(vals))
            logd=herm((1-eps)*d+eps*I/2,np.log)
            v=np.array([trace(a@logd)/2 for a in pa])+direction()*h
            v*=min(1,L/2/norm(v))
            terms.append(spin(v)-np.log(2*np.cosh(norm(v)))*I)
        diff=terms[1]-terms[0]
        g=np.array([trace(rho@np.kron(a,diff))/2 for a in pa])
        o=g/norm(g)
        e=np.cross(o,direction())
        new=(1-r*r/2)*o+r*np.sqrt(1-r*r/4)*e/norm(e)
        val=trace(rho@np.kron(I,sum(terms)))/2+g@new
        assert lower-val<=np.log1p(np.exp(2*h-L))+h*h/2+L*r*r/4+1e-9
    print('600 POVM compressions and noncommuting GT steps, 200 Q and V checks')
if __name__=='__main__':
    witnesses()
    gt()
    graph()
