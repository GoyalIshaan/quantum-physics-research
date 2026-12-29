"""Additional attacks on conditioning, incidence factors and limiting arguments."""
assert __debug__
from paulis import sym,span,Fr
from frontier import np,rng,norm,rand,unit,I,X,Y,Z,pa,kron
from itertools import combinations,product
from math import ceil,log2,comb
def exposure():
    # Exact conditional counts on ALL reachable commuting prefixes.
    for n,k in [(3,2),(4,2),(5,3),(4,3),(4,4),(5,5)]:
        x=tuple(1<<i for i in range(k))
        t=(k+1)//2
        counts={():1}
        total=1
        for i in range(k):
            new={}
            den=2**(2*n-i)-2**i
            for y,weight in counts.items():
                dim=k+i-len(span(x+y))
                assert dim<t
                allowed=0
                # X^perp elements have first k Z bits zero
                for low,high in product(range(1<<n),range(1<<(n-k))):
                    v=low|(high<<(k+n))
                    if any(sym(v,g,n) for g in y):continue
                    z=span((*y,v))
                    if len(z)<=i:continue
                    allowed+=1
                    if k+i+1-len(span(x+z))<t:
                        new[z]=new.get(z,0)+weight
                assert allowed==2**(2*n-i-k+dim)-2**i
                assert (allowed/den)**2<=2**(2-k)
            counts=new
            total*=den
        s=Fr(sum(counts.values()),total)
        assert s*s<=Fr(2)**(k*(2-k))
        print('survival probability',n,k,s)
    for n in (128,256,1024,4096):
        k=ceil(6*log2(n))
        t=ceil(k/2)
        logcost=2*log2(comb(n-1,k)*3**(k+1))
        f=1+logcost+max(k*(1-k/2),-(2*n-2*k-t-1)*t)
        print('union log2 upper',n,f)
        assert f<0
def wall():
    # Exhaust all masks capable of violating the long-chain upper bound.
    for m in range(7,14):
        total=0
        for d in range((m-3)//2+1):
            for holes in combinations(range(1,2*m+1),d):
                J={i for i in range(m+1) if m+i not in holes or i==0}
                K=set(range(m+1))-set(holes)
                k,r=max(J),max(K)
                A={j for j in range(1,m) if j in K and {j,j+1}<=J}
                D={j for j in range(1,m) if j in J and {j-1,j}<=K}
                assert max(A)>=2 and D.intersection(range(2,r)) and min(D)<max(A)
                assert A.intersection(range(2,k-1)) or (k==r==m and len(K)==m+1)
                assert min(J.intersection(range(2,k-1)))<max(K.intersection(range(2,k-1)))
                total+=1
        print('hole patterns',m,total)
    # Wall pullback of arbitrary transverse letters at sites 1,3,5,7.
    n=8
    pos=[1,3,5,7]
    def tensor(d):return kron([d.get(i,I) for i in range(n)])
    v=unit(rand(2**n))
    T,S=[],[]
    for j in pos:
        a,b=rng.uniform(-4,4,2)
        T.append(tensor({j:np.sin(a)*Y+np.cos(a)*Z}))
        x=tensor({i:X for i in range(j,n)})
        z=tensor({j-1:Z,j:Z})
        S.append(np.cos(b)*x+1j*np.sin(b)*(x@z))
    for i,j in product(range(4),repeat=2):
        if i!=j:assert norm(T[i]@(S[j]@v)-(1 if i<j else -1)*S[j]@(T[i]@v))<1e-10
    A,B,C,D=T[0],S[1],T[2],S[3]
    assert norm(A@(D@v))<=norm((A-C)@v)+norm((B-D)@v)+1e-10
    # Adversarial conditional means for the bond averaging step. Correlated
    # classical joint distributions on all outcomes with a hidden sender.
    for N in range(2,11):
        x=np.array(list(product([-1,1],repeat=N)))
        for _ in range(100):
            w=rng.dirichlet(np.full(2**(N+1),10**rng.uniform(-2,0))).reshape(2,-1)
            q=rng.uniform(-1,1)
            ex=w.sum(0)@(x.mean(1)-q)**2
            cost=0
            for i in range(N):
                rev=w[:,np.arange(len(x))^(1<<i)]
                mu=np.divide(w-rev,w+rev,out=np.zeros_like(w),where=w+rev!=0)*x[:,N-1-i]
                cost+=np.sum(w*(mu-q)**2)/N
            # Jensen on all leave-one-out conditional means, plus diagonal error
            assert ex<=cost+8/N+1e-10
    print('ordered signs and conditioning OK')
def haar():
    # Direct sum of positive parts and numerical tail integration
    for d in (2,4,8):
        V,R=np.linalg.qr(rand(15000,d,d))
        M=abs(V)**2
        p,q=rng.dirichlet(np.full(d,.1),size=2)
        z=p@M@q
        for t in [1.1/d,1.7/d,.96]:
            a=(d*t-1)/(d-1)
            v=np.maximum(z-a,0)
            assert np.all(v<=p@np.maximum(M-a,0)@q+1e-12)
            upper=(1-a)**d/d
            assert v.mean()<=upper+.012
            assert (z>=t).mean()<=upper/(t-a)+.04
            assert abs(upper/(t-a)-(1-a)**(d-1))<1e-12
    print('Haar positive-part checks OK')
if __name__=='__main__':
    exposure()
    wall()
    haar()
