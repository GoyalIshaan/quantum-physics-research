"""Gaussian (both parities) and general fixed-parity lower estimates."""
from core import *
from search import verify,best
assert __debug__
class Chart:
    def __init__(self,n,odd=False,gaussian=True):
        self.n=n
        self.gaussian=gaussian
        self.flip=(1<<(n-1)) if odd else 0
        self.even=np.array([x for x in range(1<<n) if not x.bit_count()%2])
        # Pfaffian recursion, grouped by degree
        self.levels=[]
        for r in range(2,n+1,2):
            idx=self.even[[x.bit_count()==r for x in self.even]]
            bits=np.array([[1<<j for j in range(n-1,-1,-1) if x>>j&1] for x in idx])
            pair=bits[:,:1]+bits[:,1:]
            self.levels.append((idx,np.searchsorted(self.even[self.even>0],pair),idx[:,None]-pair,(-1.)**np.arange(r-1)))
        self.count=n*(n-1)//2 if gaussian else len(self.even)
        if gaussian:
            ij=self.levels[0][0]
            self.levels=[(a,np.searchsorted(ij,a[:,None]^b),b,c) for a,_,b,c in self.levels]
    def seed(self,rng):
        return (rng.normal(size=self.count)+1j*rng.normal(size=self.count))/np.sqrt(self.n)
    def map(self,z):
        v=np.zeros(2**self.n,complex)
        if not self.gaussian:
            v[self.even^self.flip]=z
            return v,lambda g:g[self.even^self.flip]
        v[0]=1
        for idx,p,b,sign in self.levels:
            v[idx]=(sign*z[p]*v[b]).sum(axis=1)
        def back(g):
            g=np.roll(g,self.flip)
            grad=np.zeros_like(z)
            for idx,p,b,sign in reversed(self.levels):
                a=g[idx,None]*sign
                np.add.at(grad,p,a*v[b].conj())
                np.add.at(g,b,a*z[p].conj())
            return grad
        return np.roll(v,self.flip),back
def majoranas(n):
    mats=[]
    for j in range(n):
        for p in (X,Y):
            a=1
            for q in [Z]*j+[p]+[I]*(n-j-1):a=np.kron(a,q)
            mats.append(a)
    return np.array(mats)
def pure_gaussian(v,M):
    a=M@v
    G=(a.conj()@a.T).imag
    return np.linalg.norm(G@G+np.eye(len(G)))<2e-8
def run(n):
    rng=np.random.default_rng(909+n)
    U=fock(mode(n))
    M=majoranas(n)
    data={}
    for gauss in [True,False]:
        for odd in [False,True]:
            chart=Chart(n,odd,gauss)
            runs=[fit(U,0,0,rng,chart=chart,steps=180) for _ in range(7)]
            out=best(runs)
            verify(U,0,0,out)
            for _,v,u in runs:
                assert np.linalg.norm(v[[j for j in range(len(v)) if j.bit_count()%2!=odd]])<1e-10
                if gauss:assert pure_gaussian(v,M) and pure_gaussian(U@v,M)
            key=('G' if gauss else 'P')+str(int(odd))
            data[key+'v']=out[1];data[key+'u']=out[2]
            print(n,key,round(float(out[0]),9),flush=True)
    np.savez('fermions%d.npz'%n,**data)
if __name__=='__main__':
    import sys
    n=int(sys.argv[1]);assert 3<=n<=7
    run(n)
