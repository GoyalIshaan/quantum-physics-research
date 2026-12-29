"""Exact orthogonal chain model and independent tests of scalar extremizers."""
assert __debug__
import sys
if sys.flags.optimize: raise RuntimeError("assertions required")
from verify import np,F,G,info,balance,h
from haar import normal,unit,normalize,pauli
rng=np.random.default_rng(123617)
def path():
    # Build two involutions that exchange opposite nodes of a finite path.
    # Complete unmatched ends locally. The input has no mass on the last layer.
    length=10
    side=2*(length+1); dim=2*side+4
    V=np.eye(dim).reshape(dim,-1,2).transpose(1,0,2)
    for _ in range(150):
        T=[];edges=[]
        for col in [0,1]:
            A=np.zeros((dim,dim),complex)
            links=[];used=set()
            for j in range(2,side):
                if (j%2+j//2)%2!=col:continue
                i=j-2
                assert i not in used and j not in used
                used.update([i,j]);links.append((i,j))
                A+=V[j]@V[i].T+V[i]@V[j].T
            assert col not in used and (1-col) in used
            for j in set(range(side+2))-used:
                u=normalize(rng.normal(size=3))
                A+=V[j]@sum(u[:,None,None]*pauli)@V[j].T
            assert np.linalg.norm(A@A-np.eye(dim))<1e-12
            assert abs(np.trace(A))<1e-12
            edges.append(links);T.append(A)
        y=normal(rng,(dim,int(rng.integers(1,5))))
        y*=np.exp(2*rng.normal(size=(dim,1)))
        y[2*side-4:2*side]=0
        y=unit(y)
        m=(abs(y)**2).sum(axis=1).reshape(-1,2).sum(axis=1)
        r=m[side:].sum()
        tags=[]
        for c in (0,1):
            t=sum(m[j] for i,j in edges[c])+r/2
            p=m[c];u=max(0,1-p)
            rem=y-V[c]@(V[c].T@y)
            b=np.vdot(rem,T[c]@rem).real
            tags.append(p+t)
            assert abs(b)<=2*np.sqrt(max(0,t*(u-t)))+1e-10
            assert balance(p,b)<=F(p+t)+1e-10
            d=np.linspace(-p,p,51)
            assert max(info(p,b,d))<=F(p+t)+1e-10
        assert abs(sum(tags)-1)<1e-10
    print('orthogonal paths PASS')
def classical():
    for p in np.linspace(0,1,301):
        u=1-p;b=u;d=-min(p,u/2)
        a=(1+p+b+2*d)/4
        R=np.array([[a,(u+b)/4],[(u-b)/4,(1+p-b-2*d)/4]])
        assert np.min(R)>-1e-12 and abs(R.sum()-1)<1e-10
        def S(v):
            z=v[v>1e-15]
            return -z@np.log2(z)
        chi=S(R.sum(axis=0))+S(R.sum(axis=1))-S(R.ravel())
        assert abs(chi-G(p))<1e-11
        for z in (.1,.2,.5,.75,1.):
            # Any binary sender measurement on a diagonal state is a channel.
            Q=np.array([[1-z,z],[z,1-z]])@R
            assert S(Q.sum(axis=0))+S(Q.sum(axis=1))-S(Q.ravel())<=chi+1e-10
    print('Clifford extremal tables PASS')
def extension_counts():
    from clifford import sp,span
    # Enumerate ordered commuting pairs in F_2^6 and their first two pairing bits.
    n=3;D=4**n
    X=span([1,4]);stages=0
    for v in range(1,D):
        if v in X:continue
        row=[w for w in range(D) if not sp(v,w)]
        assert len(row)==D//2
        bits=np.bincount([sp(w,1)+2*sp(w,4) for w in row],minlength=4)
        assert np.all(bits==D//8)
        legal=[w for w in row if w not in (0,v)]
        assert len(legal)==D//2-2
        stages+=len(legal)
    assert stages==(D-len(X))*(D//2-2)
    print('symplectic exposure PASS')
if __name__=='__main__':
    path();classical();extension_counts()
