"""Graph/chain Pauli supports, direct sign checks and exact dynamical envelopes."""
assert __debug__, "use python3 -B"
from itertools import combinations, product
from functools import reduce
import numpy as np
from continuous import I,X,Y,Z,direct,haar
from scipy.special import xlogy

def size(s):
    return len(s),max(s)-min(s)
def maxima(sets):
    return tuple(map(max,zip(*map(size,sets))))
def diag(bits,edges):
    return (-1.)**sum((bits[:,i]*bits[:,j] for i,j in edges),start=np.zeros(len(bits),int))
def bits_for(n):
    return (np.arange(2**n)[:,None]>>np.arange(n-1,-1,-1))&1
def table(n):
    terms=[]
    for i in range(n):
        for a in (1,2,3):
            terms.append(((i,), (a,), ['generic']+(['TFIM'] if a==1 else [])))
    for i in range(n-1):
        for a,b in product((1,2,3),repeat=2):
            terms.append(((i,i+1),(a,b),['generic']+(['XXZ'] if a==b else [])+(['TFIM'] if a==b==2 else [])))
    return terms

def verify(n,edges,dense=False):
    nb=[set() for _ in range(n)]
    for i,j in edges:
        nb[i].add(j)
        nb[j].add(i)
    chain=[{i,i+1} for i in range(n-1)]
    stars=[{i}|nb[i] for i in range(n)]
    differences=[pair|(nb[i]^nb[i+1]) for i,pair in enumerate(chain)]
    # single transverse site, with adjacent longitudinal factor toggled
    mixed=[{i}|(nb[i]^{j}) for pair in chain for i,j in (sorted(pair),sorted(pair,reverse=True))]
    expected={'TFIM':maxima(chain+stars),'XXZ':maxima(differences),
              'generic':maxima(chain+stars+mixed+differences)}
    bw=max([j-i for i,j in edges]+[0])
    comp_bw=max([j-i for i,j in combinations(range(n),2) if j not in nb[i]]+[0])
    assert expected['TFIM'][0]==max(2,max(map(len,stars)))
    r=expected['TFIM'][1]
    assert max(1,bw)<=r<=max(1,2*bw)
    assert min(bw,comp_bw)<=expected['XXZ'][1]<=2*min(bw,comp_bw)+1
    assert expected['generic'][1]<=2*bw+1
    seen=set()
    actual={k:[] for k in expected}
    if dense:
        phase=diag(bits_for(n),edges)
        mats=(I,X,Z,Y)
        matrix=lambda v:reduce(np.kron,[mats[t] for t in v])
    for sites,ops,tags in table(n):
        a=[0]*n
        for i,x in zip(sites,ops):a[i]=x
        b=a.copy()
        for i,j in edges:
            b[i]^=2*(b[j]&1)
            b[j]^=2*(b[i]&1)
        assert tuple(b) not in seen
        seen.add(tuple(b))
        supp={i for i,x in enumerate(b) if x}
        for key in tags:actual[key].append(supp)
        if dense:
            v=phase[:,None]*matrix(a)*phase
            w=matrix(b)
            assert np.array_equal(v,w) or np.array_equal(v,-w)
    assert expected=={k:maxima(t) for k,t in actual.items()}
    return expected

def graphs():
    rng=np.random.default_rng(8123)
    for n in range(2,7):
        e=list(combinations(range(n),2))
        for mask in range(2**len(e)):
            edges=[edge for i,edge in enumerate(e) if mask>>i&1]
            verify(n,edges,n<=4 or (n==5 and mask%53==0))
        print('all graphs',n,2**len(e),flush=True)
    n=8
    e=list(combinations(range(n),2))
    for edges in ([],[(i,i+1) for i in range(n-1)],[(0,i) for i in range(1,n)],e,
                  [pair for pair in e if rng.integers(2)]):
        print('n=8',edges,verify(n,edges))

def h(r):
    p=np.clip((1+r)/2,0,1)
    return -(xlogy(p,p)+xlogy(1-p,1-p))/np.log(2)
def dynamics():
    rng=np.random.default_rng(8404)
    for n in range(4,10):
        bits=bits_for(n)
        z=1-2*bits
        m=n-1
        phase=diag(bits,[(i,i+1) for i in range(m)])
        observed=[]
        for t in np.linspace(0,np.pi/2,65):
            psi=np.exp(-1j*t*z[:,0]*z[:,1:].sum(1))/np.sqrt(2**n)
            c,s=abs(np.cos(2*t)),abs(np.sin(2*t))
            a=direct(psi,[np.array([0.,0.,1.])]*m)
            assert abs(a-h(c))<1e-11
            v=phase*psi
            bounds=[]
            for j in range(1,n):
                w=np.moveaxis(v.reshape((2,)*n),j,1).reshape(4,-1)
                rho=(w@w.conj().T).reshape(2,2,2,2)
                p=[I,X,Y,Z]
                mat=np.array([[np.trace(rho.reshape(4,4)@np.kron(l,r)).real for r in p] for l in p])
                expected=np.zeros((4,4))
                expected[0,0]=1
                expected[2,0]=s*c**(m-1)
                expected[1,3]=c**m if j==1 else s**2*c**(m-2)
                k=1 if j<=2 else (2 if j==m else 3)
                expected[1 if j==1 or k==2 else 2,2 if j==1 else 1]=s**k*c**(m-1-k)
                assert np.max(abs(abs(mat)-expected))<1e-12
                a2=expected[2,0]**2
                t2=np.linalg.norm(mat[1:,1:],2)**2
                bounds.append(min(1,t2/(1-a2)))
            axes=rng.normal(size=(m,3))
            axes/=np.linalg.norm(axes,axis=1)[:,None]
            b=direct(v,axes)
            assert b<=np.mean(bounds)+1e-11
            assert sum(bounds)<=(1 if m>=4 else 1+8/23)+1e-11
            if t==0:assert np.isclose(direct(v,[np.array([1.,0.,0.])]*m),1/m)
            if np.isclose(t,np.pi/4):
                assert np.isclose(a,1)
                axis=np.array([1.,0.,0.]) if m==3 else np.array([0.,1.,0.])
                assert abs(direct(v,[axis]*m)-np.mean(bounds))<1e-10
                assert np.isclose(sum(bounds),float(m<=4))
            observed.append((a,np.mean(bounds)))
        print('star',n,'peaks (original, cluster upper bound)',np.max(observed,axis=0))
def additional_checks():
    from math import comb
    rng=np.random.default_rng(822)
    for m in range(4,1001):
        assert all(b<=comb(m,k) for k,b in enumerate([1,3,m+2,m-2,m-3]))
    for n in range(3,8):
        edges=[(i,j) for i,j in combinations(range(n),2) if rng.integers(2)]
        phase=diag(bits_for(n),edges)
        cs,ds=[[haar(2,rng) for _ in range(n)] for _ in range(2)]
        c,d=[reduce(np.kron,g) for g in (cs,ds)]
        u=(c*phase)@d
        assert np.allclose(u@u.conj().T,np.eye(2**n))
        for p in (.5,.23,.01):
            g=np.zeros(2**n,complex)
            g[[0,-1]]=[np.sqrt(p),1j*np.sqrt(1-p)]
            v=d.conj().T@g
            for w,rot in [(v,ds[0].conj().T),(u@v,cs[0])]:
                axis=np.array([np.vdot(rot[:,0],a@rot[:,0]).real for a in (X,Y,Z)])
                assert abs(direct(w,[axis]*(n-1))-h(abs(1-2*p)))<1e-11
        # Dressed TFIM at the complete graph after Hadamards
        # has Z fields and XX edges. Each XX maps to YY.
        complete=list(combinations(range(n),2))
        ph=diag(bits_for(n),complete)
        for j in range(n-1):
            edge=lambda a:reduce(np.kron,[a if k in (j,j+1) else I for k in range(n)])
            assert np.array_equal(ph[:,None]*edge(X)*ph,edge(Y))
        # A nonzero full-weight coefficient for one sampled global Haar rotation.
        v=haar(2**n,rng)
        t=-sum(reduce(np.kron,[X if k==j else I for k in range(n)]) for j in range(n))
        t-=sum(reduce(np.kron,[Z if k in (j,j+1) else I for k in range(n)]) for j in range(n-1))
        assert abs(np.trace(reduce(np.kron,[Z]*n)@v@t@v.conj().T))>1e-10
    print('dressed graphs, Haar and Bernstein coefficients passed')

if __name__=='__main__':
    additional_checks()
    graphs()
    dynamics()
