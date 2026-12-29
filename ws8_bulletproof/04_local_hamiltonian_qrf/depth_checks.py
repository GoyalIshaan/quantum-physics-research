"""Check spin-flip classification, exceptional five-site witness and all saved scores."""
assert __debug__, "use python3 -B"
from clifford import X,Y,Z,I,CZ,H,SW
from continuous import circuit,unpack,direct,haar
from itertools import combinations,product
from functools import reduce
import numpy as np
import csv
def kron(*v):
    return reduce(np.kron,v)
F=kron(Y,Y)
magic=np.array([[1j,0,0,1j],[1,0,0,-1],[0,1,1,0],[0,1j,-1j,0]]).T/np.sqrt(2)
assert np.allclose(F@magic.conj(),magic)
assert np.allclose(magic.conj().T@magic,np.eye(4))
def rays(q):
    a,b=q.T
    w=np.column_stack((a+1j*b,a-1j*b))/np.sqrt(2)
    assert np.allclose(F@w[:,0].conj(),w[:,1])
    assert abs(np.linalg.det(w[:,0].reshape(2,2)))<1e-10
    return w
def mixings(v):
    w=magic.conj().T@v@magic
    m=w.T@w
    assert np.allclose(m@m.conj(),np.eye(4))
    _,q=np.linalg.eigh(m.real+np.sqrt(2)*m.imag)
    z=np.diag(q.T@m@q)
    assert np.allclose(q.T@m@q,np.diag(z))
    assert np.allclose(abs(np.linalg.eigvals(F@v.T@F@v)[:,None]-z).min(1),0)
    out= w@q*np.exp(-.5j*np.angle(z))
    assert np.max(abs(out.imag))<1e-10
    scores=[]
    for i,j in combinations(range(4),2):
        a=rays(magic@q[:,[i,j]])
        b=rays(magic@out[:,[i,j]])
        t=b.conj().T@v@a
        assert np.allclose(v@a,b@t)
        assert np.allclose(t@t.conj().T,I)
        score=abs(z[i]+z[j])/2
        assert abs(abs(2*abs(t[0,0])**2-1)-score)<1e-10
        # t and conjugate t on paired blocks preserve the logical Bell vector.
        assert np.allclose(kron(t,t.conj())@np.eye(2).ravel(),np.eye(2).ravel())
        scores.append(score)
    return np.array(scores)

def depth_one():
    v=magic@np.diag(np.exp(1j*np.pi*np.arange(4)/4))@magic.conj().T
    assert np.isclose(max(mixings(v)),1/np.sqrt(2))
    for u in (CZ,SW,SW@CZ,np.eye(4)):
        assert abs(max(mixings(u))-1)<1e-12
    rng=np.random.default_rng(8106)
    for _ in range(50):
        a,b=[mixings(haar(4,rng)) for _ in range(2)]
        assert max(a)<1-1e-12 and abs(a[:,None]-b).min()>1e-10
    print('spin flip and logical mixing checks passed')

def candidates(v):
    # Product conditions for both antipodes are linear in squared coordinates.
    w=magic.conj().T@v@magic
    m=w.T@w
    _,q=np.linalg.eigh(m.real+np.sqrt(2)*m.imag)
    z=np.diag(q.T@m@q)
    assert np.allclose(q.T@m@q,np.diag(z))
    a=np.stack([np.ones(4),z.real,z.imag])
    _,s,b=np.linalg.svd(a)
    assert min(s)>1e-9 and min(abs(b[-1]))>1e-10
    root=np.sqrt(b[-1]+0j)
    result=[]
    for signs in product((1,-1),repeat=3):
        r=magic@q@(root*np.array([1,*signs]))
        r/=np.linalg.norm(r)
        t=F@r.conj()
        assert max(abs(np.linalg.det(p.reshape(2,2))) for p in (r,t,v@r,v@t))<1e-10
        left,_,right=np.linalg.svd((v@r).reshape(2,2))
        u,_,h=np.linalg.svd((v@t).reshape(2,2))
        overlaps=[abs(np.vdot(left[:,0],u[:,0])),abs(np.vdot(right[0],h[0]))]
        assert min(overlaps)<1e-9 and max(overlaps)<1-1e-10
        result.append((left[:,0],right[0]))
    return result

def depth_two_haar():
    rng=np.random.default_rng(8412)
    for _ in range(40):
        a,b=[candidates(haar(4,rng)) for _ in range(2)]
        u=haar(4,rng)
        assert len(a)==len(b)==8
        for (_,v),(w,_) in product(a,b):
            assert abs(np.linalg.det((u@kron(v,w)).reshape(2,2)))>1e-10
    print('Haar depth-two finite candidates passed')

def special():
    # phase conventions fixed here rather than delegated to eigh
    basis={'X':H,'Y':np.diag([1,1j])@H,'Z':I}
    axes=lambda s:kron(*(basis[t] for t in s))
    u=kron(I,CZ,CZ)@kron(I,H,H,H,I)@kron(CZ,CZ,I)
    assert np.allclose(u@u.conj().T,np.eye(32))
    a=axes('XYYZX')
    b=axes('YZYYY')
    for phase in (1,-1):
        out=b.conj().T@u@(a[:,0]+phase*a[:,-1])
        ix=np.where(abs(out)>1e-10)[0]
        assert len(ix)==2 and sum(ix)==31 and np.allclose(abs(out[ix]),1)
    # Explicit minimal circuit and M=2m-1 lower witness
    for n in range(5,9):
        v=kron(I,CZ,I)@kron(I,H,H,I)@kron(CZ,CZ)
        a=axes('ZXZZ'+'X'*(n-4))
        psi=(a[:,0]+a[:,-1])/np.sqrt(2)
        out=kron(v,np.eye(2**(n-4)))@psi
        assert np.isclose(direct(psi,[np.array([0,0,1])]*(n-1)),1)
        assert np.isclose(direct(out,[np.array([0,0,1])]*(n-1)),(n-2)/(n-1))
    print('five-site exception and obstruction lower witnesses passed')

def saved():
    with np.load('witnesses.npz') as w, open('haar.csv') as f:
        records=list(csv.DictReader(f))
        assert len(w)==len(records)==256
        for r in records:
            n,d,i=[int(r[k]) for k in ('n','depth','sample')]
            u=circuit(n,d,np.random.default_rng([80104,n,d,i]))
            psi,_,axes,_=unpack(w[f'w{n}_{d}_{i}'],len(u))
            for s,a,key in zip((psi,u@psi),axes,('c1_feasible','c2_feasible')):
                assert abs(direct(s,a)-float(r[key]))<1e-10
    with open('clifford.csv') as f:
        rows=list(csv.DictReader(f))
        assert len(rows)==1600
    for n in range(4,8):
        for d in range(1,5):
            a,b=([float(r[key]) for r in data if (int(r['n']),int(r['depth']))==(n,d)]
                 for data,key in ((records,'sum'),(rows,'M')))
            assert len(a)==16 and len(b)==100
            print(n,d,f'{np.mean(b):.2f}',b.count(2*n-2),f'{np.mean(a):.4f} ({np.std(a,ddof=1):.4f})')
if __name__=='__main__':
    depth_one()
    depth_two_haar()
    special()
    saved()
