"""Unsigned Clifford group checks and exact Pauli optimum. Site i uses bits 2i and 2i+1."""
assert __debug__, "use python3 -B"
import csv
from itertools import product
from collections import Counter
from functools import reduce
from operator import xor
import numpy as np
from continuous import X,Y,Z,I
H=(X+Z)/np.sqrt(2)
S=np.diag([1,1j])
CZ=np.diag([1,1,1,-1])
SW=np.eye(4)[[0,2,1,3]]
def symp(a,b):
    return (((a & (b>>1))^((a>>1)&b))&0x5555555555555555).bit_count()%2
def identity(n):
    return tuple(1<<k for k in range(2*n))
def push(u,x):
    return reduce(xor,(v for k,v in enumerate(u) if (x>>k)&1),0)
def compose(u,v):
    return tuple(push(u,x) for x in v)
def check(u):
    for i,x in enumerate(u):
        for j,y in enumerate(u):
            assert symp(x,y)==int((i^j)==1)
    return u
def local(u,i,v):
    mask=15<<(2*i)
    return tuple((x&~mask)|(push(v,(x&mask)>>(2*i))<<(2*i)) for x in u)
cz=(9,2,6,8)
hh=(2,1,8,4)
def catalog():
    gens=[((2,1,4,8),np.kron(H,I)),((1,2,8,4),np.kron(I,H)),
          ((3,2,4,8),np.kron(S,I)),((1,2,12,8),np.kron(I,S)),(cz,CZ)]
    todo=[identity(2)]
    seen={todo[0]:np.eye(4)}
    paulis=[np.kron(a,b) for b in (I,X,Z,Y) for a in (I,X,Z,Y)]
    for u in todo:
        v=seen[u]
        check(u)
        assert np.allclose(v@v.conj().T,np.eye(4))
        for a,b in zip(identity(2),u):
            assert abs(abs(np.trace(v@paulis[a]@v.conj().T@paulis[b]))-4)<1e-12
        # Opposite product rays stay opposite iff each output single-site
        # plane contains an odd member of the input two-axis subgroup.
        assert any(
            all(any(push(u,t) in plane for t in (x,z)) for plane in ((1,2,3),(4,8,12)))
            for x in (1,2,3) for z in (4,8,12))
        for g,w in gens:
            a=compose(g,u)
            if a not in seen:
                seen[a]=w@v
                todo.append(a)
    assert len(todo)==720
    loc=[v for v in todo if v[0]<4 and v[1]<4]
    assert len(loc)==36
    classes={}
    for perm in (identity(2),(4,8,1,2)):
        for g in (identity(2),cz):
            orbit={compose(a,compose(perm,compose(g,b))) for a in loc for b in loc}
            assert len(orbit)==(36 if g==identity(2) else 324)
            for v in orbit:
                assert v not in classes
                classes[v]=g==cz
    assert set(classes)==set(todo)
    return todo

def extend(basis,v):
    for p in basis:
        v=min(v,v^p)
    if v==0: return basis
    return sorted(basis+[v],reverse=True)

def optimum(u):
    # Work in output coordinates. Keep nonempty lists on both sides.
    n=len(u)//2
    check(u)
    m=n-1
    planes=[[(x,y,x^y) for x,y in zip(v[::2],v[1::2])] for v in (u,identity(n))]
    forbidden=planes[0][0]+planes[1][0]
    best=0
    def valid(basis):
        return all(extend(basis,v) is not basis for v in forbidden)
    def search(left,right,basis,a,b):
        nonlocal best
        if a+b+len(left)+len(right)<=best: return
        if not left:
            if a==0:return
            if b: best=max(best,a+b)
            if not right:return
            search(right,[],basis,b,a)
            return
        row=left[0]
        for v in row:
            others=[tuple(w for w in r if not symp(w,v)) for r in right]
            others=[r for r in others if r]
            if a+b+len(left)+len(others)<=best:continue
            p=extend(basis,v)
            if p is basis or valid(p):
                search(left[1:],others,p,a+1,b)
        search(left[1:],right,basis,a,b)
    def checks(t):
        return [[a^x for x in row] for a in t[0] for row in t[1:]]
    l,r=map(checks,planes)
    for i,j in product(range(0,3*m,m),repeat=2):
        search(l[i:i+m],r[j:j+m],[],0,0)
    assert best>m
    return best

def canonical(n,edges,mis):
    u=identity(n)
    for i in range(0,n-1,2):
        if edges[i]:u=local(u,i,cz)
    for i,b in enumerate(mis,1):
        if b:u=local(u,i-1,(1,2,8,4))
    for i in range(1,n-1,2):
        if edges[i]:u=local(u,i,cz)
    return u

def patterns(n):
    total=0
    bad=0
    cases=0
    for edges in product((0,1),repeat=n-1):
        for mis in product(*[(0,1) if x and y else (0,) for x,y in zip(edges,edges[1:])]):
            cases+=1
            cnt=9**sum(edges)*2**sum(mis)*3**(n-2-sum(x*y for x,y in zip(edges,edges[1:])))
            total+=cnt
            forbidden=any(x and y for x,y in zip(mis,mis[1:]))
            if n<=4 or (n==5 and all(mis)): forbidden=False
            if forbidden:bad+=cnt
            if n>=3:
                val=optimum(canonical(n,edges,mis))
                assert (val<2*n-2)==forbidden,(edges,mis,val)
    assert total==10**(n-1)*3**(n-2)
    print('canonical',n,cases,bad,total,bad/total,flush=True)

def structured():
    for n in range(3,9):
        u=identity(n)
        # forward adjacent differences in descending gate order
        for i in reversed(range(n-1)):u=local(u,i,(5,2,4,10))
        assert optimum(u)==(2*n-2 if n<=4 else n+(n-1)//2)
        if n>=4:
            u=local(local(local(identity(n),0,cz),2,cz),1,compose(cz,hh))
            assert optimum(u)==2*n-2-(n>=5)
    for n in range(3,8):patterns(n)

def run(gates,N=100):
    with open('clifford.csv','w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['n','depth','sample','M','gate_indices'])
        for n in range(4,8):
            for d in range(1,5):
                cnt=Counter()
                for i in range(N):
                    rng=np.random.default_rng([80105,n,d,i])
                    u=identity(n)
                    ids=[]
                    for layer in range(d):
                        for j in range(layer%2,n-1,2):
                            k=int(rng.integers(len(gates)))
                            ids.append(str(k))
                            u=local(u,j,gates[k])
                    s=optimum(u)
                    if n==4 or d==1:assert s==2*(n-1)
                    cnt[s]+=1
                    wr.writerow([n,d,i,s,' '.join(ids)])
                f.flush()
                print(n,d,sum(k*v for k,v in cnt.items())/N,dict(cnt),flush=True)
if __name__=='__main__':
    gates=catalog()
    structured()
    run(gates)
