"""Uniform symplectic sampling, exact balanced-check search, continuous witnesses."""
assert __debug__
import sys
if sys.flags.optimize:
    raise RuntimeError("assertions required")
import itertools as it
from collections import Counter
import csv,math
from haar import np,normal,pauli,unit,independent,pack,ghz

# Bits 2i,2i+1 give X,Z. Unsigned factors 1,2,3 are X,Z,Y.
def sp(a,b):
    return (((a&(b>>1))^(b&(a>>1))) & 0x55555555555555555555).bit_count()&1
def standard(n):
    return [(1<<(2*i),2<<(2*i),3<<(2*i)) for i in range(n)]
def sample(n,rng):
    assert n<=15
    pairs=[]
    def draw():
        v=int(rng.integers(1<<(2*n)))
        for x,z,_ in pairs:
            v^=x*sp(v,z)^z*sp(v,x)
        return v
    for i in range(n):
        x=draw()
        while not x: x=draw()
        z=draw()
        while not sp(x,z): z=draw()
        pairs.append((x,z,x^z))
    assert all(sp(a,b)==(i==j and a!=b) for i,t in enumerate(pairs)
               for j,s in enumerate(pairs) for a in t for b in s)
    return pairs
def span(xs):
    s={0}
    for x in xs:
        if x not in s: s.update([v^x for v in s])
    return s
def balanced(n,xs,a,b):
    s=span(xs)
    if a in s or b in s: return False
    # Exhibit one balanced stabilizer completion by avoiding both cosets.
    gens=list(xs)
    while len(s)<2**n:
        for v in range(1,4**n):
            if v in s or v^a in s or v^b in s: continue
            if not any(sp(v,h) for h in gens): break
        else: raise AssertionError
        s.update([v^w for w in s]);gens.append(v)
    assert a not in s and b not in s and all(sp(v,h)==0 for v in gens for h in gens)
    assert all(h in s for h in xs)
    return True
def possible(n,F,k):
    I=standard(n)
    m=n-1
    for a,b in it.product(I[0],F[0]):
        left=[[a^x for x in t] for t in I[1:]]
        right=[b^x for t in F[1:] for x in t]
        masks={h:sum(1<<j for j,v in enumerate(right) if not sp(h,v)) for t in left for h in t}
        base=sum(1<<(3*j) for j in range(m))
        for sub in it.combinations(left,k):
            for L in it.product(*sub):
                bits=(1<<(3*m))-1
                for h in L: bits &= masks[h]
                if ((bits|(bits>>1)|(bits>>2))&base).bit_count()<k: continue
                options=[[right[j] for j in range(i,i+3) if bits>>j&1] for i in range(0,3*m,3)]
                for sites in it.combinations([s for s in options if s],k):
                    for R in it.product(*sites):
                        if balanced(n,L+R,a,b): return True
    return False
def factor(v,i):
    return (v>>(2*i))&3
def apply(h,x):
    n=len(x).bit_length()-1
    flip=sum((factor(h,i)&1)<<(n-1-i) for i in range(n))
    phase=sum((factor(h,i)>>1)<<(n-1-i) for i in range(n))
    inds=np.arange(len(x))
    return (x*(1j**((flip&phase).bit_count()))*(1.-2*(np.bitwise_count(inds&phase)%2)))[inds^flip]
def matrix(F,rng):
    # Build U^dagger via the common +1 Z eigenvector and X translations.
    n=len(F)
    y=unit(normal(rng,2**n))
    for _,z,_ in F: y=unit(y+apply(z,y))
    cols=[y]
    for x,_,_ in F[::-1]: cols.extend([apply(x,v) for v in cols])
    V=np.array(cols).T
    assert np.linalg.norm(V.conj().T@V-np.eye(len(y)))<1e-9
    for t,s in zip(standard(n),F):
        for a,b in zip(t,s):
            assert min(np.linalg.norm(V@apply(a,y)-sign*apply(b,V@y)) for sign in ([1,-1] if a==t[2] else [1]))<1e-9
    return V
def local_word(h,F):
    return sum((sp(h,z)+2*sp(h,x))<<(2*i) for i,(x,z,_) in enumerate(F))
ops=[np.eye(2),pauli[0],pauli[2],pauli[1]]
def branch(n,axis,h,d,eigen=1):
    # Two product strings. Fix opposite sender eigenvalue by one parity bit.
    assert factor(h,0) in (0,axis)
    signsite=next((j for j in range(1,n) if factor(h,j)),None)
    if signsite is None: return None
    terms=[]
    for s in (1,-1):
        signs=[s]*n
        signs[signsite]*=eigen*s**sum(bool(factor(h,i)) for i in range(n))
        v=np.array([1.])
        for i in range(n):
            op=ops[axis if i==0 else (factor(h,i) or 2)]
            v=np.kron(v,np.linalg.eigh(op)[1][:,(signs[i]+1)//2])
        terms.append(v*math.sqrt((1+s*d)/2))
    y=sum(terms)
    assert np.linalg.norm(apply(h,y)-eigen*y)<1e-9
    return y
def demo(n,F,rng):
    V=matrix(F,rng)
    a=factor(F[0][1],0) or 2
    h=local_word(a,F)
    x=branch(n,a,F[0][1],-.25)
    probe=ghz(2**n)[:,0]
    sign=np.sign(np.vdot(V@apply(h,probe),apply(a,V@probe)).real)
    y=branch(n,2,h,-.25,int(sign))
    if x is None or y is None: return None
    assert np.linalg.norm(apply(a,V@y)-V@y)<1e-9
    v=np.zeros((2,n-1,3));v[0,:,[0,0,2,1][a]]=1;v[1,:,2]=1
    Y=np.stack([x,V@y],axis=1)/np.sqrt(2)
    c=independent(V.conj().T,n,pack(Y,v))
    # Check fixed-axis GHZ mixture and coherent benchmark in the same Clifford.
    v[0]=v[1]
    g=ghz(2**n)
    mix=np.c_[g,V@g]/np.sqrt(2)
    cm=independent(V.conj().T,n,pack(mix,v))
    cp=independent(V.conj().T,n,pack(unit(mix.sum(axis=1,keepdims=True)),v))
    return [*c,*cm,*cp]
def bounds():
    for n in (128,512,2048,8192):
        k=math.ceil(6*math.log2(n))
        t=(k+1)//2
        cost=2*math.log2(math.comb(n-1,k)*3**(k+1))
        exps=[cost-(2*n-2*k-t-1)*t,cost+k*(1-k/2)]
        assert max(exps)<-1
        print('k union exponents',n,k,exps)
if __name__=='__main__':
    bounds()
    with open('checks.csv','w',newline='') as out,open('cliff_demo.csv','w',newline='') as demos:
        w=csv.writer(out);z=csv.writer(demos)
        w.writerow(['n','draw','max_simultaneous','symplectic_pairs'])
        z.writerow(['n','draw','biased1','biased2','mix1','mix2','pure1','pure2'])
        for n in range(4,10):
            results=[]
            for i in range(32 if n<=8 else 4):
                rng=np.random.default_rng([72388,n,i])
                F=sample(n,rng)
                if i<4:
                    vals=demo(n,F,rng)
                    if vals is not None: z.writerow([n,i,*vals])
                if n<=8:
                    k=next(k for k in range(n-1,0,-1) if possible(n,F,k))
                    results.append(k)
                    w.writerow([n,i,k,str(F)])
            if n==4: assert min(results)==3
            print(n,Counter(results),flush=True)
