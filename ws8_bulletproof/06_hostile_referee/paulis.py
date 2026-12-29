"""Binary Pauli arithmetic. Bits j and n+j encode X and Z at site j."""
assert __debug__
from itertools import product,permutations
from fractions import Fraction as Fr
from functools import reduce
from operator import xor
from frontier import np,rng,I,X,Y,Z,pa,kron,rand,norm,MI,G

def sym(a,b,n):
    return (((a>>n)&b)^((b>>n)&a)).bit_count()%2
def letters(j,n): return (1<<j,1<<(n+j),(1<<j)|(1<<(n+j)))
def span(vs):
    piv={}
    for v in vs:
        while v:
            j=v.bit_length()
            if j not in piv:
                piv[j]=v
                break
            v^=piv[j]
    for j in sorted(piv):
        for k in piv:
            if k>j and piv[k]>>(j-1)&1:piv[k]^=piv[j]
    return tuple(sorted(piv.values()))
def ghz(n):
    for w in product(*(letters(i,n) for i in range(n))):
        diag=[w[0]^v for v in w[1:]]
        off=reduce(xor,(next(x for x in letters(i,n) if x!=v) for i,v in enumerate(w)))
        for v in (off,off^w[0]): yield span(diag+[v])
def canonical(n):
    for a in product(range(2),repeat=n-1):
        for c in product(*[range(1+x*y) for x,y in zip(a,a[1:])]):
            def act(v):
                for l in range(2):
                    for i in range(l,n-1,2):
                        if a[i]:
                            v^=((v>>i)&1)<<(n+i+1)
                            v^=((v>>(i+1))&1)<<(n+i)
                    if not l:
                        for i,b in enumerate(c,1):
                            if b and ((v^(v>>n))>>i)&1:v^=letters(i,n)[2]
                return v
            w=Fr(9**sum(a),10**(n-1))*Fr(2**sum(c),3**sum(x*y for x,y in zip(a,a[1:])))
            yield act,c,w
def brick():
    for n,target in zip(range(3,8),['0','0','.2592','.5832','.677808']):
        cats=set(ghz(n))
        total=fail=count=0
        for act,c,w in canonical(n):
            count+=1
            total+=w
            cache={v:act(v) for v in set().union(*cats)}
            ok=any(span(cache[v] for v in g) in cats for g in cats)
            assert ok==(n<=4 or not any(x*y for x,y in zip(c,c[1:])) or c==(1,1,1)),(n,c)
            if not ok: fail+=w
        print('brick',n,count,fail,float(fail),flush=True)
        assert total==1 and fail==Fr(target)
    # Double cosets by all independent input/output S3 actions on axes
    def localmaps():
        for a,b in product(permutations(letters(0,2)),permutations(letters(1,2))):
            yield [x^y for y in (0,*b) for x in (0,*a)]
    ids=[x^y for y in (0,*letters(1,2)) for x in (0,*letters(0,2))]
    maps=[dict(zip(ids,z)) for z in localmaps()]
    union=set()
    for cz,sw in product(range(2),repeat=2):
        def gate(v):
            if cz:v^=((v&1)<<3)^((v&2)<<1)
            return (((v&5)<<1)|((v&10)>>1)) if sw else v
        coset={tuple(f[gate(g[1<<i])] for i in range(4)) for f,g in product(maps,repeat=2)}
        assert not (coset&union) and len(coset)==(324 if cz else 36)
        union.update(coset)
    assert len(union)==720
    print('720 actions partitioned')
def wall(n):
    def pull(v):
        y=0
        for j in range(n):
            if (v>>j)&1:y^=(1<<n)-(1<<j)
            if (v>>(n+j))&1:y^=(1<<n)*(1<<j | ((1<<j)>>1))
        return y
    # One input word at a time. Search all compatible output extensions.
    best=n-1
    for a in letters(0,n):
        for ws in product(*[(0,*letters(j,n)) for j in range(1,n)]):
            g=[a^v for v in ws if v]
            if len(g)+n-1<=best: continue
            for b in map(pull,letters(0,n)):
                cand=[[b^pull(v) for v in letters(j,n) if all(not sym(b^pull(v),u,n) for u in g)] for j in range(1,n)]
                cand=sorted(filter(bool,cand),key=len)
                def visit(z,k):
                    nonlocal best
                    if len(z)+len(cand)-k<=best:return
                    base=span(z)
                    if any(span((*base,h))==base for h in (a,b)):return
                    if k==len(cand):
                        best=len(z)
                        return
                    for h in cand[k]:visit(z+[h],k+1)
                    visit(z,k+1)
                visit(g,0)
    print('wall',n,best,flush=True)
    assert best==(2*n-2 if n<=4 else 3*(n-1)//2+1)

def uniform(n):
    # Build a uniform symplectic basis by changing one pair at a time.
    # For <a,b>=0 go via a mutual partner. Partners of the first
    # chosen vector are connected using only transvections fixing it.
    seq=[]
    def move(a,b,pivot=0):
        if a==b:return
        if sym(a,b,n):seq.append(a^b);return
        if pivot:
            c=a^pivot
        else:
            while True:
                c=sample()
                if sym(c,a,n)*sym(c,b,n):break
        seq.extend([a^c,b^c])
    def push(v,back=False):
        for h in (reversed(seq) if back else seq):
            if sym(h,v,n):v^=h
        return v
    for i in range(n):
        bits=[1<<j for j in [*range(i,n),*range(n+i,2*n)]]
        def sample():return push(sum(x for x,y in zip(bits,rng.integers(2,size=len(bits))) if y))
        a=0
        while not a:a=sample()
        b=0
        while not sym(a,b,n):b=sample()
        move(push(bits[0]),a)
        move(push(1<<(n+i)),b,a)
        assert push(bits[0])==a and push(1<<(n+i))==b
    # transvection between a and b via arbitrary c would change prior pairs:
    # the c used must lie in the unused complement.
    return seq,push

def dense(n):
    seq,push=uniform(n)
    D=1<<n
    def ops(v):
        return [[I,X,Z,Y][((v>>j)&1)+2*((v>>(n+j))&1)] for j in range(n)]
    def mat(v):return kron(ops(v))
    U=np.eye(D,dtype=complex)
    for h in seq:U=(U+1j*mat(h)@U)/np.sqrt(2)
    for v in [1,1<<n,2,1<<(n+1)]:
        assert abs(abs(np.trace(mat(push(v))@U@mat(v)@U.conj().T))/D-1)<1e-10
    vs=sum([list(letters(i,n)) for i in range(1,n)],[])
    S=np.array([[1-2*sym(v,push(w,True),n) for w in vs] for v in vs])
    for _ in range(3):
        a,b=rand(2,len(vs))
        def sm(z):return sum(x*mat(v) for x,v in zip(z,vs))
        assert norm(sm(a)@U.conj().T@sm(b)@U,2)<=norm(S,2)*norm(a)*norm(b)+1e-9
    return norm(S,2)

def branch(n):
    # Evolve vectors via signed permutations, never construct a dense U.
    seq,push=uniform(n)
    D=1<<n
    ids=np.arange(D)
    def run(v,w):
        return (1j**((v&(v>>n)).bit_count()))*(1-2*(np.bitwise_count(ids&(v>>n))%2).astype(int))*w
    def apply(v,w):
        return run(v,w)[ids^(v%(1<<n))]
    def evo(w,back):
        for v in (reversed(seq) if back else seq):
            w=(w+(-1j if back else 1j)*apply(v,w))/np.sqrt(2)
        return w
    b=1<<n
    bv=push(b,True)
    a=bv&letters(0,n)[2] or b
    av=push(a)
    if av in letters(0,n) or bv in letters(0,n):return None
    def make(ax,other,op,back):
        axes=[ax]+[other&letters(i,n)[2] or 1<<i for i in range(1,n)]
        parity=next(i for i in range(1,n) if other&letters(i,n)[2])
        def vec(i,bit):
            return np.linalg.eigh([X,Z,Y][letters(i,n).index(axes[i])])[1][:,1-bit]
        strings=[]
        for bit in (0,1):
            for flip in (0,1):
                w=kron([vec(i,bit^(flip and i==parity)) for i in reversed(range(n))])
                out=evo(w,back)
                if norm(apply(op,out)-out)<1e-9:
                    strings.append((w,out))
                    break
            else:raise AssertionError
        return np.array(strings),axes,parity
    x,ax,i=make(a,bv,b,False)
    y,ay,j=make(b,av,a,True)
    def mix(z,p):
        d=-min(p,(1-p)/2)
        return np.sqrt((p+d)/2)*z[0]+np.sqrt((p-d)/2)*z[1]
    err=[]
    for p in [.2,.5,.8]:
        xx,yy=mix(x,p),mix(y,1-p)
        for v,w,axes,skip,t in [(xx[0],yy[1],ax,i,p),(yy[0],xx[1],ay,j,1-p)]:
            for coherent in (0,1):
                def expect(op):
                    def e(z):return np.vdot(z,apply(op,z)).real
                    return e(v+w)/norm(v+w)**2 if coherent else e(v)+e(w)
                a0=expect(axes[0])
                for l in range(1,n):
                    if l==skip:continue
                    e=expect(axes[l])
                    c=expect(axes[0]^axes[l])
                    z=np.array([[1+s*a0+r*e+r*s*c for r in [1,-1]] for s in [1,-1]])/4
                    err.append(abs(MI(z)-G(t)))
    return np.mean(err)
if __name__=='__main__':
    for n in range(3,8):wall(n)
    brick()
    for n in range(3,7):
        print('Eq4, n, mean sign norm',n,np.mean([dense(n) for _ in range(12)]),flush=True)
    for n in [6,9,12]:
        err=[v for _ in range(10) if (v:=branch(n)) is not None]
        print('G mean absolute error',n,len(err),np.mean(err),flush=True)
        if n==12:assert np.mean(err)<.05
