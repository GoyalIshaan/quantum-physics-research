"""Joint optimization. Run python3 -B search.py N, N=3,...,7."""
from core import *
import sys
assert __debug__
def check(v,u,s):
    n=len(v).bit_length()-1
    assert abs(np.linalg.norm(v)-1)<1e-10
    def S(A):
        p=np.maximum(0,np.linalg.eigvalsh(A))
        return -xlogy(p,p).sum()/np.log(2)
    vals=[]
    for a,w in zip(np.broadcast_to(u,(n-1,3)),v[index(n,s)]):
        assert abs(np.linalg.norm(a)-1)<1e-10
        Q=np.linalg.eigh(np.einsum('k,kij->ij',a,P[1:]))[1]
        b,c=Q.conj().T@w.reshape(2,-1)
        b,c=[x.reshape(2,-1)@x.reshape(2,-1).conj().T for x in (b,c)]
        vals.append(S(b+c)-S(b)-S(c)+S(np.diag([b.trace(),c.trace()])))
    vals=np.array(vals)
    assert np.allclose(vals,frame(v,index(n,s),np.broadcast_to(u,(n-1,3)))[0],atol=2e-10,rtol=0)
    return vals
def verify(U,s,t,out):
    value,v,u=out
    a,b=check(v,u[0],s),check(U@v,u[1],t)
    assert abs(value-a.mean()-b.mean())<1e-9
    return a,b
def best(runs):
    return max(runs,key=lambda z:z[0])
def run(n):
    rng=np.random.default_rng(45372+n)
    data={}
    def save(label,U,s,t,out):
        a,b=verify(U,s,t,out)
        print(label,s,t,'%.10f %.10f %.10f'%(a.mean(),b.mean(),out[0]),flush=True)
        data[label+'_v']=out[1];data[label+'_u']=out[2];data[label+'_pair']=[s,t]
    U=fourier(2**n)
    grid=np.zeros((n,n))
    # All ordered pairs, including the bit reversal inherent in the integer QFT.
    for s in range(n):
        for t in range(n):
            runs=[fit(U,s,t,rng,steps=125) for _ in range(3 if s+t else 12)]
            com=best(fit(U,s,t,rng,True,steps=125) for _ in range(2 if s+t else 6))
            v,a=com[1:]
            runs.append(fit(U,s,t,rng,start=(v,np.repeat(a,n-1,axis=1))))
            ind=best(runs)
            com=best([com,fit(U,s,t,rng,True,start=(ind[1],ind[2][:,:1].copy()))])
            if com[0]>ind[0]:ind=(com[0],com[1],np.repeat(com[2],n-1,axis=1))
            for tag,out in [('q',ind),('c',com)]:
                verify(U,s,t,out)
                if not s+t:save(tag+'00',U,s,t,out)
                if tag not in data or out[0]>data[tag][0]:data[tag]=(out[0],s,t,out)
            grid[s,t]=ind[0]
    for tag in ['q','c']:
        _,s,t,out=data.pop(tag)
        save(tag+'best',U,s,t,out)
    print(grid.round(6))
    data['grid']=grid
    for name,U in [('wall',wall(n)),('FT',fock(mode(n)))]:
        for common in [True,False]:
            runs=[fit(U,0,0,rng,common) for _ in range(8)]
            print('dense best',best(runs)[0])
            v=ghz(*wallword(n)) if name=='wall' else ghz('Z'*n)
            a=unit(rng.normal(size=(2,1 if common else n-1,3)))
            runs.append(fit(U,0,0,rng,common,(unit(v+.002*unit(rng.normal(size=len(U))+1j*rng.normal(size=len(U)))),a)))
            save(name+str(int(common)),U,0,0,best(runs))
    np.savez('search%d.npz'%n,**data)
if __name__=='__main__':
    n=int(sys.argv[1]);assert 3<=n<=7
    run(n)
