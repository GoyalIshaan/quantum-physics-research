"""Cross-seed the fixed QFT pair and every possible pair with the best rays."""
from core import *
from search import best,verify
assert __debug__
def run(n):
    rng=np.random.default_rng(n+4848)
    d=np.load('search%d.npz'%n)
    U=fourier(2**n)
    out={}
    seeds=[d[k+'_v'] for k in ('q00','qbest','c00','cbest')]
    for k in ('q00','qbest','c00','cbest'):
        pair=d[k+'_pair']
        out[k]=(verify_score(U,*pair,d[k+'_v'],d[k+'_u']),*pair)
    def test(s,t,ind,com):
        for tag,r in [('q',ind),('c',com)]:
            verify(U,s,t,r)
            for name in [tag+'best']+([tag+'00'] if not s+t else []):
                if r[0]>out[name][0][0]:out[name]=(r,s,t)
    for i in range(32):
        com=fit(U,0,0,rng,True)
        ind=fit(U,0,0,rng,start=(com[1],np.repeat(com[2],n-1,1)))
        test(0,0,ind,com)
    seeds+=[out['q00'][0][1]]
    for v in seeds:
        for s in range(n):
            for t in range(n):
                u=[]
                for w,j in [(v,s),(U@v,t)]:
                    a=w[index(n,j)]
                    T=((a@a.conj().transpose(0,2,1)).reshape(-1,16)@PP.conj().T).real.reshape(-1,4,4)[:,1:,1:]
                    u.append(np.linalg.eigh(np.einsum('ijk,ilk->jl',T,T))[1][:,-1])
                axes=np.array(u)[:,None,:]
                start=verify_score(U,s,t,v,axes)
                if start[0]<out['qbest'][0][0]-.06 and s+t:continue
                com=fit(U,s,t,rng,True,start=(v,axes))
                ind=fit(U,s,t,rng,start=(com[1],np.repeat(com[2],n-1,1)))
                test(s,t,ind,com)
    data={}
    for tag,((value,v,u),s,t) in out.items():
        print(n,tag,s,t,'%.10f'%value,flush=True)
        data[tag+'_v']=v;data[tag+'_u']=u;data[tag+'_pair']=[s,t]
    np.savez('refined%d.npz'%n,**data)
def verify_score(U,s,t,v,u):
    m=len(U).bit_length()-2
    return sum(frame(w,index(m+1,j),np.broadcast_to(a,(m,3)))[0].mean() for w,j,a in zip([v,U@v],[s,t],u)),v,u
if __name__=='__main__':
    import sys
    n=int(sys.argv[1]);assert 3<=n<=7
    run(n)
