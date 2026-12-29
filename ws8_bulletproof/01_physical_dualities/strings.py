"""String conventions, cat columns and arbitrary sender probes."""
from core import *
from search import verify,best
from itertools import product
assert __debug__
def code_check(n):
    # Each neighboring edge k acts on original local factors at its own cut.
    # Check the necessary product condition and branch distinguishability exactly.
    feasible=[]
    for word in product('ZTX',repeat=n):
        if any(a!='Z' and b!='X' for a,b in zip(word,word[1:])):continue
        if any(a==b and a in 'ZX' for a,b in zip(word,word[1:])):continue
        feasible.append(word)
    assert bool(feasible)==(n<=3)
    if n<=3:
        for a in (0,1):
            w=['Z','ZX','ZYX'][n-1]
            v=ghz(w)+(-1)**a*ghz(w,-1)
            b=wall(n)@unit(v)
            assert abs(abs(np.vdot(unit(v),b))-1)<1e-11
def run(n):
    rng=np.random.default_rng(20139+n)
    data={}
    for step in (1,2):
        U=wall(n,step)
        grid=np.zeros((n,n))
        for s in range(n):
            for t in range(n):
                runs=[fit(U,s,t,rng,steps=110) for _ in range(2)]
                r=best(runs)
                verify(U,s,t,r)
                grid[s,t]=r[0]
                if r[0]>=grid.max():
                    data['v%d'%step]=r[1];data['u%d'%step]=r[2];data['pair%d'%step]=[s,t]
        data['grid%d'%step]=grid
        print('n,step, best sampled, pair',n,step,grid.max(),data['pair%d'%step],flush=True)
    np.savez('strings%d.npz'%n,**data)
if __name__=='__main__':
    import sys
    n=int(sys.argv[1]);assert 3<=n<=7
    for k in range(1,10):code_check(k)
    run(n)
