"""Recheck saved witnesses, optimize genuine mixtures, polish pure candidates and summarize."""
assert __debug__
import sys
if sys.flags.optimize: raise RuntimeError('assertions required')
from haar import *
from pathlib import Path

def tangent(x,g):
    return g-x*np.vdot(x,g).real
def ortho(z,m,grad=None):
    X,v=unpack(z,m)
    a,b=X.T
    x=unit(a)
    r=b-x*np.vdot(x,b)
    y=unit(r)
    if grad is None:
        return pack(np.column_stack([np.sqrt(.9)*x,np.sqrt(.1)*y]),v)
    g,h=unpack(grad,m)
    gx,gy=(g*np.sqrt([.9,.1])).T
    gr=tangent(y,gy)/np.linalg.norm(r)
    gb=gr-x*np.vdot(x,gr)
    ga=tangent(x,gx-gr*np.vdot(b,x)-b*np.vdot(gr,x))/np.linalg.norm(a)
    return pack(np.column_stack([ga,gb]),h)
class Fixed(Problem):
    def evaluate(self,z,w,temperature=0):
        f,g,c=super().evaluate(ortho(z,self.m),w,temperature)
        return f,ortho(z,self.m,g),c

def weights(key):
    if key=='sym': return np.ones(2)
    if key.startswith('ray'):
        w=np.ones(2);w[int(key[-2])]=[.6,.25][int(key[-1])-1]
        return w
    deg=int(key[1:])
    return np.array([np.cos(np.deg2rad(deg)),np.sin(np.deg2rad(deg))])
def evaluate_key(key,s):
    w=weights(key)
    return w@s if key.startswith('w') else min(w*s)

def improve(n,i,raw):
    rng=np.random.default_rng([662,n,i])
    m=n-1
    d=2**n
    data=dict(np.load(f'haar_{n}_{i}.npz'))
    U=data.pop('U')
    prob=Problem(U,n)
    fixed=Fixed(U,n)
    for key,z in data.items():
        assert np.max(abs(independent(U,n,z)-raw[n,i,key]))<1e-9
    start=pack(unit(normal(rng,(d,2))),normalize(rng.normal(size=(2,m,3))))
    w=np.array([.95,1.])
    dz=unit(rng.normal(size=start.shape))
    fd=(fixed.evaluate(start+dz*1e-6,w,.02)[0]-fixed.evaluate(start-dz*1e-6,w,.02)[0])/2e-6
    assert abs(fd-fixed.evaluate(start,w,.02)[1]@dz)<1e-7
    def pure(z):
        x,v=unpack(z,m)
        return pack(np.linalg.svd(x,full_matrices=False)[0][:,:1].copy(),v)
    def seed(z):
        x,v=unpack(z,m)
        return pack(unit(np.c_[x,unit(normal(rng,(d,1)))]),v)
    for name in list(data):
        if not name.startswith('mix'):continue
        key=name[4:]
        w=weights(key)
        temps=[0] if key.startswith('w') else [.001,1e-5,1e-7]
        zp=pure(data[name])
        z,_=prob.solve(zp,w,temps,85)
        data['polish_'+key]=z
        prior=data['pure_'+key]
        best=max([prior,z],key=lambda v:evaluate_key(key,prob.evaluate(v,w)[2]))
        starts=[seed(best)]
        if key=='sym': starts.extend([seed(best),start])
        choices=[fixed.solve(t,w,temps,110) for t in starts]
        zz,_=max(choices,key=lambda t:evaluate_key(key,t[1]))
        data['fixed_'+key]=ortho(zz,m)
    out={}
    rows=[]
    for name,z in data.items():
        kind,key=name.split('_')
        # Give both sender optimizations positive weight, including at endpoints.
        x,v=unpack(z,m)
        w=np.ones(2)
        def loss(a):
            val,g,_=prob.evaluate(pack(x,a),w)
            return val,g[-6*m:]
        az=minimize(loss,v.ravel(),jac=True,method='L-BFGS-B',options=dict(maxiter=90,ftol=1e-13,gtol=1e-8))
        zz=pack(x,normalize(az.x.reshape(v.shape)))
        s=independent(U,n,zz)
        assert np.max(abs(s-prob.evaluate(zz,w)[2]))<1e-9
        pur=np.linalg.norm(x.conj().T@x)**2
        if kind=='fixed': assert abs(pur-.82)<1e-9
        if kind in ('pure','polish'): assert abs(pur-1)<1e-9
        out[name]=zz
        rows.append([n,i,name,*s,pur])
    np.savez_compressed(f'polished_{n}_{i}.npz',**out)
    return rows

def summarize():
    with open('refined.csv') as f:
        rec=list(csv.DictReader(f))
    assert len(rec)==960
    with open('map.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['n','draw','domain','target','witness','c1','c2','purity','value'])
        for n in range(3,8):
            for domain,kinds in [('pure',['pure','polish']),('mixed90',['fixed']),('rank_le_2',['pure','polish','mix','fixed'])]:
                for key in ['sym','ray01','ray02','ray11','ray12']+['w%d'%j for j in range(0,91,15)]:
                    values=[]
                    for i in range(4):
                        pool=[r for r in rec if int(r['n'])==n and int(r['draw'])==i and r['search'].split('_')[0] in kinds]
                        def objective(r):
                            return evaluate_key(key,np.array([float(r['c1']),float(r['c2'])]))
                        best=max(pool,key=objective)
                        values.append(objective(best))
                        w.writerow([n,i,domain,key,best['search'],best['c1'],best['c2'],best['purity'],values[-1]])
                    if key=='sym': print(n,domain,np.mean(values),np.std(values,ddof=1),flush=True)
if __name__=='__main__':
    with open('haar.csv') as f:
        raw={(int(r['n']),int(r['draw']),r['search']):np.array([float(r['c1']),float(r['c2'])]) for r in csv.DictReader(f)}
    with open('refined.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['n','draw','search','c1','c2','purity'])
        for n in range(3,8):
            for i in range(4):
                w.writerows(improve(n,i,raw));f.flush()
            print('verified',n,flush=True)
    summarize()
