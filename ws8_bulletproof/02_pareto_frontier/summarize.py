"""Independent saved-witness replay and data plots, with no optimization."""
assert __debug__
import sys
if sys.flags.optimize: raise RuntimeError("assertions required")
from refine import evaluate_key
from haar import independent,unpack,np,csv
from verify import F,G
from collections import Counter
def read(name):
    with open(name+'.csv') as f: return list(csv.DictReader(f))
def check():
    data=read('map')
    allrows=read('refined')
    assert len(data)==720 and len(allrows)==960
    for n in range(3,8):
        for i in range(4):
            U=np.load(f'haar_{n}_{i}.npz')['U']
            assert np.linalg.norm(U.conj().T@U-np.eye(2**n))<1e-10
            files=np.load(f'polished_{n}_{i}.npz')
            pool={r['search']:r for r in allrows if int(r['draw'])==i and int(r['n'])==n}
            assert len(pool)==48
            for name,r in pool.items():
                z=files[name]
                s=independent(U,n,z)
                X,_=unpack(z,n-1)
                pur=np.linalg.norm(X.conj().T@X)**2
                assert abs(pur-float(r['purity']))<1e-10
                assert np.max(abs(s-[float(r['c1']),float(r['c2'])]))<1e-10
            for item in data:
                if int(item['n'])!=n or int(item['draw'])!=i: continue
                k=item['target'];dom=item['domain']
                def valid(name):
                    return dom=='rank_le_2' or (dom=='pure' and name.startswith(('polish','pure'))) or (dom=='mixed90' and name.startswith('fixed'))
                assert valid(item['witness'])
                assert all(item[key]==pool[item['witness']][key] for key in ['c1','c2','purity'])
                val=max(evaluate_key(k,np.array([float(r['c1']),float(r['c2'])])) for name,r in pool.items() if valid(name))
                assert abs(float(item['value'])-val)<1e-12
        print('n',n)
        for dom in ['pure','mixed90','rank_le_2']:
            def series(key):
                return np.array([float(a['value']) for a in data if a['target']==key and a['domain']==dom and int(a['n'])==n])
            print(dom,'sym mean / SD',series('sym').mean(),series('sym').std(ddof=1),'support',np.round([series('w%d'%k).mean() for k in range(0,91,15)],5))
    for n in range(4,9):
        counts=Counter(int(r['max_simultaneous']) for r in read('checks') if int(r['n'])==n)
        assert sum(counts.values())==32 and min(counts)>=n//2
        print('checks',n,counts)
    for n in range(4,15,2):
        a=np.array([[float(r[k]) for k in ('c1_Z','c2_Z','worst_pair_trace_distance')] for r in read('ghz') if int(r['n'])==n and r['p']=='0.5'])
        print('GHZ',n,a[::2,:2].mean(),a[1::2,:2].mean(),a[:,2].max())
    return data
def plot(data):
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="498" viewBox="0 0 1040 498"><rect width="100%" height="100%" fill="white"/><g font-family="Arial, sans-serif" fill="#16283a">']
    teal='#03736e';blue='#2555ac';red='#ad4822';gray='#718097'
    def label(x,y,s,size=14,color='#16283a',align='middle'):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{align}" fill="{color}">{s}</text>')
    def line(X,Y,c,width=2,dash=''):
        pts=' '.join(f'{x:.3f},{y:.3f}' for x,y in zip(X,Y))
        svg.append(f'<polyline points="{pts}" stroke="{c}" stroke-width="{width}" stroke-dasharray="{dash or "none"}" fill="none"/>')
    def dot(x,y,c,r=4):
        svg.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}"/>')
    def Y(t):return 398-322*t
    for org,title in [(62,'Limiting Holevo frontiers'),(572,'Haar symmetric search · 4 draws per size')]:
        label(org,30,title,19,align='start')
        for j in range(5):
            y=Y(j/4)
            line([org,org+400],[y,y],'#dee5eb',1)
            label(org-9,y+5,f'{j/4:g}',13,gray,'end')
            label(org+100*j,421,str(j+3) if org==572 else f'{j/4:g}',13,gray)
    t=np.linspace(0,1,601)
    line(62+400*t,Y(1-t),gray,1.5,'5 5')
    for g,c,name,col in [(F,teal,'Haar',62),(G,blue,'Clifford',174)]:
        line(62+400*g(t),Y(g(1-t)),c,3)
        dot(62+400*g(.5),Y(g(.5)),c,5)
        label(col,56,name,15,c,'start')
    label(293,56,'Sum = 1',15,gray,'start')
    label(262,454,'Frame 1 score',15)
    label(63,480,'Vertical axis shows the frame 2 score.',13,gray,'start')
    for v,c,name in [(F(.5),teal,'Haar limit   0.1887'),(.5,gray,'0.5')]:
        line([572,972],[Y(v)]*2,c,1.6,'6 4');label(575,Y(v)-8,name,14,c,'start')
    for dom,c,name,col in [('pure',teal,'Pure',572),('mixed90',red,'90/10 mixed',690)]:
        label(col,56,name,15,c,'start')
        avg=[]
        for n in range(3,8):
            a=np.array([float(r['value']) for r in data if r['domain']==dom and int(r['n'])==n and r['target']=='sym'])
            x=572+100*(n-3)
            avg.append(a.mean())
            line([x]*2,Y(np.array([min(a),max(a)])),c,2)
            dot(x,Y(a.mean()),c)
        line(np.arange(5)*100+572,Y(np.array(avg)),c,2.5)
    label(772,454,'Qubits',15)
    label(572,480,'Dots show means. Bars show observed ranges.',13,gray,'start')
    with open('frontiers.svg','w') as out:out.write('\n'.join(svg+['</g></svg>']))
if __name__=='__main__':plot(check())
