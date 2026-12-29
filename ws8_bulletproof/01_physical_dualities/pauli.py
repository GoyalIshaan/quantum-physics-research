"""Exact Pauli upper check. Bits j and n+j are X and Z masks."""
from itertools import product
assert __debug__
def check(n):
    m=n-1
    K=3*m//2+1 if n>=5 else 2*m
    def letters(j,out):
        x,z=1<<j,1<<(n+j)
        if out:
            x=(1<<n)-(1<<j)
            if j:z|=z>>1
        return x,z,x^z
    def bit(p,q):
        return (((p>>n)&q)^((q>>n)&p)).bit_count()%2
    def possible(rows,a,b):
        span={0}
        for p in rows:span|={p^q for q in span}
        return a not in span and b not in span
    def extend(rows,a,b,choices,need):
        if len(choices)<need or not possible(rows,a,b):return False
        if need==0:return True
        return any(extend(rows+[p],a,b,choices[i+1:],need-1)
                   for i,opts in enumerate(choices) for p in opts)
    if K==2*m:return
    count=0
    qlist=[(b,[[b^p for p in letters(j,True)] for j in range(1,n)]) for b in letters(0,True)]
    for a in letters(0,False):
        for w in product(*[(0,)+letters(j,False) for j in range(1,n)]):
            rows=[a^p for p in w if p]
            need=K+1-len(rows)
            if need>m:continue
            count+=1
            # A bit per input row. Equal syndromes give commuting pair checks.
            def synd(p):return sum(bit(r,p)<<i for i,r in enumerate(rows))
            codes=[[synd(p) for p in letters(j,True)] for j in range(n)]
            for t,(b,Q) in enumerate(qlist):
                code=codes[0][t]
                if sum(code in c for c in codes[1:])<need:continue
                opts=[[p for p,c in zip(ps,cs) if c==code] for ps,cs in zip(Q,codes[1:])]
                assert not extend(rows,a,b,[o for o in opts if o],need)
    print(n,K,count,'input lists, no violation')
if __name__=='__main__':
    for n in range(3,10):check(n)
