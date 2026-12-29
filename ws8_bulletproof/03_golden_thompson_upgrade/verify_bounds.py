#!/usr/bin/env python3
"""Finite-size certificates. Run with python3 -B verify_bounds.py."""
import math
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.optimize import minimize
from mpmath import mp, iv

if not __debug__:
    raise RuntimeError("Remove -O and PYTHONOPTIMIZE")
assert __debug__
mp.dps = 120
iv.dps = 160
sizes = (20, 30, 50, 100, 200)
families = ('ambient', 'product', 'score', 'povm')


def terms(n, kind, v, f=math):
    """Return B, 2mE, and their gradients in log coordinates."""
    log, exp = f.log, f.exp
    L, h = exp(v[0]), exp(v[1])
    a = 2*(n-1)
    w = exp(-L)
    loss = log(1+w)
    lp = -L*w/(1+w)
    if kind == 'ambient':
        z = L/h
        b = 16*log(1+z)
        u = 16*z/(1+z)
        db, de = [u, -u], [lp, h]
        loss += h
    elif kind == 'product':
        z = 8*L/(3*h)
        b = log(32)+2*log(L/h)+6*log(1+z)
        u = 2+6*z/(1+z)
        db, de = [u, -u], [lp, h]
        loss += h
    elif kind == 'score':
        r = exp(v[2])
        z = L/h
        b = log(8)-2*v[2]+6*log(1+z)
        u = 6*z/(1+z)
        g = exp(2*h-L)
        t = L*r*r/4
        loss = log(1+g)+h*h/2+t
        db = [u, -u, -2]
        de = [-L*g/(1+g)+t, 2*h*g/(1+g)+h*h, 2*t]
    else:
        assert kind == 'povm'
        z = 4*L/h
        b = log(32)+15*log(1+z)
        u = 15*z/(1+z)
        t = h*h/(4*L)
        loss += t
        db, de = [u, -u], [lp-t, 2*t]
    return (100*log(2)+2*log(n)+a*b, a*loss,
            [a*x for x in db], [a*x for x in de])


def T(n, B, f=math):
    d = 2**n-1
    return 1-d*math.expm1(-B/d) if f is math else 1+d*(1-f.exp(-B/d))


def objective(x, n, kind, alpha=None):
    B, loss, db, de = terms(n, kind, x)
    t = T(n, B)
    slope = math.exp(-B/(2**n-1))/t if alpha is None else alpha
    return (loss+(math.log(t) if alpha is None else alpha*B),
            np.array(de)+slope*np.array(db))


def optimize(n, kind, params):
    bounds = [(math.log(3), math.log(40))]+[(-20., math.log(.5))]*(2 if kind=='score' else 1)
    init = [2.5]+[-4.]*(len(bounds)-1)
    def solve(alpha, x):
        ans = minimize(objective, x, args=(n, kind, alpha), method='L-BFGS-B',
                       jac=True, bounds=bounds, options={'ftol':1e-15, 'gtol':1e-12})
        assert np.isfinite(ans.fun)
        return ans.x
    x = solve(None, init)
    xx = [iv.log(iv.mpf(i)) for i in params]
    B0, E0, _, _ = terms(n, kind, xx, iv)
    upper = iv.log(T(n, B0, iv))+E0
    lo, hi = [iv.log(3)]+[iv.mpf(-20)]*(len(x)-1), [iv.log(40)]+[iv.log(.5)]*(len(x)-1)
    assert all(l < v < u for l,v,u in zip(lo,xx,hi))
    # Certify global suboptimality in bits by subdividing the scalar B only.
    cap = terms(n, kind, [hi[0]]+lo[1:], iv)[0]
    stack = [(64, math.ceil(float(cap.b))+1)]
    assert cap < stack[0][1] and 100*iv.log(2)>64
    steps = 0
    while stack:
        left, right = stack.pop()
        steps += 1
        assert steps < 2000
        a,b = iv.mpf(left),iv.mpf(right)
        fa,fb = iv.log(T(n,a,iv)),iv.log(T(n,b,iv))
        if fa > upper:
            continue
        slope = (fb-fa)/(b-a)
        assert slope > 0
        # Take tangent points strictly within the proven convexity domain.
        y = np.clip(solve(float(slope.mid), x),
                    np.array(bounds)[:,0]+1e-10, np.array(bounds)[:,1]-1e-10)
        assert all(l < iv.mpf(t) < u for l,t,u in zip(lo,y,hi))
        B, E, db, de = terms(n, kind, list(map(iv.mpf, y)), iv)
        low = E+fa+slope*(B-a)
        for i in range(len(y)):
            grad = de[i]+slope*db[i]
            low += grad*(iv.mpf([lo[i].a,hi[i].b])-iv.mpf(y[i]))
        if low > upper-iv.mpf('0.000001')*(n-1)*iv.log(2):
            continue
        mid = (left+right)/2
        assert left < mid < right
        stack.extend([(left,mid),(mid,right)])
    return params, 1+(iv.log(2)+upper)/((n-1)*iv.log(2)), steps


# The rounded witnesses below are kept fixed across optimizer/library versions.
witnesses = [
("7.75192195 .00333124","7.94922846 .00280457","7.55783211 .06117984 .01841876","8.05518290 .28699604"),
("8.30391818 .00205508","8.48249883 .00175603","8.05501451 .04878257 .01417719","8.57900818 .23524386"),
("8.98068011 .00112978","9.14023573 .00098030","8.68059892 .03668090 .01023736","9.22715034 .18298943"),
("9.86977072 .00051038","10.01040454 .00044975","9.52339124 .02496641 .00663462","10.08726716 .13012846"),
("10.73457953 .00023378","10.86114418 .00020842","10.35793831 .01704012 .00433493","10.93031936 .09250609")]
L2 = iv.log(2)


def ceilint(x):
    k = int(mp.ceil(mp.mpf(x.b)))
    assert k-1 < x and x <= k
    return k


def up(x):
    k = ceilint(x*10**6)
    return f'{k//10**6}.{k%10**6:06d}'


def check_design(n, B, loss):
    D = iv.mpf(2**n)
    H = B+iv.log(B)+4
    s = H/D
    assert 64 < B and 2*B < D and H < 1.15*B
    assert (iv.log(B)+2)*(iv.log(B)+4) < B
    @lru_cache(maxsize=None)
    def lm(k):
        # Independent enclosure by the first two/three terms of log(1+i/D).
        # All fixed table orders satisfy 0 <= i/D < 1.
        assert k < D
        a = k*(k-1)//2
        b = k*(k-1)*(2*k-1)//6
        base = iv.log(iv.mpf(math.factorial(k)))-k*iv.log(D)-a/D+b/(2*D**2)
        bound = base-iv.mpf([0,1])*a*a/(3*D**3)
        gamma = iv.loggamma(k+1)+iv.loggamma(D)-iv.loggamma(D+k)
        assert bound.a <= gamma.b and gamma.a <= bound.b
        return bound
    def slack(k):
        return k*iv.log(s)-B-lm(k)
    def first(target):
        l,r = 0,ceilint(B)
        assert slack(r)>target and (r+1)/(D+r)<s
        while r-l>1:
            j = (l+r)//2
            if slack(j)>target:
                r=j
            else:
                l=j
        assert slack(l)<target<slack(r) and r>B/4
        return r
    k,half = first(0),first(L2)
    assert k<=half
    g = slack(k)
    lnmax = k*iv.log(s)-B+iv.log(1-iv.exp(-g))
    bits = ceilint(-lnmax/L2)
    assert iv.exp(lm(k))+iv.exp(-bits*L2) < iv.exp(k*iv.log(s)-B)
    assert iv.exp(lm(k))+iv.exp(-(bits-1)*L2) > iv.exp(k*iv.log(s)-B)
    assert slack(half)>L2 and half*iv.log(s)-B-L2 > -(1+n*half)*L2-B
    ell = min(n,ceilint(2.5*iv.log(4*half)/L2))
    denom = 4*n*ell**2*(5*iv.exp(1))**ell
    gates = ceilint(denom*(B+L2-half*iv.log(s)))
    assert gates/denom > B+L2-half*iv.log(s)
    assert (1-1/denom)**gates < iv.exp(half*iv.log(s)-B-L2)
    assert (5*iv.exp(1))**ell < (5*iv.exp(1))*(4*half)**10
    return [str(k), str(bits), str(half), up(1+(L2+iv.log(H)+loss)/((n-1)*L2))]


def table(n, row):
    m,D = n-1,iv.mpf(2**n)
    old_fail = (2*iv.log(n)+32*m*iv.log(1+2*n*iv.log(2*n))+2*n*L2-4*n*n*(1-1/D))/L2
    old = 1+(iv.log(8*n*n)+2-2*m*iv.log(1-1/iv.mpf(n)))/(m*L2)
    assert (old_fail < -100) == (n>=50)
    data = [str(n),str(ceilint(old_fail)),up(old) if n>=50 else '—']
    results, design, extra = [],[],[]
    for kind,p in zip(families,row):
        params=p.split()
        B,loss,_,_=terms(n,kind,[iv.log(iv.mpf(i)) for i in params],iv)
        t = T(n,B,iv)
        s = t/D
        a = (t-1)/(D-1)
        assert 0<a<s<1 and t < 1+B
        direct = 1-iv.exp(-(B+2*iv.log(D))/(D-1))
        assert s < direct and abs(D**2*(1-direct)**(D-1)*iv.exp(B)-1)<1e-24
        assert abs((D-1)*iv.log(1-a)+B)<1e-25
        assert abs((1-a)**D/(D*(s-a))*iv.exp(B)-1)<1e-24
        c = 1+(L2+iv.log(t)+loss)/(m*L2)
        assert c < old and 1 < c < 2
        # Deterministic trace certificate including both net errors.
        assert abs(iv.exp(m*(c-1)*L2-loss)/2**m/(4*s)-1) < 1e-24
        optimize(n,kind,params)
        results.append(up(c))
        if kind in ['score','povm']:
            design += check_design(n,B,loss)
            extra += [str(ceilint(t)),up(1+(iv.log(8*n*n)+loss)/(m*L2)) if 4*n*n>=t else '—']
    return [data+results,[str(n)]+design,[str(n)]+extra]


def schedule():
    assert (1-1/(1+iv.exp(2)))*2>1
    assert 100*L2+2*iv.log(20)<120*iv.log(20)
    for L in [3,5,20,40]:
        for mesh in [.5,.125,1/1024]:
            assert (mesh+4*L)**16-(4*L-mesh)**16 <= 32*mesh*(mesh+4*L)**15
            r,h = mesh/(2*L),3*mesh/8
            assert 2*h+L*r/2==mesh
            assert math.isclose(8/r**2*(1+L/h)**6,32*(L/mesh)**2*(1+8*L/(3*mesh))**6)
    assert 3*iv.log(20)>3 and 1+12*20*iv.log(20)<20**3
    assert 2*iv.exp(.1)/20**2+(1+1.5*iv.log(20))/20 < .3
    assert 2/20**2+1/(120*iv.log(20)) < .3
    assert (iv.log(64)+2)*(iv.log(64)+4)<64 and iv.log(64)+4<.15*64
    assert iv.log(8*iv.exp(1))<4 and 2.5*iv.log(5*iv.exp(1))/L2<10
    for n in range(20,2001):
        assert math.log(n)/(n-1) < math.log1p(math.exp(-1))
        assert 2*math.log(n)/(n-1) < n**(-.25) < math.log(2)
        assert 1.5*(n-1) >= n and n*math.log(n) < 2**n-1
        # Small-loss branch of the lower bound for all four certificates.
        assert min(16/4,6/4,6/8,15/8) >= .75
        if n <= 200:
            assert T(n,n*math.log(n)) >= n*math.log(n)/2
        for kind in ('score','povm'):
            v = [math.log(3*math.log(n))]+[-math.log(n)]*(2 if kind=='score' else 1)
            B,E,_,_ = terms(n,kind,v)
            assert 4*n*math.log(n)<B<100*n*math.log(n)
            assert E < .3 and B+math.log(B)+4 < 120*n*math.log(n)<2**(n-1)
    for d in (2,3,4,7):
        for n in (3,20,50):
            m = n-1
            L = math.log(1+d*(n-1))
            B = 100*math.log(2)+2*math.log(n)+2*m*d**4*math.log1p(n*L)
            Tq = 1-(d**n-1)*math.expm1(-B/(d**n-1))
            assert Tq <= min(d**n,1+B)+1e-9
            loss = math.log1p((d-1)*math.exp(-L))+1/n
            assert loss <= -math.log1p(-1/n)+1/n
            c = math.log2(d)+(math.log(d*Tq)+2*m*loss)/(m*math.log(2))
            assert c >= math.log2(d)


if __name__ == '__main__':
    schedule()
    report = Path(__file__).with_name('REPORT.md')
    for n,row in zip(sizes,witnesses):
        for items in table(n,row)+[[str(n)]+list(row)]:
            line = '| '+' | '.join(items)+' |'
            print(line,flush=True)
            if report.exists():
                assert line in report.read_text()
    print('PASS Haar bounds, parameter boxes, moment orders, error budgets and depths')
