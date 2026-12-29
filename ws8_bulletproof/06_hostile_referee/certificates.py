"""Independent numeric and exact integer checks for W3/W5. No worker code."""
assert __debug__
from mpmath import mp
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
from math import log,exp,ceil
mp.dps=115
ln=mp.log
b=ln(2)
params="""20 7.75192195 .00333124 7.94922846 .00280457 7.55783211 .06117984 .01841876 8.05518290 .28699604
30 8.30391818 .00205508 8.48249883 .00175603 8.05501451 .04878257 .01417719 8.57900818 .23524386
50 8.98068011 .00112978 9.14023573 .00098030 8.68059892 .03668090 .01023736 9.22715034 .18298943
100 9.86977072 .00051038 10.01040454 .00044975 9.52339124 .02496641 .00663462 10.08726716 .13012846
200 10.73457953 .00023378 10.86114418 .00020842 10.35793831 .01704012 .00433493 10.93031936 .09250609"""
def cover(kind,n,v,log=ln,exp=mp.exp):
    L,h=v[:2]
    R=log(1+exp(-L))
    if kind=='A': size,cost=16*log(1+L/h),R+h
    if kind=='P': size,cost=log(32)+2*log(L/h)+6*log(1+8*L/(3*h)),R+h
    if kind=='Q':
        r=v[2]
        size,cost=log(8/r**2)+6*log(1+L/h),log(1+exp(2*h-L))+h*h/2+L*r*r/4
    if kind=='V':size,cost=log(32)+15*log(1+4*L/h),R+h*h/(4*L)
    return 100*log(2)+2*log(n)+2*(n-1)*size,2*(n-1)*cost
def T(D,B):return 1-(D-1)*mp.expm1(-B/(D-1))
def minimum(n,kind,v):
    # Independent box check. Approximate tangent selection in doubles,
    # re-evaluate every nontrivial lower bound in high precision.
    D=2**n
    B,C=cover(kind,n,v)
    L=lambda z:ln(T(D,z))
    target=C+L(B)-(n-1)*b*mp.mpf('.000001')
    bounds=[(ln(3),ln(40))]+[(-20,-b)]*(len(v)-1)
    box=[tuple(map(float,p)) for p in bounds]
    stack=[(mp.mpf(64),cover(kind,n,[40]+[mp.exp(-20)]*(len(v)-1))[0])]
    count=0
    while stack:
        a,z=stack.pop()
        if L(a)>target:continue
        slope=(L(z)-L(a))/(z-a)
        def fun(x):
            q,c=cover(kind,n,np.exp(x),np.log,np.exp)
            return c+float(slope)*q
        r=minimize(fun,np.log(list(map(float,v))),bounds=box,method='L-BFGS-B',
                   options={'ftol':1e-15,'gtol':1e-10},jac='cs')
        def exact(*x):
            q,c=cover(kind,n,list(map(mp.exp,x)))
            return c+slope*(q-a)+L(a)
        x=list(map(mp.mpf,r.x))
        low=exact(*x)
        for i,(left,right) in enumerate(bounds):
            grad=mp.diff(lambda y:exact(*(x[:i]+[y]+x[i+1:])),x[i])
            low+=min(grad*(left-x[i]),grad*(right-x[i]))
        if low<=target+mp.mpf('1e-13'):
            assert z-a>mp.mpf('1e-10'),(n,kind,low-target)
            mid=mp.sqrt(a*z)
            stack.extend([(a,mid),(mid,z)])
        count+=1
    return count
def design(D,B):
    H=B+ln(B)+4
    def ratio(k):return B+mp.loggamma(k+1)+mp.loggamma(D)-mp.loggamma(D+k)-k*ln(H/D)
    def first(th):
        l,r=0,ceil(B)
        while r-l>1:
            m=(l+r)//2
            if ratio(m)<th:r=m
            else:l=m
        assert ratio(r)<th<ratio(r-1) and r<(D*H/D-1)/(1-H/D)
        return r
    k,j=first(0),first(-b)
    assert B/4<k<=j<=ceil(B)
    bits=ceil((B-k*ln(H/D)-ln(-mp.expm1(ratio(k))))/b)
    return H,k,bits,j
def six(z):return ceil(z*10**6)/1e6
def tables():
    for line in params.splitlines():
        t=line.split()
        n=int(t[0])
        v=list(map(mp.mpf,t[1:]))
        m,D=n-1,2**n
        raw=2*ln(n)+32*m*ln(1+2*n*ln(2*n))+2*ln(D)-4*n*n*(1-mp.mpf(1)/D)
        base=1+(ln(8*n*n)+2-2*m*ln(mp.mpf(m)/n))/(m*b)
        print(n,'baseline',ceil(raw/b),six(base))
        for kind,w in zip('APQV',[v[:2],v[2:4],v[4:7],v[7:]]):
            B,C=cover(kind,n,w)
            bound=lambda h:six(1+(ln(2*h)+C)/(m*b))
            h=T(D,B)
            print(kind,bound(h),'box tangents',minimum(n,kind,w),end=' ')
            if kind in 'QV':
                H,k,bits,j=design(D,B)
                print('T',ceil(h),'fixed',bound(4*n*n) if h<=4*n*n else '-', 'design',k,bits,j,bound(H))
            else:print()
    for n in [*range(20,1001),10000,1000000]:
        for kind in 'QV':
            B,C=cover(kind,n,[3*log(n),1/n,1/n],log,exp)
            H=B+log(B)+4
            assert 4*n*log(n)<B<100*n*log(n) and C<.3 and H<=120*n*log(n) and log(H)<(n-1)*log(2)
def cert():
    Q=20000000
    assert Q**2000<=2*(Q-6930)**2000 and 2*Q**2000<=(Q+6933)**2000
    for n,k,r,l,g,p,z,a in [(50,400,141,39159,46105,463,61472,1709),(100,25000,123,46105,53054,1063,69811,1977),(200,150000,113,53054,60005,2402,77993,2287)]:
        m=n-1
        for u,w in [(2*n,g),(p,z),(n,l)]:assert u*Q**2000<=(Q+w)**2000
        assert 10000+2*n*g<=10000*p and 4*n*n<=2**n and 100*(m+3)+a==m*r
        s=4*n*n*10000-32*m*z-(2*n+k)*6933-2*l-10000
        t=a*6930-100*(2*l+40000)
        assert s>0 and t>=0
        print('Lean',n,s,t)
def examples():
    l,u=ln(mp.mpf(1)/256),ln(mp.mpf(255)/256)
    A=mp.matrix([[(l+u)/6-2*b/3,(l-u)/mp.sqrt(12)],[(l-u)/mp.sqrt(12),(l+u)/2]])
    x=2*mp.expm(A)[0,0]
    assert 1.01098<x<1.01099
    def f(i):
        if i==1000:return 0
        z=mp.mpf(i)/1000
        y=(1-mp.sqrt(mp.mpf('.513')**2*(1-z*z)+((3+2*z)/5)**2))/2
        return -(y*ln(y)+(1-y)*ln(1-y))/b
    lo=min((f(i+1)+f(-i))/2 for i in range(1000))
    hi=5*f(-400)/7
    assert lo>.48522 and .482675<hi<.482676
    print('examples',*[mp.nstr(a,16) for a in [x,lo,hi]])
    for e,target in [(0,[F(88,15),F(56,15)]),(F(1,16),[F(66376,11869),F(44776,11869)])]:
        r=[[F(v,16)*(1-e)+F(e,4) for v in row] for row in [(13,1,1,1),(1,5,5,5)]]
        m=[(a+7*b)/8 for a,b in zip(*r)]
        ans=[sum(x/y for x,y in zip(row,m)) for row in r]
        print(ans)
        assert ans==target
if __name__=='__main__':
    cert()
    examples()
    tables()
