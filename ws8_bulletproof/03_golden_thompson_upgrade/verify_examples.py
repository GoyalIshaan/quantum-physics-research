#!/usr/bin/env python3
"""Outward interval and exact checks for the three obstructions."""
from fractions import Fraction as F
from mpmath import iv
import numpy as np
from scipy.linalg import expm

if not __debug__:
    raise RuntimeError("Assertions are required")
assert __debug__
iv.dps = 50
log, sqrt = iv.log, iv.sqrt
ln2 = log(2)


def trine():
    # Receiver diagonal entry 0. Diagonalize the 2 by 2 sender block exactly.
    a = iv.mpf(1)/256
    l, u = log(a), log(1-a)
    x = (l+u)/6-2*ln2/3
    y = (l+u)/2
    z = (l-u)/sqrt(12)
    c, d = (x+y)/2, (x-y)/2
    r = sqrt(d*d+z*z)
    top = iv.exp(c+r)*(1+d/r)+iv.exp(c-r)*(1-d/r)
    assert iv.mpf('1.01098') < top < iv.mpf('1.01099')
    w = np.array([[.5,np.sqrt(.75)],[1.,0],[.5,-np.sqrt(.75)]])
    M = [2*np.outer(v,v)/3 for v in w]
    assert np.allclose(sum(M),np.eye(2))
    rho = sum(np.kron((np.eye(2)-np.outer(w[j],w[j]))/2, np.diag(p))
              for j,p in [(0,[1,0]),(2,[0,1])])
    assert np.linalg.eigvalsh(rho)[0] > -1e-14 and np.isclose(np.trace(rho),1)
    K = np.zeros((4,4))
    for A,t in zip(M,[1/256,.5,255/256]):
        R = np.einsum('ij,jkil->kl',A,rho.reshape(2,2,2,2))
        S = (127/128)*R/np.trace(R)+np.eye(2)/256
        assert np.allclose(S,np.diag([t,1-t]))
        K += np.kron(A,np.diag(np.log(S.diagonal())))
    Z = np.einsum('ikjk->ij',expm(K).reshape(2,2,2,2))
    assert abs(Z[0,0]-float(top.mid)) < 1e-14 and Z.trace()<2
    four = [M[0], M[1]/2, M[1]/2, M[2]]
    assert np.allclose(sum(four),np.eye(2))
    K4 = sum(np.kron(A,np.diag(np.log([t,1-t]))) for A,t in
             zip(four,[1/256,.5,.5,255/256]))
    assert np.allclose(K,K4)
    print('Trine violation',top)


def nonprojective():
    t = iv.mpf(513)/1000
    b, z = iv.mpf(3)/5, iv.mpf(2)/5
    assert t*t < z and z*b > abs(z*z-t*t)
    def f(i):
        if i==1000:
            return iv.mpf(0)
        x = iv.mpf(i)/1000
        p = (1-sqrt(t*t*(1-x*x)+(b+z*x)**2))/2
        assert 0<p<1
        return -(p*log(p)+(1-p)*log(1-p))/ln2
    c3 = 5*f(-400)/7
    assert iv.mpf('0.482675')<c3<iv.mpf('0.482676')
    for j in range(1000):
        assert (f(j+1)+f(-j))/2 > iv.mpf('0.48522')
    assert F(2,7)+F(5,7)*F(-2,5)==0 and F(21,25)+F(4,25)==1
    X = np.array([[0.,1],[1,0]])
    Y = np.array([[0.,-1j],[1j,0]])
    Z = np.diag([1.,-1])
    I = np.eye(2)
    R = (np.kron(I,I+.6*Z)+.513*(np.kron(X,X)-np.kron(Y,Y))+.4*np.kron(Z,Z))/4
    assert np.min(np.linalg.eigvalsh(R))>-1e-14
    Ms = [2/7*(I+Z)]+[5/14*(I-.4*Z+a*np.sqrt(.84)*X) for a in [1,-1]]
    assert np.allclose(sum(Ms),I)
    total=0
    for A in Ms:
        assert np.linalg.eigvalsh(A)[0]>-1e-14
        r = np.einsum('ij,jkil->kl',A,R.reshape(2,2,2,2))
        p = np.trace(r).real
        e = np.linalg.eigvalsh(r)/p
        total -= p*sum(v*np.log2(v) for v in e if v>0)
    assert abs(total-float(c3.mid)) < 1e-13
    print('Three outcomes',c3,'versus projective conditional entropy > 0.48522')


def fragments():
    # All entries strictly positive. Regularize both conditionals and the marginal.
    p = [F(1,8), F(7,8)]
    rows = [[F(13,16)]+[F(1,16)]*3,[F(1,16)]+[F(5,16)]*3]
    assert sum(p)==1 and all(sum(r)==1 for r in rows)
    for eps in [F(0),F(1,16)]:
        s = [[(1-eps)*x+eps/4 for x in r] for r in rows]
        t = [sum(w*x for w,x in zip(p,col)) for col in zip(*s)]
        ratios = [sum(a/b for a,b in zip(r,t)) for r in s]
        assert ratios == ([F(88,15),F(56,15)] if not eps else
                          [F(66376,11869),F(44776,11869)])
        assert ratios[0]>4 and sum(a*b for a,b in zip(p,ratios))==4
        K = np.diag(np.log(np.array(s,float)/np.array(t,float)).ravel())
        assert np.allclose(np.einsum('ikjk->ij',expm(K).reshape(2,4,2,4)),
                           np.diag(np.array(ratios,float)))
        fixed = K-np.kron(np.diag(np.log(np.array(ratios,float))),np.eye(4))
        assert np.allclose(np.einsum('ikjk->ij',expm(fixed).reshape(2,4,2,4)),np.eye(2))
        print('Fragment trace ratios',eps,*ratios)
    for b in (2,3,4):
        q=2**b
        R = np.diag(np.repeat([2/q,0],q//2))
        S = np.eye(q)*2/q-R
        assert np.allclose(R@S,0) and np.allclose((R+S)/2,np.eye(q)/q)
        assert np.isclose(-np.log2(2/q),b-1)


if __name__ == '__main__':
    trine()
    nonprojective()
    fragments()
