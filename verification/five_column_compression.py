#!/usr/bin/env python3
import numpy as np
from math import sqrt
def phi(M,S):
    B=M-1
    q=sqrt(max(0.,1-S/(5*B)))
    P=1+B*q*q
    d=B*(1-q)**2;H=4*P+d
    # Alternate discriminant avoids negative roundoff at P=1,d=4.
    return sqrt(10*d/(H+sqrt(max(0.,(4*P-d)**2+16*d*(P-1)))))
def psi(M,S):
    return S/sqrt(80*(M-1)*(M-S/5)+S*S/5)
rng=np.random.default_rng(201926)
n=0
for M in range(3,40):
    prev=0.
    for q in np.linspace(1.,0.,81):
        W=np.array([1.]+[q]*(M-1))
        A=np.column_stack((sqrt(5)*W,sqrt(5)/2*(1-W)))
        r=np.linalg.svd(A,compute_uv=False)[-1]
        S=5*(M-1)*(1-q*q)
        b=phi(M,S)
        assert abs(r-b)<1e-10
        assert b>=prev-1e-12
        assert b>=psi(M,S)-1e-12
        prev=b;n+=1
print(n,'two-vector singular-value comparisons (floating point), monotonicity and intermediate-bound tests.')
n=0;n2=0
for M in (3,4,5,7,16,37):
    for k in range(160):
        t=float(10**rng.uniform(-3,.6))
        C=np.exp(1j*t*rng.normal(size=(M,5)))
        C*=C[0].conj()
        i=k%5
        C*=C[:,i,None].conj()
        e=np.ones(5)/sqrt(5);v=(5*np.eye(5)[i]-sqrt(5)*e)
        alpha=1+0.001*t*(rng.normal()+1j*rng.normal())
        w=C@e/sqrt(5)
        z=v+sqrt(5)*(1-alpha)*e
        assert np.allclose(C@z,5*(np.ones(M)-alpha*w))
        s=np.linalg.svd(C,compute_uv=False)
        S=sum(s[1:]**2)
        r=np.linalg.norm(C@z)/np.linalg.norm(z)
        assert S<=5*(M-np.vdot(w,w).real)+1e-11
        assert r>=phi(M,S)-1e-10
        # independently optimize over all contact-compatible lifts.
        rstar=np.linalg.svd(np.column_stack((C@e,C@v/sqrt(20))),compute_uv=False)[-1]
        assert rstar>=phi(M,S)-1e-10
        if r<sqrt(5):n+=1
        n2+=1
print(n2,'random dephased phase matrices and minimized lifts;',n,'subthreshold fixed-lift residuals.')


# Independent symbolic fixtures. The 2x2 Gram matrix divided by 5, in the
# orthonormal basis (e,v_i/sqrt(20)), has rational entries for rational q.
from fractions import Fraction as F
from itertools import product
ncheck=0; double=0
for M,q in product(range(3,42),[F(j,11) for j in range(12)]):
    B=M-1;P=1+B*q*q;d=B*(1-q)**2;H=4*P+d
    a=P; b=B*q*(1-q)/2; c=d/4
    assert 4*(a+c)==H and 4*(a*c-b*b)==d
    assert H*H-16*d==(4*P-d)**2+16*d*(P-1)
    assert 4-H+d<=0 and d>=0
    if H*H==16*d: double+=1;assert M==5 and q==0
    ncheck+=1
assert double==1
print(ncheck,'exact rational compression polynomials and discriminants; the repeated-root endpoint M=5, q=0 is included.')
rng=np.random.default_rng(622630);cases=0
for M in [3,4,5,8,17]:
 for j in range(37):
    C=np.exp(1j*rng.uniform(-np.pi,np.pi,(M,5)))
    anchor=j%M;i=j%5
    def local(A):
        e=A[anchor].conj()/sqrt(5)
        u=np.eye(5)[:,i];v=u-e*np.vdot(e,u);v/=np.linalg.norm(v)
        L=np.stack([e,v],axis=1)
        Z=A@L
        assert np.linalg.norm(L.conj().T@L-np.eye(2))<1e-12
        return np.linalg.svd(Z,compute_uv=False)[-1]
    ell=local(C);S=sum(np.linalg.svd(C,compute_uv=False)[1:]**2)
    C2=C*np.exp(1j*rng.uniform(-np.pi,np.pi,(1,5)))*np.exp(1j*rng.uniform(-np.pi,np.pi,(M,1)))
    assert abs(local(C2)-ell)<1e-11 and ell>=phi(M,S)-1e-11
    cases+=1
print(cases,'randomly rephased row-anchor/coordinate two-plane restrictions; all satisfy the spectral lower bound.')
