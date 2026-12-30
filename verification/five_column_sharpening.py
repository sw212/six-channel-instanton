"""Independent deterministic verification for XIII–XIV and the strengthened constant."""
from fractions import Fraction as F
from itertools import combinations,product
from math import sqrt
from collections import Counter
import numpy as np
h=Counter()
def ck(k,v):
    if not v:raise AssertionError(k)
    h[k]+=1
def n2(x):return sum(round(u.real)**2+round(u.imag)**2 for u in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
# All Gaussian-unit intermediates have integer real/imag parts within binary64 exact range.
for m,seed,i in product(range(3,21),range(7),range(5)):
 A=[[1+0j]*5]+[[1j**((r*r+j*j*r+j*seed+r*seed)%4) for j in range(5)] for r in range(1,m)]
 v=[5*int(i==j)-1 for j in range(5)];T=1j**(seed%4)*(1+m%3)
 k=[x+T for x in v];w5=[sum(a) for a in A];z=[dot(a,k) for a in A];Cv=[dot(a,v) for a in A]
 ck('exact dephased oblique projection and first-row cancellation',Cv[0]==0 and all(5*t==5*u-vv*z[0] for t,u,vv in zip(Cv,z,w5)))
 ck('exact norm bound along oblique projection',25*n2(Cv)<=n2(w5)*n2(z) and n2(w5)<=25*m)
 ck('exact anchored Frobenius identity; no loss from absent first row',sum(n2([j-a[i] for j in a]) for a in A)==2*sum(round((a[i].conjugate()*v).real) for a,v in zip(A,Cv)))
 ck('orthogonal decomposition of the lifted simplex vector',n2(k)==20+5*int(abs(T)**2))
for ijk in combinations(range(5),3):
 V=np.array([[5*(j==i)-1 for j in range(5)] for i in ijk],dtype=int);G=V@V.T
 ck('simplex independence via integer Gram determinant',G[0]@np.cross(G[1],G[2])==6250)
for m,a in product(range(3,31),[F(i,16) for i in range(1,97)]):
 # a here is the squared margin; avoid taking fourth roots in the test.
 if 3*a>5*m:continue
 d2=a*a/(20*m*(m-1)+a*a/5)
 ck('inversion of improved nonlinear contact bound',d2<5 and 20*m*(m-1)*d2==a*a*(1-d2/5))
 ck('trace reduction and domination of old uniform constant',d2>=9*a*a/(185*m*m)>4*a*a/(289*m*m))
# Non-constant reference between samples; arbitrary noncommuting samples/rotations.
np.random.seed(617)
def op(A):return np.linalg.norm(A,ord=2)
def P(V):return V@V.conj().T
for m in (3,4,5,7):
 for j in range(28):
    C=np.exp(2j*np.pi*np.random.rand(m,5));n=np.random.normal(size=(m,5))+1j*np.random.normal(size=(m,5))
    A=C+0.001*n
    H=C.conj().T@C;G=A.conj().T@A;e,V=np.linalg.eigh(H);u,W=np.linalg.eigh(G);e=np.maximum(e,0);u=np.maximum(u,0)
    PC=P(V[:,:2]);P0=P(W[:,:2]);X=W.copy();q=.03+.0001*j
    X[:,0]=np.cos(q)*W[:,0]+np.sin(q)*W[:,2];X[:,1]=np.cos(q/2)*W[:,1]+1j*np.sin(q/2)*W[:,4];Q=P(X[:,:2])
    D=op(C-A);S=sqrt(5*m);lam=op(P0-Q);R=op(A@P0)+D+S*lam;a=sqrt(u[2])-D
    ck('actual reference motion and sample error in residual bound',op(C@Q)<=R+1e-9 and sqrt(e[1])<=op(C@Q)+1e-7)
    if R<a:
        ck('residual angle and invertible cross projection with moving reference',op((np.eye(5)-PC)@Q)<=R/a+1e-9 and np.linalg.svd(V[:,:2].conj().T@X[:,:2],compute_uv=False)[-1]>=sqrt(1-(R/a)**2)-1e-9)
    E=(2*S+D)*D;g=u[2]-u[1]
    ck('Gram bound including rectangular padding and perturbed input',op(H-G)<=E+1e-9)
    if g>E:
        cross=op((np.eye(5)-P0)@PC)
        ck('actual principal-angle perturbation compared with Gram resolvent bound',abs(cross-op(PC-P0))<1e-9 and cross<=sqrt(2)*E/(g-E)+1e-9)
for k,n in h.items():print(k+': '+str(n))
print('Total:',sum(h.values()))
print('Finite identities and local diagnostics only; no global fit tested.')
