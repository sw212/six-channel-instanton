#!/usr/bin/env python3
import numpy as np
from itertools import combinations
rng=np.random.default_rng(222618)
def unit(k):
 A=rng.normal(size=(k,k))+1j*rng.normal(size=(k,k))
 return np.linalg.qr(A)[0]
def phase_matrix(G):
 blocks=[]
 for a,b in combinations(range(5),2):
  ids=np.zeros(5,dtype=int);ids[[v for v in range(5) if v not in (a,b)]]=[1,2,3]
  base=(1j)**(np.arange(4)[:,None]*ids[None,:])
  z=G[a,b]
  for t in (np.exp(1j*np.arccos(z.real/8)),np.exp(-1j*np.arccos(z.real/8)),
            1j*np.exp(1j*np.arccos(z.imag/8)),1j*np.exp(-1j*np.arccos(z.imag/8))):
   A=base.copy(); A[:,b]*=t; blocks.append(A)
 return np.vstack(blocks)
F=np.exp(2j*np.pi*np.arange(5)[:,None]*np.arange(5)[None,:]/5)/np.sqrt(5)
n=0
for f in np.r_[0,1,np.linspace(.0001,.9999,99)]:
 G=160*np.eye(5)+(F*np.array([4-1.5*f,-1+f,-1+.5*f,-1,-1]))@F.conj().T
 A=phase_matrix(G)
 assert A.shape==(160,5) and np.max(np.abs(np.abs(A)-1))<1e-13
 assert np.max(np.abs(A.conj().T@A-G))<1e-11
 vals=np.linalg.eigvalsh(A.conj().T@A)
 assert np.max(np.abs(vals-np.array([159,159,159+.5*f,159+f,164-1.5*f])))<1e-11
 assert np.count_nonzero(vals>159+1e-9)==(1 if f==0 else 3)
 n+=1
print(n,'full 160 x 5 smooth-phase fixtures: norm, Gram, eigenvalues and equality-nullspace dimensions.')
n=0
for j in range(300):
 r=rng.uniform(.0001,.9999); t=4.; d=3.
 a=t+2*r; beta=np.sqrt((a*a-t*t)/(t*t-d*d))+r/(1-r)
 U=unit(5); Q=unit(2); W=unit(2)
 D=U[:,:2]; B=U[:,2:4]
 Y=(D+beta*B@Q)/np.sqrt(1+beta**2)
 Yb=(B+D@Q.conj().T/beta)/np.sqrt(1+1/beta**2)
 assert np.max(np.abs(Yb@Q-Y))<1e-12
 # Singular-vector basis on D does not have to agree with graph coordinates.
 C=unit(5)@np.diag([a,a-.1,d,d-.5,7])@np.column_stack((D@W,B,U[:,4])).conj().T
 assert np.linalg.norm(C@Y,2)<=t+1e-11
 n+=1
print(n,'exact-cost graph and overlap-frame relations in moving unitary coordinates.')
print('No numerical topology assertion: charge insertion, attainment and nonattainment are analytic.')
# Independent check from exact integer character dot products; phases are symbolic
# in column b, so no particular parameter or Fourier convention is assumed.
n=0
for a,b in combinations(range(5),2):
 c=[0]*5
 for m,i in enumerate((j for j in range(5) if j!=a and j!=b),1): c[i]=m
 for j in range(5):
  for k in range(5):
   v=sum((1,1j,-1,-1j)[(h*(c[k]-c[j]))%4] for h in range(4))
   assert v==(4 if j==k or {j,k}=={a,b} else 0)
   n+=1
print(n,'exact character Gram coefficients, independent of the free phase.')
# Arbitrary smooth target path, not constrained to be a Fourier-conjugated diagonal.
n=0
for j in range(43):
 H=160*np.eye(5,dtype=complex)
 for s,(a,b) in enumerate(combinations(range(5),2)):
  H[a,b]=7.99999999*(np.sin(j/11+2*s)+1j*np.cos(j/3+3*s)); H[b,a]=H[a,b].conj()
 D=phase_matrix(H)
 assert np.linalg.norm(D.conj().T@D-H,ord=np.inf)<3e-12;n+=1
print(n,'full near-edge independent Gram targets (all ten complex entries simultaneously).')
# Distinct right bases mixing D and the remaining complementary line; generic C(B)
# orthogonal to C(B^perp) but C(D) need not consist of an eigenspace pair.
n=0
for i in range(200):
 t=4.; d=rng.uniform(.01,3.99); r=rng.uniform(.001,.998)
 H=unit(3)@np.diag([8.,5.,2.]); D=unit(3)[:,:2]; a=max(t,np.linalg.norm(H@D,2))
 beta=np.sqrt((a*a-t*t)/(t*t-d*d))+r/(1-r); Q=unit(2)
 Z=np.vstack([H@D,beta*np.diag([d,d/2])@Q])/np.hypot(1,beta)
 assert np.linalg.norm(Z,2)<=t+1e-12; n+=1
print(n,'non-invariant complementary-plane graph estimates.')
