"""Independent elementary diagnostics in exact-cost ball and contact strata."""
import numpy as np
from math import sqrt
def hp(x):
 a,b,c,d=x;z=a+1j*b;w=c+1j*d
 return np.array([[z,w],[-w.conjugate(),z.conjugate()]])
rng=np.random.default_rng(310026);n=m=0
# Trivialize B+D inside the exact-cost four-space; translate frames by ambient
# constant unitary rotations to check that the parametrization is not tied to
# a chosen diagonal observation gauge.
for j in range(221):
 U,_=np.linalg.qr(rng.normal(size=(5,5))+1j*rng.normal(size=(5,5)))
 H=(U*np.array([4.,4,4,4,9.]))@U.conj().T
 for scale in (0,1e-5,.1,1,5,1e4):
  x=scale*rng.normal(size=4)
  V=np.vstack([np.eye(2),hp(x),np.zeros((1,2))])/sqrt(1+x@x)
  V=U@V;P=V@V.conj().T
  assert np.max(abs(P@P-P))<2e-14
  assert np.max(abs((H-4*np.eye(5))@P))<3e-14
  n+=1
 for f in (0,.2,.6,1):
  eigen=np.array([4-1.5*f,-1+f,-1+.5*f,-1,-1])*.05+5
  assert min(eigen)>0 and abs(eigen.sum()-25)<1e-13
  assert (np.sum(np.abs(eigen-min(eigen))<1e-13)==4)==(f==0)
  Pbottom=U[:,3:]@U[:,3:].conj().T;Ptop=U[:,:2]@U[:,:2].conj().T
  assert np.max(abs(Pbottom@Ptop))<2e-14
  m+=1
print(n,'rotated Hopf-plane exact-cost diagnostics;',m,'closed-contact spectral/flag fixtures.')
print('The density, Chern class, contact interior and localized-charge arguments are analytic; no numerical charge inference.')
# Independent inverse replay in four phase coordinates (last phase fixed).
j=np.arange(5);omega=np.exp(2j*np.pi/5)
D=omega**(-np.outer(j,j));base=omega**(j*j);n=0
for f in np.linspace(0,1,73):
 for eps in (.001,.05,.2):
  t=5+eps*np.array([4-1.5*f,-1+f,-1+.5*f,-1,-1]);th=np.zeros(5)
  for it in range(10):
   z=base*np.exp(1j*th);a=D@z;ev=abs(a)**2
   if np.max(abs(ev-t))<3e-13:break
   jac=2*np.real(a.conj()[:,None]*D*(1j*z)[None,:])
   th[:4]+=np.linalg.solve(jac[:4,:4],(t-ev)[:4])
  assert np.max(abs(ev-t))<3e-13
  circ=np.array([np.roll(z,k) for k in j]); assert np.max(abs(abs(circ)-1))<4e-15
  assert np.max(abs(np.linalg.eigvalsh(circ.conj().T@circ)-np.sort(t)))<4e-13
  n+=1
print(n,'independent Newton chirp inversions; all phase-modulus and direct 5x5 Gram spectra checked.')
