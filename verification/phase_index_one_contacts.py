import numpy as np
rng=np.random.default_rng(2026123101)
# Smooth monotone C-infinity cutoff for radial sewing.
def bump(x):return np.exp(-1/x) if x>0 else 0.
def u(s):
 x=(abs(s)-.1)/.25;return s*bump(x)/(bump(x)+bump(1-x))
def project(w,z,s):
 k=u(s);b=1 if abs(s)>.99 else np.sqrt((1-k*k)/(1-s*s))
 I=np.eye(5,dtype=complex)
 if s>=0:
  ell=np.array([0,k,0,b*w,b*z]);P=np.outer(ell,ell.conj())+np.diag([0,0,1,0,0])
 else:
  n=np.array([0,0,-k,-b*z.conjugate(),b*w.conjugate()]);P=np.diag([0,0,1,1,1])-np.outer(n,n.conj())
 return P
n=0
for x in list(rng.normal(size=(600,5)))+[[0,0,0,0,1],[0,0,0,0,-1],[1,0,0,0,0],[.6,0,0,0,-.8]]:
 x=x/np.linalg.norm(x);w,z,s=x[0]+1j*x[1],x[2]+1j*x[3],x[4]
 A=np.diag([1-abs(z)**2/4,abs(z)**2/4,0,0,-1]);true=np.linalg.eigvalsh(A)
 assert np.sum(true<0)==1
 for d in (-6,-3,-1,1,2,3,9):
  v=(w.conjugate() if d<0 else w)**abs(d);norm=np.sqrt(abs(v)**2+abs(z)**2+s*s)
  P=project(v/norm,z/norm,s/norm);M=P@A@P
  assert abs(np.trace(P)-2)<1e-12 and np.max(abs(P@P-P))<2e-13
  assert -1e-13<np.linalg.eigvalsh(M)[-1]<2e-13
  n+=1
print(n,'direct fixed-observation minimax replays, both signs and varying charges, poles/contact/collar included.')
# Complete independent finite difference in real charts at the unique zero.
def local(y):
 w=y[0]+1j*y[1];z=y[2]+1j*y[3];s=-np.sqrt(1-y@y);c=project(w,z,s)[3:,2]
 return np.array([c[0].real,c[0].imag,c[1].real,c[1].imag])
for eta in (1e-2,1e-3,1e-4,1e-5):
 J=np.column_stack([(local(eta*e)-local(-eta*e))/(2*eta) for e in np.eye(4)])
 assert abs(abs(np.linalg.det(J))-(1-eta**2)**2)<1e-10
print('Four local index Jacobian checks: absolute limiting determinant one. Charge proof uses the analytic transverse zero.')

# Direct audit: recover phases with fixed theta_4=0, then build actual matrix.
i=np.arange(5);v0=np.exp(2j*np.pi*i*i/5);F=np.exp(-2j*np.pi*i[:,None]*i[None,:]/5)
for f in np.linspace(0,.25,87):
 target=5+.12*np.array([1-f,f,0,0,-1]);angles=np.zeros(5)
 for step in range(6):
  row=v0*np.exp(1j*angles);a=F@row
  jac=2*np.real(a.conj()[:,None]*F*(1j*row)[None,:])
  assert np.linalg.matrix_rank(jac,tol=1e-8)==4
  angles[:4]-=np.linalg.solve(jac[:4,:4],(abs(a)**2-target)[:4])
 row=v0*np.exp(1j*angles)
 C=row[(i[None,:]-i[:,None])%5]
 G=C.conj().T@C;basis=F.T/np.sqrt(5)
 assert np.max(abs(C).__sub__(1).__abs__())<2e-15
 assert np.max(abs(basis.conj().T@G@basis-np.diag(target)))<6e-13
print(87,"independent actual phase-circulant Gram reconstructions in the fixed Fourier order.")
def overlap(w,z):
 x=np.array([0.,0.,0.,w,z]);j=np.array([0.,0.,0.,-z.conjugate(),w.conjugate()])
 return np.outer(x,x.conj())+np.diag([0,0,1,0,0]),np.diag([0,0,1,1,1])-np.outer(j,j.conj())
for x in rng.normal(size=(211,4)):
 w,z=(x[0]+1j*x[1],x[2]+1j*x[3]);l=np.sqrt(abs(w)**2+abs(z)**2)
 a,b=overlap(w/l,z/l);assert np.linalg.norm(a-b)<1e-15
print(211,"independent upper/lower chart projector overlaps in the smooth collar.")
from math import pi
n=0
for deg in [-15,-9,-4,-2,-1,1,3,4,11,15]:
 for k in range(abs(deg)):
  theta=2*pi*k/abs(deg)
  def chart(t):
   w=np.exp(1j*(theta+t[0]))*np.sqrt(1-t[1:]@t[1:]);v=(w if deg>0 else w.conjugate())**abs(deg)
   scale=np.sqrt(abs(v)**2+t[1:]@t[1:])
   return np.r_[np.angle(v),t[1:]/scale]
  h=1e-6
  cols=np.column_stack([(chart(h*e)-chart(-h*e))/(2*h) for e in np.eye(4)])
  assert abs(np.linalg.det(cols)-deg)<1e-6;n+=1
print(n,"oriented regular-preimage tangent checks for controls of degrees -15 through 15 (selected values).")
