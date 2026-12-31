import numpy as np
from math import pi,cos,sqrt
F=np.exp(2j*pi*np.arange(5)[:,None]*np.arange(5)[None,:]/5)/sqrt(5)
n=0
for u in np.linspace(0,.23,180):
 z=np.exp(1j*(pi/2+u)); w=z+2; B=1j*w/abs(w); c=abs(z-1)**2
 C=np.ones((4,5),dtype=complex); C[0,2:]=B; C[1:,2:]+=(z-1)*np.eye(3)
 G=C.conj().T@C; T=11+abs(w)**2
 lam=np.linalg.eigvalsh(G)
 assert max(abs(lam-np.array([0,2,c,c,T-2])))<3e-13
 if u:
  assert np.sum(lam>2+1e-10)==3 and np.sum(lam<2-1e-10)==1
 else: assert np.sum(np.abs(lam-2)<1e-10)==3
 S=np.array([[sqrt(2),sqrt(3)*B],[sqrt(6),w]])
 assert abs(abs(np.linalg.det(S))**2-2*(T-2))<1e-12
 n+=1
print(n,'four-row exact-form Gram and one-slack inertia replays.')
n=0
for u in np.linspace(0,.23,180):
 w=2*cos(2*pi/5)+2*cos(4*pi/5)*np.exp(1j*u)
 h=(1-abs(w)**2)/(2*abs(w)); Z=w/abs(w)*(h-1j*sqrt(1-h*h))
 v=np.array([Z,1,np.exp(1j*u),np.exp(1j*u),1]);C=np.vstack([np.roll(v,j) for j in range(5)])
 G=F.conj().T@C.conj().T@C@F;lam=np.diag(G).real
 assert max(abs(np.abs(C).flatten()-1))<1e-12
 assert np.max(abs(G-np.diag(lam)))<1e-12 and abs(lam[1]-2)+abs(lam[4]-2)<1e-12
 if u: assert lam[0]>lam[2]>2 and abs(lam[2]-lam[3])<1e-12
 else: assert sum(abs(lam-2)<1e-11)==4
 n+=1
print(n,'square all-phase fixed-Fourier Gram and pole degeneracy replays.')
for u in np.linspace(0,.2,41):
 C=np.ones((2,5),dtype=complex); C[1,:2]=np.exp(1j*u)
 V=np.array([[1,0,0],[-1,0,0],[0,1,1],[0,-1,0],[0,0,-1]])
 assert np.max(abs(C@V))<1e-13 and np.linalg.matrix_rank(C)==(1 if u==0 else 2)
print('41 two-row exact-nullspace rank checks; signed charge and minimality are analytic.')
j=np.arange(5); Z=np.exp(2j*pi/5); v=Z**(j*j)
T=np.vstack((np.eye(4),-np.ones(4))); J=[]
for k in [1,2]:
 z=1j*Z**(k*k)*(Z**(-2*k*k)-1)*(Z**(2*k*j)@T)
 J.extend([z.real,z.imag])
J=np.array(J)
assert np.linalg.matrix_rank(J)==4
def rr(th):
 row=v*np.exp(1j*th); a=[np.vdot(row,np.roll(row,-k)) for k in (1,2)]
 return np.array([a[0].real,a[0].imag,a[1].real,a[1].imag])
for h in (1e-4,1e-5,1e-6):
 numerical=np.column_stack([(rr(h*t)-rr(-h*t))/(2*h) for t in T.T])
 assert np.max(np.abs(numerical-J))<1e-7
print('Four independent real chirp autocorrelation derivatives; three centred Jacobian difference checks.')

# Independent exact polynomial identity tests. The involution in a specialized
# unit row is induced symbolically by taking each entry to its inverse; this
# is not complex conjugation as an automorphism of F_p. Restrictions about
# positive eigenvalues are proved over the reals in the manuscript.
def detmod(M,p):
 a=[[int(aij)%p for aij in row] for row in M]; res=1; n=len(a)
 for i in range(n):
  k=next((k for k in range(i,n) if a[k][i]),None)
  if k is None: return 0
  if k!=i: a[k],a[i]=a[i],a[k];res=-res
  t=a[i][i];res=res*t%p
  for k in range(i+1,n):
   h=a[k][i]*pow(t,-1,p)%p
   for j in range(i,n): a[k][j]=(a[k][j]-h*a[i][j])%p
 return res%p
samples=evals=chirps=0
for p0 in (101,181,241):
 ip=next(h for h in range(1,p0) if h*h%p0==p0-1)
 for z in range(1,p0):
  zi=pow(z,-1,p0);w=z+2;wc=zi+2;sq=w*wc%p0;c=(z-1)*(zi-1)%p0
  if sq==0:continue
  for ss in (s0 for s0 in range(1,p0) if s0*s0%p0==sq):
   B=ip*w*pow(ss,-1,p0)%p0;C=[[1,1,B,B,B]]+[[1,1]+[z if j==k else 1 for j in range(3)] for k in range(3)]
   g=[[sum(pow(row[i],-1,p0)*row[j] for row in C)%p0 for j in range(5)] for i in range(5)]
   for y in (0,1,2,3,4,5,7,13):
    poly=y*(y-2)*(y-c)**2*(y-(9+sq))
    assert detmod([[(y if i==j else 0)-g[i][j] for j in range(5)] for i in range(5)],p0)==poly%p0
    evals+=1
   samples+=1
 for z in range(2,p0):
  if pow(z,5,p0)!=1:continue
  J=[[pow(z,k*k,p0)*(pow(z,(-2*k*k)%5,p0)-1)*(pow(z,2*k*j,p0)-pow(z,2*k*4,p0)) for j in range(4)] for k in range(1,5)]
  assert detmod(J,p0)!=0
  chirps+=1
print(samples,'specialized phase matrices;',evals,'exact characteristic polynomial evaluations;',chirps,'nonzero chirp Jacobians over three prime fields.')
