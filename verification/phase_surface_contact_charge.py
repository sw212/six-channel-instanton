"""Degree and sign diagnostics, not a proof of excision."""
import cmath,math
def power(z,k):
 return z**k if k>=0 else z.conjugate()**(-k)
def wind(k):
 z=[power(cmath.exp(2j*math.pi*j/256),k) for j in range(257)]
 return round(sum(cmath.phase(b/a) for a,b in zip(z,z[1:]))/(2*math.pi))
n=0
for k in list(range(-12,0))+list(range(1,13)):
 for m in list(range(-6,0))+list(range(1,7)):
  assert wind(k)==k and wind(m)==m
  # In separate complex coordinates the signed count of roots over a small
  # nonzero target is the product of the independently computed real Jacobians.
  def signs(k):
   roots=[.4*cmath.exp(2j*math.pi*j/abs(k)) for j in range(abs(k))]
   out=[]
   for z in roots:
    assert abs(power(z,k)-.4**abs(k))<1e-10
    h=1e-7; dx=(power(z+h,k)-power(z-h,k))/(2*h)
    dy=(power(z+1j*h,k)-power(z-1j*h,k))/(2*h)
    out.append(1 if (dx.conjugate()*dy).imag>0 else -1)
   return out
  assert sum(i*j for i in signs(k) for j in signs(m))==wind(k)*wind(m)
  n+=1
print(n,'signed product degrees with direct regular preimages, Jacobians and meridional winding.')

# Independent calibration on the opposite hemisphere using the section proj_K(a)
# rather than the quotient section [p]. The south chart has negative orientation.
import numpy as np
def section(coords):
 w=coords[0]+1j*coords[1]; z=coords[2]+1j*coords[3]
 s=-np.sqrt(1-abs(w)**2-abs(z)**2)
 normal=np.array([-s,-z.conjugate(),w.conjugate()])
 sect=np.array([1,0,0])-normal*normal[0].conjugate()
 return np.array([sect[1].real,sect[1].imag,sect[2].real,sect[2].imag])
e=np.eye(4)*1e-6; J=np.column_stack([(section(x)-section(-x))/(2.e-6) for x in e])
assert np.isclose(np.linalg.det(J),1.); assert -np.sign(np.linalg.det(J))==-1
# In a moving two-line trivialization test complete real Jacobians of
# (w + small normal dependence, beta with base dependence) along mixed zeros.
rng=np.random.default_rng(43127);checked=0
for base in (-1,1):
 for normal in (-1,1):
  D=np.diag([1,base,1,normal])
  for i in range(150):
   A=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
   U=np.linalg.qr(A)[0][:2,:2]
   if abs(np.linalg.det(U))<1e-6:continue
   M=np.array([[U[i//2,j//2].real if i%2==j%2 else (-1 if i%2==0 else 1)*U[i//2,j//2].imag for j in range(4)] for i in range(4)])
   E=rng.normal(size=(4,4));E/=max(1.,np.linalg.norm(E))
   assert np.sign(np.linalg.det(M@(D+.2*E)))==base*normal;checked+=1
print('Opposite-hemisphere projected-section index -1;',checked,'moving-frame signed real Jacobian tests.')

"""Finite upper-cap, Hölder-endpoint and degree sanity checks, not a topology proof."""
from math import hypot,sin,cos,pi
import random
r=random.Random(20261231);n=0
for a in (.15,.25,.5,.8,1.):
 for d in (1,2,5,12):
  radius=.0002
  for i in range(250):
   rw=r.random()*.1;rz=r.random()*.0001 if i%13 else 0.
   # Sample stretched coordinates in the active upper disk; test a linear radial
   # angle in this subdisk (a smooth monotone flat extension may be made later).
   v1=rw;v2=rz;z=radius*v2**(1/a)
   t=hypot(v1,v2);h=sin(2*t)/t if t else 2.
   w1=h*v1;z1=h*v2;s1=cos(2*t)
   norm=(w1**(2*d)+z1*z1+s1*s1)**.5;z2=z1/norm
   f=.5*z**(2*a)
   assert z2+1e-14>=z1 and f<=z2*z2+1e-20;n+=1
print(n,'upper-cap compensation and signed-degree-map modulus checks, including the critical Hölder power.')

# Verify actual orthogonal plane projectors, both charts, scaled/rotated data.
import numpy as np
from math import sin,cos,pi
rng=np.random.default_rng(43128);n=0
for alpha in (.125,.25,.5,.85,1.):
 for d in (1,2,5):
  for sign in (-1,1):
   for _ in range(120):
    vec=rng.normal(size=4);vec/=np.linalg.norm(vec);r=rng.uniform(0,1.2)
    v=vec*r;w,z=v[0]+1j*v[1],v[2]+1j*v[3]
    rr=.001
    origz=rr*abs(z)**(1/alpha)
    f=.8*origz**(2*alpha);N=1.5
    chi=pi*min(1.,r);s=cos(chi);h=sin(chi)/r if r else pi
    wp=(w if sign==1 else w.conjugate())*h
    zz=z*h;den=np.sqrt(abs(wp)**(2*d)+abs(zz)**2+s*s)
    wp=wp**d/den;zz/=den;s/=den
    u=s*min(1.,max(0.,(abs(s)-.25)/.3))
    b=np.sqrt((1-u*u)/(max(1.e-15,1-s*s))) if abs(s)<.99999999 else 1.
    # Coordinates p,a,b,n. Lower complement removes p and the unit normal nu.
    if s>=0:
     F=np.array([[0,1,0,0],[u,0,b*wp,b*zz]],complex).T
     Q=F@F.conj().T
    else:
     nu=np.array([0,-u,-b*zz.conjugate(),b*wp.conjugate()])
     Q=np.diag([0.,1,1,1])-np.outer(nu,nu.conj())
    assert abs(Q.trace()-2)<1e-8 and np.linalg.norm(Q@Q-Q)<1e-8
    assert np.linalg.eigvalsh(Q@np.diag([f,0,0,-N])@Q)[-1]<1e-8;n+=1
print(n,'replayed full upper/lower comparison projectors across signed pulled-back degrees and critical powers.')
