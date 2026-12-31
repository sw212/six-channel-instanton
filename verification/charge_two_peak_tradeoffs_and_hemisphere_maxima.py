import mpmath as mp
mp.mp.dps=75
def peak(L,alpha,a,phi,d):
 l=mp.exp(-L);c=l**(-alpha);s=mp.findroot(lambda z:mp.sinh(2*z)/(4*z)-c,(alpha*L/2+mp.log(alpha*L)/2,alpha*L/2+mp.log(alpha*L)/2+1))
 D=s+d; qd=2*l*l/(1+mp.sqrt(1+l*l));q=1+qd;th=l*a
 sh=mp.sinh(D);ch=mp.cosh(D);v1,v2=mp.cos(phi),mp.sin(phi);cs=mp.cos(th);sn=mp.sin(th)
 def logpeak(y1,y2):
  I=y1*y1+y2*y2;J=y1*y1;X=1-I;t=mp.sqrt(X)
  M=qd**2*J**2+((-2*q*q+16*q-22)*X+10*q*q-2)*J+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
  den=l*l+I-qd**2*J/4
  B=ch+(cs*t+sn*(v1*y1+v2*y2))*sh
  return mp.log(M)-4*mp.log(den)+4*mp.log(B)
 def eq(y1,y2):return(mp.diff(logpeak,(y1,y2),(1,0)),mp.diff(logpeak,(y1,y2),(0,1)))
 fac=l*l*sn/4;y=mp.findroot(eq,(fac*v1,fac*v2),tol=mp.mpf('1e-62'))
 return logpeak(y[0],y[1])
n=0
for a in (.3,1.7):
 for p in (.07,1.2):
  for dd in (-.6,.12):
   vals=[]
   for L in (5,9,14):
    l=mp.exp(-L);op=peak(L,.85,a,mp.pi/2,dd);val=peak(L,.85,a,mp.mpf(p),dd)
    rat=(val-op)/(mp.mpf(5)/48*l**8*a*a*mp.cos(p)**2);vals.append(float(rat));n+=1
   assert abs(vals[-1]-1)<.0001 and abs(vals[-1]-1)<abs(vals[0]-1)
   print('tilt %.1f azimuth %.2f d %.2f: direct log-peak ratios'% (a,p,dd), ' '.join('%.8f'%v for v in vals))
print(f'{n} high-precision physical peak comparisons using separate two-dimensional stationary solves for each orientation.')

# Physical latitude and two angular coordinates, evaluated before cancellation.
import numpy as np
from scipy.special import roots_jacobi, roots_legendre
from scipy.optimize import brentq
def core(L,alpha):
 l=np.exp(-L); eps=4*np.exp(-(2-alpha)*L); p=1-eps/4
 X,W=roots_legendre(22); U,UW=roots_jacobi(13,.5,.5); UW/=UW.sum()
 V,VW=roots_legendre(9);VW/=VW.sum()
 ends=[0.,l]
 while ends[-1]*2<np.pi/2:ends.append(2*ends[-1])
 ends.append(np.pi/2)
 z=np.concatenate([(u+v+(v-u)*X)/2 for u,v in zip(ends,ends[1:])])[:,None,None]
 wz=np.concatenate([(v-u)*W/2 for u,v in zip(ends,ends[1:])])[:,None,None]
 t,r=np.cos(z),np.sin(z)
 u,v=U[None,:,None],V[None,None,:]; xx=t*t; yy=(r*u)**2
 dq=2*l*l/(1+np.sqrt(1+l*l));q=1+dq
 m=dq*dq*yy**2+(-2*q*q+16*q-22)*xx*yy+(10*q*q-2)*yy+4*xx**2+(2*q*q+16*q+22)*xx+(q+1)**2
 mass=wz*UW[None,:,None]*VW[None,None,:]*r**3*np.exp(p*(np.log(m)-4*np.log1p((r/l)**2*(1-dq*dq*u*u/4))));mass/=mass.sum()
 def value(d,tilt,azimuth,score=False):
  g=(np.cos(azimuth)*u+np.sin(azimuth)*np.sqrt(1-u*u)*v)
  sn=np.sin(l*tilt);co=np.cos(l*tilt); x=t*co+r*g*sn
  # Projection norm remains accurate when 1-x*x would round to zero.
  RR=(t*sn-r*g*co)**2+r*r*(1-g*g)
  sh=np.sinh(d);ch=np.cosh(d)
  ze=.5*np.log1p(sh*sh*RR);zo=np.log(ch+sh*x)-ze
  if score:
   return np.sum(mass*np.exp(-eps*ze)*(-sh*ch*RR*np.cosh(eps*zo)+x*np.sinh(eps*zo))/(1+sh*sh*RR))
  return np.sum(mass*(np.expm1(-eps*ze)+np.exp(-eps*ze)*2*np.sinh(eps*zo/2)**2))
 center=brentq(lambda s:value(s,0,0,True),.45*alpha*L,.8*alpha*L+4,xtol=1e-13);best=value(center,0,0)
 return l,eps,center,lambda d,a,az:(best-value(center+d,a,az))/(eps**2*center),lambda d,a,az:value(center+d,a,az,True)


# Swap the two transverse coordinates before integration: both tiny physical
# and angular contrasts are evaluated analytically, not by subtracting two F's.
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq
def price(L,alpha,tilt,dd):
 lm=np.exp(-L);eps=4*np.exp(-(2-alpha)*L);p=1-eps/4;c=np.exp(alpha*L)
 sc=brentq(lambda v:np.sinh(2*v)/(4*v)-c,1e-8,alpha*L+4)
 d=sc+dd;sh=np.sinh(d);em=np.exp(-d)
 tilt=lm*tilt;co=np.cos(tilt);sn=np.sin(tilt)
 qd=2*lm**2/(1+np.sqrt(1+lm**2));q=1+qd
 z,w=roots_legendre(16);nodes=[0,lm]
 while 2*nodes[-1]<np.pi/2:nodes.append(2*nodes[-1])
 nodes.append(np.pi/2)
 vals=np.concatenate([(a+b+(b-a)*z)*.5 for a,b in zip(nodes,nodes[1:])])[:,None,None]
 wtr=np.concatenate([(b-a)*w*.5 for a,b in zip(nodes,nodes[1:])])[:,None,None]
 st=r=np.sin(vals);t=np.cos(vals); X=t*t
 tx,tw=roots_legendre(8);rad2=(1+tx)[:,None]*.5
 angle=2*np.pi*np.arange(24)/24
 U=rad2*np.cos(angle)**2; V=rad2*np.sin(angle)**2
 du=U-V
 M0=4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
 A=r**2*(8*qd*(q+3)+(2*q*q-16*q+22)*r**2);B=qd**2*r**4
 mv=M0+A*V+B*V**2
 dv=1+(r/lm)**2*(1-qd**2*V/4)
 mass=wtr*r**3*tw[:,None]*np.exp(p*(np.log(mv)-4*np.log(dv)))
 drat=np.log1p(du*(A+B*(U+V))/mv)-4*np.log1p(-qd**2/4*(r/lm)**2*du/dv)
 massdiff=mass*np.expm1(p*drat)
 ans=0.
 for base in [em+sh*(1+t*co),em+sh*(r*r/(1+t)+2*t*np.sin(tilt/2)**2)]:
  beta2=(r*sn*sh/base)**2
  # Exact positive even binomial expansion, bounded omitted factor on checks.
  assert np.max(beta2)<.025
  dif=(1+eps)*du/2;coeff=(1+eps)*.5;divpow=1.
  for j in range(2,13):
   coeff*=((eps+2*j-2)*(eps+2*j-1))/((2*j-1)*2*j)
   divpow*=beta2
   dif=dif+coeff*divpow*(U**j-V**j)
  ans+=np.sum(.25*massdiff*r*r*base**(-eps-2)*dif)
 # ans is (F_parallel-F_orth)/(eps sin²(theta) sinh²D) before normalization.
 return ans/mass.sum()/(lm**4/12)


# Evaluate the angular score by symmetric differences of the cancellation-safe
# physical contrast rather than subtracting full physical scores. Use the
# perpendicular physical curvature and root to test the implicit retuning law.
comp=0
for al in (.65,1.06):
 for aa in (.65,1.6):
  rr=[]
  for L in (16.,27.,39.):
   lm,eps,sc,loss,score=core(L,al);h=-.5*np.log1p(aa*aa/2)
   root=brentq(lambda delta:score(delta,aa,np.pi/2),h-.9,h+.8)
   semi=brentq(lambda v:np.sinh(2*v)/(4*v)-np.exp(al*L),1e-8,al*L+4)
   def gap(d):
    ratio=price(L,al,aa,d+sc-semi)
    return ratio*(np.sin(lm*aa)*np.sinh(sc+d))**2/(12*eps*sc)
   z=.001
   gp=(gap(root+z)-gap(root-z))/(2*z)
   curv=(loss(root+z,aa,np.pi/2)+loss(root-z,aa,np.pi/2)-2*loss(root,aa,np.pi/2))/z**2
   rat=gp/curv/(aa**2*np.exp(2*h)/24)
   rr.append(rat);comp+=1
  assert abs(rr[-1]-1)<.07 and abs(rr[-1]-1)<abs(rr[0]-1)
  print('alpha %.2f tilt %.2f: physical score and curvature retune ratios'%(al,aa),' '.join('%.6f'%r for r in rr))
print(f'{comp} cancellation-safe physical angular score and constrained-curvature comparisons for the retuned log-peak coefficient.')

# Stationarity-eliminated angular derivative at extreme orientations, without
# differencing two nearly identical peak heights. Work on the ellipse itself.
import mpmath as mm
mm.mp.dps=65
from itertools import product
def envelope(L,phi,aa):
 l=mm.exp(-L);D=mm.mpf('.48')*L+mm.log(L)/2;q0=2*l*l/(1+mm.sqrt(1+l*l));q=1+q0;th=l*aa
 co=mm.cos(phi);si=mm.sin(phi)
 def stats(x,y):
  I=x*x+y*y;J=x*x;t=mm.sqrt(1-I);Z=1-I;B=mm.cosh(D)+(mm.cos(th)*t+mm.sin(th)*(co*x+si*y))*mm.sinh(D)
  M=q0**2*J**2+((-2*q*q+16*q-22)*Z+10*q*q-2)*J+4*Z**2+(2*q*q+16*q+22)*Z+(q+1)**2
  d=l*l+I-q0**2*J/4
  fJ=(2*q0**2*J+8*q0*(q+3)+(2*q*q-16*q+22)*I)/M+q0**2/d
  fI=-((-2*q*q+16*q-22)*J+8*Z+2*q*q+16*q+22)/M-4/d
  U=4*mm.sinh(D)/B;H0=U*mm.cos(th)/t-2*fI;H1=H0-2*fJ
  return U,H0,H1,fJ
 def eq(x,y):
  U,H0,H1,_=stats(x,y);return H1*x-U*mm.sin(th)*co,H0*y-U*mm.sin(th)*si
 x,y=mm.findroot(eq,(mm.mpf('0'),mm.mpf('0')))
 U,H0,H1,fJ=stats(x,y);return float((fJ*U**2*mm.sin(th)**2/(H0*H1))/(mm.mpf(5)/48*l**8*aa**2))
n=0
for aa,ph in product([mm.mpf('.9'),mm.mpf('1e-9')],[mm.mpf('1e-12'),mm.pi/2-mm.mpf('1e-11'),mm.mpf('.8')]):
 for L in (12,18):
  assert abs(envelope(L,ph,aa)-1)<.0001;n+=1
print(f'Independent audit: {n} exact-envelope evaluations at extreme azimuths and tilts with normalized positive derivative.')

# Physical latitude and two angular coordinates, evaluated before cancellation.
import numpy as np
from scipy.special import roots_jacobi, roots_legendre
from scipy.optimize import brentq
def core(L,alpha):
 l=np.exp(-L); eps=4*np.exp(-(2-alpha)*L); p=1-eps/4
 X,W=roots_legendre(22); U,UW=roots_jacobi(13,.5,.5); UW/=UW.sum()
 V,VW=roots_legendre(9);VW/=VW.sum()
 ends=[0.,l]
 while ends[-1]*2<np.pi/2:ends.append(2*ends[-1])
 ends.append(np.pi/2)
 z=np.concatenate([(u+v+(v-u)*X)/2 for u,v in zip(ends,ends[1:])])[:,None,None]
 wz=np.concatenate([(v-u)*W/2 for u,v in zip(ends,ends[1:])])[:,None,None]
 t,r=np.cos(z),np.sin(z)
 u,v=U[None,:,None],V[None,None,:]; xx=t*t; yy=(r*u)**2
 dq=2*l*l/(1+np.sqrt(1+l*l));q=1+dq
 m=dq*dq*yy**2+(-2*q*q+16*q-22)*xx*yy+(10*q*q-2)*yy+4*xx**2+(2*q*q+16*q+22)*xx+(q+1)**2
 mass=wz*UW[None,:,None]*VW[None,None,:]*r**3*np.exp(p*(np.log(m)-4*np.log1p((r/l)**2*(1-dq*dq*u*u/4))));mass/=mass.sum()
 def value(d,tilt,azimuth,score=False):
  g=(np.cos(azimuth)*u+np.sin(azimuth)*np.sqrt(1-u*u)*v)
  sn=np.sin(l*tilt);co=np.cos(l*tilt); x=t*co+r*g*sn
  # Projection norm remains accurate when 1-x*x would round to zero.
  RR=(t*sn-r*g*co)**2+r*r*(1-g*g)
  sh=np.sinh(d);ch=np.cosh(d)
  ze=.5*np.log1p(sh*sh*RR);zo=np.log(ch+sh*x)-ze
  if score:
   return np.sum(mass*np.exp(-eps*ze)*(-sh*ch*RR*np.cosh(eps*zo)+x*np.sinh(eps*zo))/(1+sh*sh*RR))
  return np.sum(mass*(np.expm1(-eps*ze)+np.exp(-eps*ze)*2*np.sinh(eps*zo/2)**2))
 center=brentq(lambda s:value(s,0,0,True),.45*alpha*L,.8*alpha*L+4,xtol=1e-13);best=value(center,0,0)
 return l,eps,center,lambda d,a,az:(best-value(center+d,a,az))/(eps**2*center),lambda d,a,az:value(center+d,a,az,True)


# Swap the two transverse coordinates before integration: both tiny physical
# and angular contrasts are evaluated analytically, not by subtracting two F's.
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq
def price(L,alpha,tilt,dd):
 lm=np.exp(-L);eps=4*np.exp(-(2-alpha)*L);p=1-eps/4;c=np.exp(alpha*L)
 sc=brentq(lambda v:np.sinh(2*v)/(4*v)-c,1e-8,alpha*L+4)
 d=sc+dd;sh=np.sinh(d);em=np.exp(-d)
 tilt=lm*tilt;co=np.cos(tilt);sn=np.sin(tilt)
 qd=2*lm**2/(1+np.sqrt(1+lm**2));q=1+qd
 z,w=roots_legendre(16);nodes=[0,lm]
 while 2*nodes[-1]<np.pi/2:nodes.append(2*nodes[-1])
 nodes.append(np.pi/2)
 vals=np.concatenate([(a+b+(b-a)*z)*.5 for a,b in zip(nodes,nodes[1:])])[:,None,None]
 wtr=np.concatenate([(b-a)*w*.5 for a,b in zip(nodes,nodes[1:])])[:,None,None]
 st=r=np.sin(vals);t=np.cos(vals); X=t*t
 tx,tw=roots_legendre(8);rad2=(1+tx)[:,None]*.5
 angle=2*np.pi*np.arange(24)/24
 U=rad2*np.cos(angle)**2; V=rad2*np.sin(angle)**2
 du=U-V
 M0=4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
 A=r**2*(8*qd*(q+3)+(2*q*q-16*q+22)*r**2);B=qd**2*r**4
 mv=M0+A*V+B*V**2
 dv=1+(r/lm)**2*(1-qd**2*V/4)
 mass=wtr*r**3*tw[:,None]*np.exp(p*(np.log(mv)-4*np.log(dv)))
 drat=np.log1p(du*(A+B*(U+V))/mv)-4*np.log1p(-qd**2/4*(r/lm)**2*du/dv)
 massdiff=mass*np.expm1(p*drat)
 ans=0.
 for base in [em+sh*(1+t*co),em+sh*(r*r/(1+t)+2*t*np.sin(tilt/2)**2)]:
  beta2=(r*sn*sh/base)**2
  # Exact positive even binomial expansion, bounded omitted factor on checks.
  assert np.max(beta2)<.025
  dif=(1+eps)*du/2;coeff=(1+eps)*.5;divpow=1.
  for j in range(2,13):
   coeff*=((eps+2*j-2)*(eps+2*j-1))/((2*j-1)*2*j)
   divpow*=beta2
   dif=dif+coeff*divpow*(U**j-V**j)
  ans+=np.sum(.25*massdiff*r*r*base**(-eps-2)*dif)
 # ans is (F_parallel-F_orth)/(eps sin²(theta) sinh²D) before normalization.
 return ans/mass.sum()/(lm**4/12)


# The perpendicular optimum is the actual physical score root. Its exact
# identity F'=0 makes the integral of its second derivative a stable
# comparison even if the requested alpha displacement is below machine
# resolution on the unscaled score. The angular gain uses the physical
# coordinate-swap contrast; no two nearly equal absolute moments are subtracted.
GX,GW=roots_legendre(3)
n=0
for al in (.72,1.2):
 for aa in (.6,1.45):
  for L in (13.,27.):
   lm,eps,s,loss,score=core(L,al);h=-.5*np.log1p(aa*aa/2);c=np.exp(2*h)/24
   center=brentq(lambda d:score(d,aa,np.pi/2),h-.7,h+.7,xtol=2e-13)
   semi=brentq(lambda v:np.sinh(2*v)/(4*v)-np.exp(al*L),1e-8,al*L+4)
   tau=lm**2*aa
   def difference(rho):
    d=center+tau*rho;step=.0004;curv=0.
    for x0,wt in zip(GX,GW):
     v=.5*(x0+1)*rho;dv=center+tau*v
     curvature=(score(dv+step,aa,np.pi/2)-score(dv-step,aa,np.pi/2))/(2*step*eps*s)
     curv+=.25*rho**2*(1-x0)*wt*curvature
    above=price(L,al,aa,s-semi+d)*(np.sin(lm*aa)*np.sinh(s+d))**2/(12*eps*s*aa**2)
    return above+curv
   for coef in (0.,.3):
    if not difference(0)>coef*c:raise AssertionError
    rr=brentq(lambda v:difference(v)-coef*c,-1.6,0.,xtol=2e-10)
    ratio=-rr/np.sqrt(c*(1-coef))
    assert .87<ratio<1.18
    print('alpha %.2f tilt %.2f L %.0f budget/c %.1f: scaled lower-root ratio %.8f'%(al,aa,L,coef,ratio))
    n+=1
print(f'{n} cancellation-safe equal-or-raised-moment boundary calibrations by physical angular contrast and radial Hessian quadrature.')

# Independent numerical solution on constant *physical* peak: constrain the
# full 2-D stationary problem and rapidity simultaneously, with no envelope input.
import mpmath as mc
mc.mp.dps=73
def coupled(L,t,a):
 l=mc.exp(-L);D0=L/2+mc.log(L)/2;th=l*a;q0=2*l*l/(1+mc.sqrt(1+l*l));q=1+q0
 def peak0(x,y,D,t):
  R=x*x+y*y;X=1-R;Y=x*x
  M=q0*q0*Y*Y+((-2*q*q+16*q-22)*X+10*q*q-2)*Y+4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
  B=mc.cosh(D)+(mc.cos(th)*mc.sqrt(X)+mc.sin(th)*(mc.sqrt(t)*x+mc.sqrt(1-t)*y))*mc.sinh(D)
  return mc.log(M)-4*mc.log(l*l+R-q0*q0*Y/4)+4*mc.log(B)
 def XY(x,y,D,t):return [mc.diff(lambda s:peak0(s,y,D,t),x),mc.diff(lambda s:peak0(x,s,D,t),y)]
 x0,y0=mc.findroot(lambda x,y:XY(x,y,D0,0),(0,l*l*th/4))
 ref=peak0(x0,y0,D0,0)
 x,y,D=mc.findroot(lambda x,y,D:tuple(XY(x,y,D,t)+[peak0(x,y,D,t)-ref]),(0,0,D0),tol=mc.mpf('1e-66'))
 return float((D-D0)/(-mc.mpf(5)/192*l**8*a*a*t))
n=0
for L in (7,11):
 for t in (mc.mpf('0.013'),mc.mpf('.78'),mc.mpf('1')):
  r=coupled(L,t,mc.mpf('.8')); assert abs(r-1)<.005;n+=1
print(f'Independent audit: {n} high-precision, constant-physical-peak three-variable comparisons; no separate-optimum substitution.')

# Physical latitude and two angular coordinates, evaluated before cancellation.
import numpy as np
from scipy.special import roots_jacobi, roots_legendre
from scipy.optimize import brentq
def core(L,alpha):
 l=np.exp(-L); eps=4*np.exp(-(2-alpha)*L); p=1-eps/4
 X,W=roots_legendre(22); U,UW=roots_jacobi(13,.5,.5); UW/=UW.sum()
 V,VW=roots_legendre(9);VW/=VW.sum()
 ends=[0.,l]
 while ends[-1]*2<np.pi/2:ends.append(2*ends[-1])
 ends.append(np.pi/2)
 z=np.concatenate([(u+v+(v-u)*X)/2 for u,v in zip(ends,ends[1:])])[:,None,None]
 wz=np.concatenate([(v-u)*W/2 for u,v in zip(ends,ends[1:])])[:,None,None]
 t,r=np.cos(z),np.sin(z)
 u,v=U[None,:,None],V[None,None,:]; xx=t*t; yy=(r*u)**2
 dq=2*l*l/(1+np.sqrt(1+l*l));q=1+dq
 m=dq*dq*yy**2+(-2*q*q+16*q-22)*xx*yy+(10*q*q-2)*yy+4*xx**2+(2*q*q+16*q+22)*xx+(q+1)**2
 mass=wz*UW[None,:,None]*VW[None,None,:]*r**3*np.exp(p*(np.log(m)-4*np.log1p((r/l)**2*(1-dq*dq*u*u/4))));mass/=mass.sum()
 def value(d,tilt,azimuth,score=False):
  g=(np.cos(azimuth)*u+np.sin(azimuth)*np.sqrt(1-u*u)*v)
  sn=np.sin(l*tilt);co=np.cos(l*tilt); x=t*co+r*g*sn
  # Projection norm remains accurate when 1-x*x would round to zero.
  RR=(t*sn-r*g*co)**2+r*r*(1-g*g)
  sh=np.sinh(d);ch=np.cosh(d)
  ze=.5*np.log1p(sh*sh*RR);zo=np.log(ch+sh*x)-ze
  if score:
   return np.sum(mass*np.exp(-eps*ze)*(-sh*ch*RR*np.cosh(eps*zo)+x*np.sinh(eps*zo))/(1+sh*sh*RR))
  return np.sum(mass*(np.expm1(-eps*ze)+np.exp(-eps*ze)*2*np.sinh(eps*zo/2)**2))
 center=brentq(lambda s:value(s,0,0,True),.45*alpha*L,.8*alpha*L+4,xtol=1e-13);best=value(center,0,0)
 return l,eps,center,lambda d,a,az:(best-value(center+d,a,az))/(eps**2*center),lambda d,a,az:value(center+d,a,az,True)


# Swap the two transverse coordinates before integration: both tiny physical
# and angular contrasts are evaluated analytically, not by subtracting two F's.
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq
def price(L,alpha,tilt,dd):
 lm=np.exp(-L);eps=4*np.exp(-(2-alpha)*L);p=1-eps/4;c=np.exp(alpha*L)
 sc=brentq(lambda v:np.sinh(2*v)/(4*v)-c,1e-8,alpha*L+4)
 d=sc+dd;sh=np.sinh(d);em=np.exp(-d)
 tilt=lm*tilt;co=np.cos(tilt);sn=np.sin(tilt)
 qd=2*lm**2/(1+np.sqrt(1+lm**2));q=1+qd
 z,w=roots_legendre(16);nodes=[0,lm]
 while 2*nodes[-1]<np.pi/2:nodes.append(2*nodes[-1])
 nodes.append(np.pi/2)
 vals=np.concatenate([(a+b+(b-a)*z)*.5 for a,b in zip(nodes,nodes[1:])])[:,None,None]
 wtr=np.concatenate([(b-a)*w*.5 for a,b in zip(nodes,nodes[1:])])[:,None,None]
 st=r=np.sin(vals);t=np.cos(vals); X=t*t
 tx,tw=roots_legendre(8);rad2=(1+tx)[:,None]*.5
 angle=2*np.pi*np.arange(24)/24
 U=rad2*np.cos(angle)**2; V=rad2*np.sin(angle)**2
 du=U-V
 M0=4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
 A=r**2*(8*qd*(q+3)+(2*q*q-16*q+22)*r**2);B=qd**2*r**4
 mv=M0+A*V+B*V**2
 dv=1+(r/lm)**2*(1-qd**2*V/4)
 mass=wtr*r**3*tw[:,None]*np.exp(p*(np.log(mv)-4*np.log(dv)))
 drat=np.log1p(du*(A+B*(U+V))/mv)-4*np.log1p(-qd**2/4*(r/lm)**2*du/dv)
 massdiff=mass*np.expm1(p*drat)
 ans=0.
 for base in [em+sh*(1+t*co),em+sh*(r*r/(1+t)+2*t*np.sin(tilt/2)**2)]:
  beta2=(r*sn*sh/base)**2
  # Exact positive even binomial expansion, bounded omitted factor on checks.
  assert np.max(beta2)<.025
  dif=(1+eps)*du/2;coeff=(1+eps)*.5;divpow=1.
  for j in range(2,13):
   coeff*=((eps+2*j-2)*(eps+2*j-1))/((2*j-1)*2*j)
   divpow*=beta2
   dif=dif+coeff*divpow*(U**j-V**j)
  ans+=np.sum(.25*massdiff*r*r*base**(-eps-2)*dif)
 # ans is (F_parallel-F_orth)/(eps sin²(theta) sinh²D) before normalization.
 return ans/mass.sum()/(lm**4/12)


# Compare the exact positive coordinate-swapped moment difference at both
# physical optimizing rapidities against the moving tangent threshold.
from scipy.special import lambertw
n=0
for al in (.65,1.1):
 for aa in (.7,1.6,2.4):
  h=-.5*np.log1p(aa*aa/2);cc=np.exp(2*h)/24
  worst=[]
  for L in (24.,38.,53.):
   lm,eps,s,loss,score=core(L,al);A=1+aa**2/2
   dw=-s-.5*lambertw(-2*s*A*np.exp(-2*s),-1).real
   semi=brentq(lambda v:np.sinh(2*v)/(4*v)-np.exp(al*L),1e-8,al*L+4)
   vals=[]
   for ph in (0.,np.pi/2):
    d=brentq(lambda d:score(d,aa,ph),h-.7,h+.7)
    g=price(L,al,aa,s-semi+d)*(np.sin(lm*aa)*np.sinh(s+d))**2/(12*eps*s*aa*aa)
    vals.append(g)
   err=max(abs(v/cc-(1+dw/s)) for v in vals)
   if L>=38:
    assert max(vals)<cc*(1+h/s)<cc
   assert err<3e-5
   worst.append(err);n+=len(vals)
  print('alpha %.2f tilt %.1f: Lambert top-budget quotient errors'% (al,aa),' '.join('%.2g'%v for v in worst))
print(f'{n} positive physical two-sided upper/lower retuning comparisons at the moving maximum budget, with equality and first-layer exclusion checks.')

# Verify the resolved tangent threshold against the stable score without
# Lambert W, including the second subleading sign, and exact annular tails.
import mpmath as mh
mh.mp.dps=52; n=0
for a in map(mh.mpf,('.21','.83','1.8')):
 h=-mh.log(1+a*a/2)/2;c=mh.exp(2*h)/24
 for s in map(mh.mpf,('16','55','132','900')):
  d=mh.findroot(lambda x:2*(x-h)-mh.log1p(x/s),h);k=mh.exp(2*d)/24
  assert k<c*(1+h/s)<c
  assert abs((k/c-1-h/s)*s**2/(h/2)-1)<.15;n+=1
for gamma in (.02,.07,.095):
 for L in (20,40,90,155):
  u=mh.exp(-L*gamma)
  mass=mh.quad(lambda v:v/(3*(1+v*v)**2),[0,u])+mh.quad(lambda v:v/(3*(1+v*v)**2),[1/u,mh.inf])
  assert abs(mass-u*u/(3*(1+u*u)))<mh.mpf('1e-45');n+=1
print(f'Independent audit: {n} tangent-budget coefficient and exact discarded intermediate-annulus mass checks.')

# Independent high-precision physical optimization on the two signed charts.
import mpmath as m
m.mp.dps=66
def audit_hem(L,qtilt,al,sign):
 l=m.exp(-L);theta=l*qtilt; D=al*L/2+m.log(L)/2; sh=m.sinh(D); ch=m.cosh(D); bet=l*l*m.exp(2*D)
 dq=2*l*l/(1+m.sqrt(1+l*l));q=1+dq;co=m.cos(theta);si=m.sin(theta)
 # u mixed between distinguished line and its orthogonal complement.
 u=(m.mpf(3)/5,m.mpf(4)/5)
 def B(x,y): return ch+sh*(sign*co*m.sqrt(1-x*x-y*y)+si*(u[0]*x+u[1]*y))
 def rho(x,y):
  x=l*x;y=l*y;I=x*x+y*y;Y=x*x;X=1-I
  M=dq**2*Y**2+((-2*q*q+16*q-22)*X+10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
  return m.log(M)-4*m.log1p((I-dq*dq*Y/4)/l**2)+4*m.log(B(x,y))
 gx=lambda x,y:m.diff(lambda z:rho(z,y),x)
 gy=lambda x,y:m.diff(lambda z:rho(x,z),y)
 x,y=m.findroot(lambda x,y:(gx(x,y),gy(x,y)),(0,0),tol=m.mpf('1e-57'))
 norm=m.sqrt(x*x+y*y); g=4*l*sh*si/B(0,0)
 assert abs(norm/(g/8)-1)<.022
 assert abs((rho(x,y)-rho(0,0))/(g*g/16)-1)<.022
 # Image computed by projecting the boosted null vector, independently of formula.
 p=(sign,0,0);v=(sign*m.sqrt(1-l*l*norm**2),l*x,l*y);n=(co,si*u[0],si*u[1])
 dot=lambda v,w:sum(i*j for i,j in zip(v,w))
 def trans(v):
  h=dot(v,n);return [(w+((ch-1)*h+sh)*w0)/(ch+sh*h) for w,w0 in zip(v,n)]
 sq=lambda v,w:sum((i-j)**2 for i,j in zip(v,w))
 actual=sq(trans(v),trans(p));exact=sq(v,p)/(B(l*x,l*y)*B(0,0))
 assert abs(actual/exact-1)<m.mpf('1e-28')
for L in (11,17):
 for al in (m.mpf('.7'),m.mpf('1.02')):
  for tilt in (m.mpf('.4'),m.mpf('.00017')):
   for sign in (-1,1):audit_hem(L,tilt,al,sign)
print('16 mixed-azimuth high-precision physical strong/weak peak solves; 16 exact-pole recenter gains and 16 directly transformed Lorentz-chord checks.')
