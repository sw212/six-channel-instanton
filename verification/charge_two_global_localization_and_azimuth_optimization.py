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

n=0;previous={}
for alpha in (.65,1.16):
 for L in (20.,38.):
  lm,eps,sc,loss,score=core(L,alpha)
  for az in (0.,.73):
   for a in (0.,.7,1.8,3.):
    h=-.5*np.log1p(a*a/2)
    d=brentq(lambda d:score(d,a,az),h-.8,h+.8,xtol=3e-12)
    assert abs(h-d)<.12
    assert abs(loss(d,a,az)-.5*np.log1p(a*a/2))<.07
    z=.01;curv=(loss(d+z,a,az)+loss(d-z,a,az)-2*loss(d,a,az))/z**2
    assert .5<curv<3.
    if L==38.:
     assert abs(curv-2)<previous[alpha,a,az] and abs(curv-2)<.22
    previous[alpha,a,az]=abs(curv-2)
    assert loss(d-2.,a,az)>loss(d,a,az) and loss(d+2.,a,az)>loss(d,a,az)
    n+=1
print(f'{n} constrained physical score roots with scaled curvature, finite radial departures, and optimized loss; two physical core scales and two tilt azimuths per exponent.')

# Independent checks from the compact S4 one-coordinate law and physical
# regret at the extremal angular budget, not on a synthetic Gaussian core.
from scipy.integrate import quad
nc=nt=0
for t in np.geomspace(1e-4,.97,33):
 cc=quad(lambda x:.75*(1-x)*(1+x),-1.,-1+t)[0]
 assert abs(cc/(.75*t*t-.25*t**3)-1)<1e-11
 nc+=1
for al in (.61,1.12):
 l,eps,s,loss,score=core(32.,al)
 for K in (.025,.22,.65):
  a=np.sqrt(2*np.expm1(2*K))
  for phi in (.14,.9):
   d=brentq(lambda d:score(d,a,phi),-K-.65,-K+.65)
   assert abs(loss(d,a,phi)-K)<.03 and abs(d+K)<.055
   nt+=1
print(f'Independent localization audit: {nc} exact round-cap mass checks and {nt} physical optimal-tilt budget boundary points.')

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


from scipy.special import lambertw
nt=0
for al in (.65,1.16):
 for L in (16.,28.):
  lm,eps,sc,loss,score=core(L,al)
  worst=0.
  for a in (.5,1.4,3.):
   A=1+a*a/2;h=-.5*np.log(A);dw=-sc-.5*lambertw(-2*sc*A*np.exp(-2*sc),-1).real
   assert abs(A*np.exp(2*dw)-1-dw/sc)<2e-13
   for az in (.2,1.1):
    exact=brentq(lambda d:score(d,a,az),h-.8,h+.8,xtol=3e-12)
    assert abs(exact-dw)<abs(exact-h)
    for d in (dw,-.3,.31):
     g=(A*np.exp(2*d)-1)/2-d
     aerr=abs(sc*loss(d,a,az)-(sc*g-d*d/2))
     worst=max(worst,aerr)
     if L==28:assert aerr<.006,(aerr,al,a)
     nt+=1
  print('alpha %.2f L %.0f: worst absolute corrected profile error in epsilon squared units %.5g'%(al,L,worst))
print(f'{nt} physical corrected-profile values plus 24 direct constrained root-versus-Lambert comparisons.')

# Independent bounded root by scalar bisection, no Lambert evaluator; verify
# differentiated profile and the minimized value coefficients at large s.
import mpmath as mp
mp.mp.dps=70;ct=0
for aa in ('1.01','1.8','4.9'):
 A0=mp.mpf(aa);h0=-mp.log(A0)/2
 for ss in (40,80,160,320,640):
  s0=mp.mpf(ss)
  def eq(v):return A0*mp.exp(2*v)-1-v/s0
  x0=h0-1;x1=h0+1
  for _ in range(180):
   v=(x0+x1)/2
   if eq(v)>0:x1=v
   else:x0=v
  d=(x0+x1)/2; regret=s0*((A0*mp.exp(2*d)-1)/2-d)-d*d/2
  assert abs(d-h0-h0/(2*s0)-(h0-h0*h0)/(4*s0**2))*s0**3<3
  assert abs(regret+s0*h0+h0*h0/2+h0*h0/(4*s0))*s0**2<2
  curv=2*s0*A0*mp.exp(2*d)-1
  assert abs(curv-2*s0-2*d+1)<mp.mpf('1e-45')
  ct+=1
print(f'Independent inverse-rapidity audit: {ct} high-precision bracketed bounded roots, optimized values and exact score curvatures.')

import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import minimize_scalar
# Independent direct sphere check: radius squared of the projection of a uniform
# S3 onto a two-plane is uniform; the two-plane angle is uniform.
x,w=roots_legendre(36); ts=np.sqrt((1+x)/2)[:,None]; wt=w[:,None]/2
s=np.arange(480)*2*np.pi/480; co=np.cos(s)
count=0;peaks=0
for lm in [.16,.56]:
 q=2*np.sqrt(1+lm*lm)-1
 for T in [-.87,.1,.8]:
  r=np.sqrt(1-T*T);X=T*T
  def dens(z):
   Y=r*r*z*z
   M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
   return M/(lm*lm+r*r-(q-1)**2*Y/4)**4
  E=dens(ts*co);d=.93;th=.57; b0=np.cosh(d)+T*np.cos(th)*np.sinh(d);b1=r*np.sin(th)*np.sinh(d)
  angles=np.linspace(0,np.pi/2,9)
  for p in [0.,.25,.88,1.,1.16,1.25,1.8]:
   vals=[]
   for az in angles:
    B=b0+b1*ts*np.cos(s-az)
    v=B**(-4)*np.log(E) if p==0 else E**p*B**(4*(p-1))
    vals.append(np.sum(wt*v)/len(s))
   vv=np.array(vals)/np.mean(vals)
   if p in (1.,1.25):assert np.ptp(vv)<3e-14
   elif 1<p<1.25:assert np.min(np.diff(vv))>0
   else:assert np.max(np.diff(vv))<0
   count+=1
  def peak(az):
   def val(t):return dens(np.cos(t))*(b0+b1*np.cos(az-t))**4
   if az==0:return val(0)
   out=minimize_scalar(lambda t:-val(t),bounds=(0,az),method='bounded')
   return max(val(0),val(az),-out.fun)
  assert max(np.diff([peak(a) for a in angles]))<0
  peaks+=1
print(f'{count} exact physical latitude/azimuth moment-order sweeps across the two transition powers and entropy, plus {peaks} latitude peak-order sweeps.')

# Direct rotated-coordinate integration: S4 latitude, uniform S3 first
# coordinate with semicircle law, uniform S2 second relative coordinate.
from scipy.special import roots_jacobi
X1,W1=roots_jacobi(31,.5,.5);X2,W2=roots_legendre(25);s1=X1[:,None];s2=np.sqrt(1-s1*s1)*X2[None,:];ww=W1[:,None]*W2
sweep=0;deg=0
for d0,theta in ((.31,.23),(1.15,.76)):
 for T0 in (-.62,.43):
  l=.29;q=2*np.sqrt(1+l*l)-1;r=np.sqrt(1-T0*T0);X=T0*T0;Y=(r*s1)**2
  M=(q-1)**2*Y*Y+((-2*q*q+16*q-22)*X+10*q*q-2)*Y+4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
  E=M/(l*l+r*r-(q-1)**2*Y/4)**4
  for pow0 in (.13,.7,1.,1.09,1.25,1.91):
   vv=[]
   for ph in np.linspace(.02,1.54,8):
    Bs=np.cosh(d0)+np.sinh(d0)*(T0*np.cos(theta)+r*np.sin(theta)*(s1*np.cos(ph)+s2*np.sin(ph)))
    vv.append(np.sum(ww*E**pow0*Bs**(4*(pow0-1))))
   if pow0 in (1,1.25):
    assert np.ptp(vv)<2e-14*np.mean(vv);deg+=1
   else:
    assert np.all(np.diff(vv)*(1 if 1<pow0<1.25 else -1)>0);sweep+=1
print(f'Independent angular-order audit: {sweep} semicircle-conditioned strict sweeps and {deg} exactly flat power checks.')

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
checks=0
for a in (.55,1.2):
 for tilt in (.7,1.8):
  for dd in (-.35,.25):
   rr=np.array([price(L,a,tilt,dd) for L in (16.,28.,40.)])
   assert abs(rr[-1]-1)<.001 and abs(rr[-1]-1)<abs(rr[0]-1)
   print('alpha %.2f tilt %.1f d %.2f: aligned-minus-orthogonal price ratios: %s'%(a,tilt,dd,' '.join('%.8f'%v for v in rr)))
   checks+=len(rr)
print(f'{checks} cancellation-safe physical azimuth contrasts, controlling both physical and kernel coordinate differences before summation.')

# A different reduction at p=1 in the angular numerator: Dirichlet moments
# give the contrast exactly to first angular order; integrate negative-pole
# annulus in its intrinsic v coordinate, comparing the universal cumulative
# coefficient with a truncated physical integral (no azimuth subtraction).
from scipy.integrate import quad
ann=0
for L in (15,22,30):
 ll=np.exp(-L);b=.8;dd=brentq(lambda s:np.sinh(2*s)/(4*s)-ll**(-b),.36*b*L,.81*b*L)
 qd=2*ll**2/(1+np.sqrt(1+ll*ll));q=1+qd; em=np.exp(-dd);sh=np.sinh(dd)
 def scaled(v):
  r=2*em*v; T=np.sqrt(1-r*r);X=T*T;M=4*X*X+(2*q*q+16*q+22)*X+(q+1)**2;Mp=4+(2*q*q+16*q+22)+(q+1)**2
  Ar=r*r*(8*qd*(q+3)+(2*q*q-16*q+22)*r*r)/M
  base=em+sh*r*r/(1+T)
  return (6*(M/Mp)*r**5/(ll*ll+r*r)**4/T)*(Ar/12)*base**-2*(2*em)
 for a,bv in ((.25,1.),(1.,2.),(.5,3.)):
  obs=quad(scaled,a,bv)[0]
  target=(1/(1+a*a)-1/(1+bv*bv))/6
  assert abs(obs/target-1)<(1e-4 if L>=22 else .025)
  ann+=1
print(f'Independent coefficient audit: {ann} positive rescaled annulus integrals against the analytic partial mass law.')
