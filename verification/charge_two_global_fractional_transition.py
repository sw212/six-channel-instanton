# 06V-XLIX: A single optimized law through the critical half power
# Stable core gauge computations from the original balanced curvature,
# not from a two-template mixture. Integrate centering deficit and
# opposite-hemisphere moment separately even for microscopic corrections.
from math import exp,log
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_jacobi
n,w=roots_jacobi(28,.5,.5);w/=sum(w)
B=(8*n*n-2)/3
def avg_minus1(y,p):
 # Subtract the first angular harmonic symbolically; its mean vanishes.
 t=y**4;u=B*t+t*t
 if t<1e-4:return p*t*t+.5*p*(p-1)*(w@(u*u))+(p*(p-1)*(p-2)/6)*(w@(u**3))
 return w@np.expm1(p*np.log1p(u))
def coeff(p):
 q=lambda y:avg_minus1(y,p)
 base=12*quad(lambda y:q(y)/y**5,0,1,epsabs=1e-12)[0]
 if p==.5:return base-9+12*quad(lambda y:q(y)/y,0,1,epsabs=1e-12)[0]
 return base-3+12/(4-8*p)+12*quad(lambda y:y**(3-8*p)*q(y),0,1,epsabs=1e-12)[0]
def lc(s):return np.logaddexp(s,-s)-log(2)
def actual(L,p):
 k=exp(-L);lam=2*k;H=L+k*k;h=exp(-H)
 q=1+2*lam**2/(1+np.sqrt(1+lam*lam))
 def lf(s):
  z=s-H; r2=exp(-2*lc(z));X=1-r2;Y=r2*n*n
  M=(q-1)**2*Y*Y+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
  hh=lam*lam+r2-(q-1)**2*Y/4
  return log(4*(q+1)**2/(3*(q+3)**2))+4*log(lam)+np.log(M)-4*np.log(hh)+4*(lc(s)-lc(z))
 def near(s):
  u=lf(s);dd=p*np.expm1(u)-np.expm1(p*u)
  return .75*exp(-4*lc(s)+4*L)*(w@dd)
 nearI=quad(near,-22,H,points=[0,H/2],epsabs=1e-8,epsrel=2e-7)[0]
 c=1/(1+h*h);nearI+=(1-p)*(1+2*c)/(1+h*h)**2*(h/k)**4
 def far(t):
  y=exp(t);y2=y*y
  return 12*y**4/(h*h+y2)**(4*p)/(1+h*h*y2)**(4*(1-p))*(w@np.exp(p*lf(t+H)))*(h/k)**4
 farI=quad(far,-22-H,0,points=[-H,-.5*H],epsabs=1e-8,epsrel=1e-8)[0]
 return farI-nearI-(12*L if p==.5 else 0)

# Direct full-density checks subtract the exact singular integral, not
# a fit to the total or the balanced-chart moment.
import math
def finite_B(p):return -3+12*quad(lambda y:avg_minus1(y,p)*(y**-5+y**(3-8*p)),0,1,epsabs=2e-12)[0]
def C(L,d):
 a=math.exp(-2*L);b=1+a
 t1=(2*L+math.log1p(a)) if d==0 else math.exp(-d*math.log1p(a))*math.expm1(d*(2*L+math.log1p(a)))/d
 t2=a*(2*L+math.log1p(a)) if d==-1 else (math.exp(2*d*L)-a*b**(-1-d))/(1+d)
 return .5*(t1-t2)
for p in (.24,.25,.42,.5,.54,.61,.67):
 err=[]
 for L in (3.,5.,7.):
  obs=actual(L,p)+(12*L if p==.5 else 0)
  err.append(abs(obs-12*C(L,4*p-2)-finite_B(p)))
 assert err[-1]<err[0] and err[-1]<.18,(p,err)
 print('fixed p %.2f: final two-term remainder/k^4 = %.6f'%(p,err[-1]))
for eta in (-1.4,-.3,0.,.3,1.4):
 ds=[]
 for L in (3.,5.,7.):
  p=.5+eta/(8*L)
  obs=actual(L,p)+(12*L if p==.5 else 0)
  ds.append(abs(obs-12*C(L,4*p-2)-finite_B(p)))
 assert ds[-1]<.03 and ds[-1]<ds[0]
 print('eta %.2f: exact singular subtraction, final remainder/k^4 = %.6f'%(eta,ds[-1]))
print('36 physical corrected-center comparisons across fixed and moving powers; optimization justified analytically.')

# Integrate the singular model directly on a log grid independently of
# its closed antiderivative, then compare also at the removable powers.
rr,ww=np.polynomial.legendre.leggauss(64)
counter=0
for LL in (2.5,8.,17.,24.):
 for dd in (-1.23,-1.,-.31,-.00001,0.,.00001,.23,.7,.996):
  cuts=sorted(set((-80.-LL,-LL-2.,-LL,-LL+2.,0.)))
  val=0
  for lo,hi in zip(cuts,cuts[1:]):
   t=.5*((hi-lo)*rr+hi+lo)
   val+=.5*(hi-lo)*sum(ww*np.exp(4*t-(2+dd)*np.logaddexp(-2*LL,2*t)))
  assert abs(val-C(LL,dd))<4e-11*max(1,val),(LL,dd,val,C(LL,dd))
  counter+=1
print('%d independent singular-integral evaluations, including both removable powers and near-critical detuning.'%counter)


# 06V-L: Global symmetry breaking at the squared-core fractional-moment scale
# Independent normalized moment quadrature from the original balanced
# polynomial. Integrals are over a hemisphere with reflection for T.
import math
import numpy as np
from scipy.special import roots_jacobi,roots_legendre
from scipy.optimize import brentq
u,wu=roots_jacobi(20,.5,.5);wu/=wu.sum()
n,wn=roots_legendre(90)
def core(l):
 k=l/2;L=math.log(1/k);q=1+2*l*l/(1+math.sqrt(1+l*l))
 t=np.concatenate([.5*(bb+aa)+.5*(bb-aa)*n for aa,bb in ((-21.,-2.),(-2.,2.),(2.,L))])
 dt=np.concatenate([.5*(bb-aa)*wn for aa,bb in ((-21.,-2.),(-2.,2.),(2.,L))])
 R=np.exp(t);zz=(k*R)**2;v=R/(1+zz)
 r2=(l*v)**2;X=1-r2[:,None];Y=r2[:,None]*u**2
 M=(q-1)**2*Y*Y+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 h=1+v[:,None]**2*(1-(q-1)**2*u**2/4)
 le=np.log(M)-4*np.log(h)
 mass=(dt*R**4/(1+zz)**4)[:,None]*wu
 def at(p):
  w=mass*np.exp(p*le);w/=w.sum()
  m=(w*r2[:,None]).sum();m4=(w*r2[:,None]**2).sum()
  return m,m4,w
 def bracket(c):
  g=-4*c*l*l;m,_,_=at(1-c*l*l)
  return m+g*(1-m)
 cc=brentq(bracket,.39,.7,xtol=7e-15)
 g=-4*cc*l*l;m,m4,w=at(1+g/4);t2=1-m;t4=1-2*m+m4
 # Taylor coefficient at degree 4 in rapidity.
 a4=(g+g*(g-1)*(3+4*t2)+6*g*(g-1)*(g-2)*t2+g*(g-1)*(g-2)*(g-3)*t4)/24
 gains=[]
 for c in (.28,.5,.81):
  gg=-4*c*l*l;m,_,w=at(1+gg/4)
  tr=[(w*Y).sum(),(w*(r2[:,None]-Y)).sum()/3]
  assert max(abs(gg*(1+(gg-1)*mm)/l**2+4*c) for mm in tr)<.03
  for r in (.35,.8,1.23):
   a=math.sinh(r);h=math.cosh(r);T=np.sqrt(np.maximum(0,1-r2))
   # Reflected pair of exponentials in cancellation-free coordinates:
   # exp(g Z_even) cosh(g Z_odd)-1.
   even=.5*np.log1p(r2*a*a);odd=np.arctanh(T*math.tanh(r))
   rel=np.expm1(gg*even)*np.cosh(gg*odd)+2*np.sinh(.5*gg*odd)**2
   gains.append(abs((w*rel[:,None]).sum()/l**4-4*c*(2*c*r*r-a*a)))
 return cc,a4/l**4,max(gains)
# Independent raw polynomial probes with an arbitrary transverse direction
# in span(e_w,e_i), where w labels the anisotropic fourth coordinate and
# the conditional S2 coordinate is uniform. Tests are not a proof.
u1,w1=roots_legendre(14);w1=w1/2
def sweep(l,c):
 k=l/2;L=math.log(1/k);q=1+2*l*l/(1+math.sqrt(1+l*l));p=1-c*l*l;e=4*c*l*l
 R=np.exp(np.concatenate([.5*(aa+bb)+.5*(bb-aa)*n for aa,bb in ((-21.,-2.),(-2.,2.),(2.,L))]))
 dt=np.concatenate([.5*(bb-aa)*wn for aa,bb in ((-21.,-2.),(-2.,2.),(2.,L))])
 z=(k*R)**2;v=R/(1+z);r2=(l*v)**2;X=1-r2[:,None];Y=r2[:,None]*u**2
 M=(q-1)**2*Y*Y+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 h=1+v[:,None]**2*(1-(q-1)**2*u**2/4)
 w=((dt*R**4/(1+z)**4)[:,None]*wu)*(M/h**4)**p;w/=w.sum()
 w=w[:,:,None]*w1
 cnt=0
 for angle in (0.,.015,.3,1.1,math.pi/2):
  for rot in (0.,.84):
   T=np.sqrt(np.maximum(0,1-r2))[:,None,None];yy=u[None,:,None]*math.cos(rot)+np.sqrt(1-u*u)[None,:,None]*u1*math.sin(rot)
   x=np.clip(math.cos(angle)*T+math.sin(angle)*np.sqrt(r2)[:,None,None]*yy,-1,1)
   def gain(D):
    # Evaluate symmetric pair in the log domain without atanh saturation.
    h1=np.logaddexp(D+np.log(np.maximum(1+x,1e-299)),-D+np.log(np.maximum(1-x,1e-299)))-math.log(2)
    h2=np.logaddexp(D+np.log(np.maximum(1-x,1e-299)),-D+np.log(np.maximum(1+x,1e-299)))-math.log(2)
    return (w*(np.expm1(-e*h1)+np.expm1(-e*h2))).sum()/(2*l**4)
   for D in (3.,4.,6.,2*L+2,8*L):
    assert gain(D)<0;cnt+=1
   if angle>.1: assert gain(.72)<0
  if angle==0 and c>.5:assert gain(.58)>0
 print('lambda %.3f, c %.2f: %d extended-rapidity losing boosts.'%(l,c,cnt))
for la in (.045,.02):
 for c in (.32,.77):sweep(la,c)
print('Full-density axial/mixed/transverse checks, including beyond two log-radius scales. Diagnostic samples, not exhaustive optimization.')

# Independent method for the axial maxima: physically slice the sphere
# in polar angles, integrate the original two sheet densities, bracket
# exact stationary points with the derivative in symmetric pair form.
from scipy.optimize import brentq
def audit_peaks(l,c):
 n0,w0=roots_legendre(55);us,ws=roots_jacobi(14,.5,.5);ws/=ws.sum()
 cut=[0.,l]
 while 2*cut[-1]<math.pi/2:cut.append(2*cut[-1])
 cut.append(math.pi/2)
 a=np.concatenate([.5*(b+t+(b-t)*n0) for t,b in zip(cut,cut[1:])])[:,None]
 da=np.concatenate([.5*(b-t)*w0 for t,b in zip(cut,cut[1:])])[:,None]
 r=np.sin(a);T=np.cos(a);X=T**2;Y=r**2*us**2
 q=1+2*l*l/(1+math.sqrt(1+l*l))
 M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 e=4*c*l*l
 w=da*r**3*ws*(M/(1+(r/l)**2*(1-(q-1)**2*us**2/4))**4)**(1-c*l*l)
 w/=w.sum()
 def slope(s):
  sh=np.sinh(s);ch=np.cosh(s);den=1+(r*sh)**2
  half=.5*np.log(den);odd=np.arctanh(T*np.tanh(s))
  return (w*np.exp(-e*half)*(-r**2*sh*ch*np.cosh(e*odd)+T*np.sinh(e*odd))/den).sum()/l**2
 if c<.5:
  assert max(slope(x) for x in np.arange(.02,3.,.02))<0
  return 0
 m=brentq(slope,.0001,4.);pred=brentq(lambda s:np.sinh(2*s)-4*c*s,.0001,4.)
 return abs(m-pred)
for c in (.32,.48,.56,.72,1.25):
 es=[audit_peaks(l,c) for l in (.035,.015,.006)]
 assert es[-1]<=es[0] and es[-1]<.007,(c,es)
 print('c %.2f: last positive-maximizer location error %.6f (zero for balanced case)'%(c,es[-1]))


# 06V-LI: The logarithmic correction to the charge-two local symmetry-breaking threshold
# Original full balanced curvature in the spherical polar angle theta;
# separate radial panels on a geometric grid through the physical cores.
import math
import numpy as np
from scipy.special import roots_legendre,roots_jacobi
def original(q,X,Y):
 return (q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
for q0 in (1,1.1,1.7):
 assert abs(original(q0,1,0)-3*(q0+3)**2)<1e-12
def exact_data(l,n,na):
 a,b=roots_legendre(n); u,wu=roots_jacobi(na,.5,.5);wu/=wu.sum()
 q=1+2*l*l/(1+math.sqrt(1+l*l))
 cuts=[0.,l]
 while cuts[-1]*2 < math.pi/2:cuts.append(cuts[-1]*2)
 cuts.append(math.pi/2)
 th=np.concatenate([(lo+hi+(hi-lo)*a)/2 for lo,hi in zip(cuts,cuts[1:])])[:,None]
 dw=np.concatenate([(hi-lo)*b/2 for lo,hi in zip(cuts,cuts[1:])])[:,None]
 r=np.sin(th); X=np.cos(th)**2;Y=r**2*u**2
 prof=original(q,X,Y)/(3*(q+3)**2)/(1+(r/l)**2*(1-(q-1)**2*u**2/4))**4
 wt=(dw*r**3)*wu
 def vals(p):
  w=wt*prof**p;D=w.sum();m=(w*r**2).sum()/D
  der=(w*(r**2-m)*np.log(prof)).sum()/D
  return m,der,D
 m,dp,D=vals(1)
 c=.5
 for i in range(10):
  mp,_,_=vals(1-c*l*l);c=mp/l**2/(4*(1-mp))
 # D here used a bounded profile; scale back to the physical integrals.
 den=D/l**8;num=m*den
 return ((c-.5)/l**2+1.5*math.log(1/l),dp/l**2,
         num-1/(6*l*l)+.5*math.log(1/l),
         (den*l**4-1/12)/l**2)
expected=np.array([3.5-1.5*math.log(2),-8,1/3-math.log(2)/2,-1/12])
previous=None
for power in (4,5,6,7,8,9,10):
 l=2.**-power;x=np.array(exact_data(l,32,14));z=np.array(exact_data(l,53,21))
 assert np.max(np.abs(x-z))<3e-8,(l,x,z)
 err=np.abs(z-expected)
 if previous is not None:assert np.all(err<previous),err
 previous=err
 print('lambda=2^-%d: threshold residual %.8f, normalized derivative %.8f, numerator finite part %.8f, denominator coefficient %.8f'%((power,)+tuple(z)))
assert np.all(previous<np.array([.00025,.0012,.00005,.0002])),previous
print('Seven exact-density root and covariance solves at two independent quadrature orders; root, derivative, and both mass integrals checked separately.')

