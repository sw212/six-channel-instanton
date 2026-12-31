import numpy as np
from scipy.special import roots_legendre,roots_jacobi
from scipy.integrate import quad
from scipy.optimize import brentq
gn,gw=roots_legendre(25);u,aw=roots_jacobi(34,.5,.5);aw/=aw.sum();Y,uw=roots_jacobi(52,1,1);uw/=uw.sum()
b=(4*u**2-1)/3
def T(logx,p):return np.expm1(p*logx)/p if p else logx
def rem(l,p): # T(l)-l where argument is already the logarithm
 q=l*p
 return (np.expm1(q)-q)/p if p else 0*l
def A(p):
 def calc(y):
  v=2*b*y**4+y**8;l=np.log1p(v)
  small=np.abs(v)<1e-4
  d=np.where(small,v*v*(-.5+v*(1/3-v*.25)),l-v)
  n=y**8+aw@(d+rem(l,p))
  return 12*(n/y**5+y**3*(aw@T(l-8*np.log(y),p)))
 return quad(calc,0,1,epsabs=1e-10,epsrel=1e-10)[0]
assert abs(A(0)-6*aw@(np.sqrt(1-b*b)*np.arccos(b)))<2e-9
def model(k,p):
 h=k*np.exp(-k*k);m=4*(1-p)
 ends=np.arange(-25,-np.log(h),.5).tolist()+[-np.log(h)]
 l=np.concatenate([.5*((lo+hi)+(hi-lo)*gn) for lo,hi in zip(ends,ends[1:])])[:,None];wt=np.concatenate([.5*(hi-lo)*gw for lo,hi in zip(ends,ends[1:])])[:,None]
 R=np.exp(l);x=R*R;a=h*h*x;r2=4*a/(1+a)**2;X=1-r2;ya=r2*u**2
 dq=8*k*k/(1+np.sqrt(1+4*k*k));q=1+dq
 M=dq*dq*ya**2+(-2*q*q+16*q-22)*X*ya+(10*q*q-2)*ya+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 v=(1+a)**2+(1-dq*dq*u**2/4)*np.exp(-2*k*k)*x
 lf=2*np.log((q+1)/2)+np.log(M/(3*(q+3)**2))+4*(np.log1p(a)+np.log((1+x)/v))-4*k*k
 gamma=h*h*(1+x)/(1+h**4*x); y1=(x-1)/(x+1);y2=(1-h**4*x)/(1+h**4*x)
 w=12*wt*aw*x*x/(1+x)**4;w1=w*T(lf,p);w2=w*gamma**4*T(lf-4*np.log(gamma),p)
 def run(s,order):
  ch,sh=np.cosh(s),np.sinh(s)
  den=ch+sh*Y
  ans=uw@(T(-4*np.log(den),p) if not order else -4*(sh+ch*Y)*den**(-1-4*p))
  for y,wt in [(y1,w1),(y2,w2)]:
   den=ch+sh*y
   ans+=np.sum(wt*den**(-m)*(1 if not order else -m*(sh+ch*y)/den))
  return ans
 s=brentq(lambda s:run(s,1),-.03,.01,xtol=1e-16); aa=A(p)
 return abs(s/(-(2+5*aa/4)*k**4)-1),abs(run(s,0)/(aa*k**4)-1)
for p in [0.,1e-9,.004,.07,.23,.34]:
 vals=np.array([model(np.exp(-L),p) for L in [3.,4.2,5.]])
 print('p=%g: relative shift and normalized-moment errors at k=exp(-5): %.5g %.5g'%(p,*vals[-1]))
 assert np.max(vals[-1])<.015 and np.all(vals[-1]<vals[0]),(p,vals)
for L in [3.3,4.5,5.2]:
 v=model(np.exp(-L),np.exp(-2*L))
 assert max(v)<.02,v
print('Endpoint angular constant a(0)=%.11f; 21 cancellation-safe physical optimizations, including exact entropy and moving exponents.'%A(0))

# Independent, non-singular derivation: angular semicircle expectation, t=arccos u.
from scipy.integrate import quad
from math import sin,cos,pi,sqrt,acos,log,exp
def value(t):
 b=(4*cos(t)**2-1)/3
 return 12/pi*sin(t)**2*sqrt(max(0,1-b*b))*acos(b)
av=quad(value,0,pi,epsabs=2.e-12,epsrel=2.e-12)[0]
assert abs(av-8.94375529901)<5e-12
# Exact dual round profile and its compensated Hessian (both signs, all p).
from scipy.special import roots_jacobi
y,w=roots_jacobi(110,1,1);w/=sum(w)
for p in (0.,1.e-9,.01,.22,.48):
 for s in (-1.5,-.3,0,.3,1.5):
  z=np.log(np.cosh(s)+y*np.sinh(s))
  En=w@(np.expm1(-4*p*z)/p if p else -4*z)
  assert abs((w@np.exp(-4*(1-p)*z))-(w@np.exp(-4*p*z)))<3e-11
  assert En<1e-13
 for i in range(1,5):
  h=.001/i
  d=np.log(np.cosh(h)+y*np.sinh(h))
  hh=2*(w@(np.expm1(-4*p*d)/p if p else -4*d))/h**2
  assert abs(hh+16*(1-p)/5)<3.e-6
print('Independent entropy audit: adaptive endpoint constant; 25 dual round-profile comparisons and 20 compensated Hessian checks through p=0.')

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
 return l,eps,center,lambda d,a,az:(best-value(center+d,a,az))/(eps**2*center)
total=0
for al in (.65,1.22):
 for L in (16.,32.,48.):
  lam,eps,s,loss=core(L,al)
  for a,d in ((0.,-.45),(1.,0.),(2.,-.5*np.log(3)),(.6,.25)):
   target=(np.expm1(2*d)/2-d)+a*a*np.exp(2*d)/4
   for az in (0.,.65,np.pi/2):
    actual=loss(d,a,az)
    assert abs(actual-target)<.08+1e-4,(actual,target)
    if L==48:assert abs(actual-target)<.032,(actual,target)
    total+=1
  # Retuning really improves the loss at two-core-width tilt.
  assert loss(-.5*np.log(3),2.,.55)<loss(0,2.,.55)
  print('alpha %.2f L %.0f exact D*=%.7f; two-width optimal-profile loss %.6f, target %.6f'%(al,L,s,loss(-.5*np.log(3),2.,0),.5*np.log(3)))
print('%d direct physical finite-offset checks about the exact score root, with three tilt azimuths; six direct retuning improvements.'%total)
