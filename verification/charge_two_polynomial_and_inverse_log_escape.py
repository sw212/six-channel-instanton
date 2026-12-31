import math,numpy as np
from scipy.special import roots_jacobi,roots_legendre
from scipy.optimize import brentq
n,w=roots_legendre(42);y,v=roots_jacobi(20,.5,.5);v/=v.sum()
def check(L,alpha):
 l=math.exp(-L); c=math.exp(alpha*L);eps=4*math.exp(-(2-alpha)*L);p=1-eps/4
 z=brentq(lambda s:np.sinh(2*s)/(4*s)-c,.00001,max(2,alpha*L+4))
 cut=[0,l]
 while 2*cut[-1]<math.pi/2:cut.append(2*cut[-1])
 cut.append(math.pi/2)
 rr=np.concatenate([((a+b)+(b-a)*n)/2 for a,b in zip(cut,cut[1:])])[:,None]
 da=np.concatenate([w*(b-a)/2 for a,b in zip(cut,cut[1:])])[:,None]
 r=np.sin(rr);t=np.cos(rr); X=t*t;Y=(r*y)**2
 dq=2*l*l/(1+math.sqrt(1+l*l));q=1+dq
 m=dq*dq*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 mass=da*v*r**3*np.exp(p*(np.log(m)-4*np.log1p((r/l)**2*(1-dq*dq*y*y/4))))
 mass/=mass.sum()
 def calc(s,deriv=False):
  sh=np.sinh(s);ch=np.cosh(s);u=(r*sh)**2; even=.5*np.log1p(u);odd=np.log(ch+t*sh)-even
  if deriv:return np.sum(mass*np.exp(-eps*even)*(-r*r*sh*ch*np.cosh(eps*odd)+t*np.sinh(eps*odd))/(1+u))
  return np.sum(mass*(np.expm1(-eps*even)*np.cosh(eps*odd)+2*np.sinh(.5*eps*odd)**2))
 rt=brentq(lambda s:calc(s,True),.55*z,1.8*z)
 H=(l*l*c)**2*4*(2*z*z-np.sinh(z)**2/c)
 return abs(rt-z),abs(calc(rt)/H-1)
for a in [.25,.64,.8,1.3,1.7]:
 out=[check(L,a) for L in [10,15,20,30,40]]
 assert out[-1][0]<.005 and out[-1][1]<.001 and out[-1][0]<out[0][0] and out[-1][1]<out[0][1],(a,out)
 print('alpha %.2f, L=40 location error %.6g, relative gain error %.6g'%(a,*out[-1]))
print('25 physical quadratures; signs and global optimization require the analytic estimates.')

# Independent local derivatives using one-dimensional great circles and
# real exact evaluations at finite rapidities. No access to the other verifier.
import numpy as np
from scipy.optimize import brentq
for D in [0.1,1,3,7,11]:
    b=np.sinh(D); a=np.cosh(D); th=np.arccos(-np.tanh(D))
    f=lambda ang:np.log(np.exp(-D)+b*2*np.cos(ang/2)**2)
    delta=1.e-4/max(1,b)
    derivative=(f(th+delta)-f(th-delta))/(2*delta)
    assert abs(derivative/b+1)<1e-6
for c in [2,4,10,1e2,1e4,1e7,1e12,1e20]:
    s=brentq(lambda s:np.sinh(2*s)-4*c*s,1e-6,2+np.log(c))
    curvature=16*c*c-8*c*np.cosh(2*s)
    assert curvature<0
    if c>=100: assert curvature<-9*c*c*s
    if c>=1e4:
        for d in [.2,.4,.7,1.]:
            sign=4*c*(s-d)-np.sinh(2*(s-d))
            assert sign>0>4*c*(s+d)-np.sinh(2*(s+d))
print("Independent audit: spherical log-base Lipschitz extrema at 5 rapidities; model curvature, paired slope signs and root concavity at 8 detunings.")

import math,numpy as np
from scipy.special import roots_jacobi,roots_legendre
from scipy.optimize import brentq
n,w=roots_legendre(42);y,v=roots_jacobi(20,.5,.5);v/=v.sum()
def check(L,tau):
 l=math.exp(-L); eps=tau/L;p=1-eps/4

 cut=[0,l]
 while 2*cut[-1]<math.pi/2:cut.append(2*cut[-1])
 cut.append(math.pi/2)
 rr=np.concatenate([((a+b)+(b-a)*n)/2 for a,b in zip(cut,cut[1:])])[:,None]
 da=np.concatenate([w*(b-a)/2 for a,b in zip(cut,cut[1:])])[:,None]
 r=np.sin(rr);t=np.cos(rr); X=t*t;Y=(r*y)**2
 dq=2*l*l/(1+math.sqrt(1+l*l));q=1+dq
 m=dq*dq*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 mass=da*v*r**3*np.exp(p*(np.log(m)-4*np.log1p((r/l)**2*(1-dq*dq*y*y/4))))
 mass/=mass.sum()
 def calc(s,deriv=False):
  sh=np.sinh(s);ch=np.cosh(s);u=(r*sh)**2; even=.5*np.log1p(u);odd=np.log(ch+t*sh)-even
  if deriv:return np.sum(mass*np.exp(-eps*even)*(-r*r*sh*ch*np.cosh(eps*odd)+t*np.sinh(eps*odd))/(1+u))
  return np.sum(mass*(np.expm1(-eps*even)*np.cosh(eps*odd)+2*np.sinh(.5*eps*odd)**2))

 # Beta(2,2) variable U = R^2/(1+R^2).
 xn,wn=roots_jacobi(180,1,1); rr2=(1+xn)/(1-xn);wn/=wn.sum()
 k=brentq(lambda k:wn@(k*k*rr2/(1+k*k*rr2))-.5*(1-np.exp(-2*tau)),1e-6,2)
 ph=np.sinh(tau)*np.log(2*k)-.5*np.exp(tau)*(wn@np.log1p(k*k*rr2))
 z=L+np.log(2*k)
 rt=brentq(lambda s:calc(s,True),z-2.2,z+2.2)
 obs=(calc(rt)-2*np.sinh(tau/2)**2)/eps
 return abs(rt-z),abs(ph-obs)
for t in [.3,1.,2.,4.]:
 vals=[check(L,t) for L in [16,32,64,120]]
 assert vals[-1][0]<.03 and vals[-1][1]<.65 and all(vals[-1][i]<vals[0][i] for i in [0,1]),(t,vals)
 print('t=%g; rapidity discrepancy %.6g; first-correction discrepancy %.6g at L=120'%(t,*vals[-1]))
print('16 direct spherical curvature quadratures versus independent beta-prime profile and stationarity root. Not a global numerical proof.')

# Independent exact derivatives: integrate in beta(2,2) CDF coordinates
# with adaptive quadrature, not fixed angular/physical quadrature.
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
for t in [.003,.025,.25,1.,3.,8.]:
    E=lambda f:quad(lambda x:6*x*(1-x)*f(x/(1-x)),0,1,epsabs=3e-13)[0]
    k=brentq(lambda k:E(lambda r2:k*k*r2/(1+k*k*r2))+.5*np.expm1(-2*t),1e-9,2)
    u=np.log(k)
    prof=lambda h: -np.expm1(-2*t)*np.log(2*np.exp(h))-E(lambda r2:np.log1p(np.exp(2*h)*r2))
    h=.001
    fd=(prof(u+h)+prof(u-h)-2*prof(u))/h**2
    dr2=-4*E(lambda r2:k*k*r2/(1+k*k*r2)**2)
    assert abs(fd-dr2)<2e-6 and dr2<0
    trans=E(lambda r2:(2+k*k*r2)/(1+k*k*r2)**2)
    assert trans>.1
    assert abs(prof(u+h)-prof(u-h))<5e-9
print("Independent beta-CDF adaptive quadrature: 6 root, transverse Hessian and finite-difference curvature checks, t=0.003 through 8.")
