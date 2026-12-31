# 06V-XLVI: The critical first excess of the optimized half moment
# Stable hemisphere integration: near term via exact mass-minus-square
# identity; far term via transported energy in its own chart.
from math import exp,log,pi
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_jacobi
n,w=roots_jacobi(18,.5,.5);w=w/sum(w)
def lc(s):return np.logaddexp(s,-s)-log(2)
def pieces(L):
 k=exp(-L);l=2*k;q=1+2*l*l/(1+np.sqrt(1+l*l))
 def data(s):
  z=s-L;r2=exp(-2*lc(z));X=1-r2;Y=r2*n*n
  M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
  H=l*l+r2-(q-1)**2*Y/4
  logf=log(4*(q+1)**2/(3*(q+3)**2))+4*log(l)+np.log(M)-4*np.log(H)+4*(lc(s)-lc(z))
  return logf
 def far(s):
  R2=exp(2*s);return R2*R2/(1+R2)**2/(1+k**4*R2)**2*np.dot(w,np.exp(.5*data(s)))
 def near(s):
  return .375*exp(-4*lc(s))*np.dot(w,np.expm1(.5*data(s))**2)/k**4
 # omitted positive chart volume (R>1/k), scaled by 1/(2k^4).
 uc=1/(1+k*k);outside=(2*uc**3-3*uc**2+1)/2/k**4 if k>.01 else (1+2*uc)/2/(1+k*k)**2
 deficit=quad(near,-24,L,points=[0],epsabs=1e-7,epsrel=1e-6)[0]+outside
 return deficit,quad(far,-24,L,points=[0],epsabs=2e-9,epsrel=1e-9)[0]
for L in (2.5,3.5,4.5,5.5,6.5,7.5):
 near,tail=pieces(L);scaled=12*tail-near
 assert near<12 and abs(tail-L)<2 and abs(scaled-12*L)<25
 print('log(1/k)=%.1f, near deficit/k^4=%.5f, far/(12k^4) minus log(1/k)=%.5f'%(L,near,tail-L))
print('Six whole-hemisphere quadratures; signed far and near contributions checked separately without subtracting the total from one.')

# Independent scalar audit: far half-hemisphere logarithmic coefficient
# and near Jensen deficit for deformations of unit mass.
from math import log1p
import numpy as np
from scipy.integrate import quad
nn=0
for k in (.29,.123,.059,.037,.016,.004):
 yy=1/k**2
 val=quad(lambda x:x**3/(1+x*x)**2,0,1/k,epsabs=2e-13)[0]
 assert abs(val-.5*(log1p(yy)-yy/(1+yy)))<3e-13
 for j in range(1,15):
  f=np.array([0.,.15,1.2,1.9,j/4]);f=f/f.mean()
  assert abs(1-np.mean(np.sqrt(f))-.5*np.mean((np.sqrt(f)-1)**2))<1e-14
  nn+=1
print(nn,'independent Jensen identities and six exact-half logarithmic integrals.')


# 06V-XLVII: The subcritical optimized coefficient and the finite critical constant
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
for p in (.1,.25,.375,.5):
 ref=coeff(p); vals=[actual(L,p) for L in (3.,5.,7.)]
 if p!=.5: assert ref>0
 assert abs(vals[-1]-ref)<.04 and abs(vals[-1]-ref)<abs(vals[0]-ref)
 print('p=%.3f  coefficient=%.7f  whole-density k=e^-7: %.7f'%(p,ref,vals[-1]))
print('Twelve corrected-center full-density coefficients compared with four converged equatorial-layer integrals.')

# Independent polynomial and inversion audit of the equatorial layer.
import sympy as sp
y,u,z=sp.symbols('y u z',positive=True);r=2*y/(1+y*y)
g=1+(8*u*u-2)*y**4/3+y**8
assert sp.factor((1+y*y)**4*(1-r*r+r**4*(1+2*u*u)/12)-g)==0
assert sp.factor(g-y**8*g.subs(y,1/y))==0
lo=1-2*z/3+z*z
f=sp.factor((3*sp.diff(lo,z)/lo+2/(1+z))*lo*(1+z))
assert sp.factor(f-8*z*z-8*z/3)==0
print('Exact layer polynomial, inversion and strict logarithmic-chord derivative independently verified.')


# 06V-XLVIII: Where the balanced charge-two fractional moment breaks axial symmetry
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
cc0=None
for l in (.075,.04,.02,.01,.005):
 cc,a4,err=core(l)
 if cc0 is not None:
  assert abs(cc-.5)<abs(cc0-.5) and abs(a4+2/3)<abs(d0+2/3) and err<e0
 cc0,d0,e0=cc,a4,err
 print('lambda=%.3f: threshold c=%.7f, normalized quartic=%.7f, boost-grid max error=%.7f'%(l,cc,a4,err))
assert abs(cc-.5)<.003 and abs(a4+2/3)<.012 and err<.02
print('Five exact-density threshold solves, five axial quartics, 45 finite-rapidity gains and transverse Hessian signs.')

