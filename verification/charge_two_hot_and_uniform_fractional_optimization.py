import numpy as np, math
from scipy.special import roots_jacobi,roots_legendre
from scipy.optimize import brentq
ng,wg=roots_legendre(16);yy,ww=roots_jacobi(12,.5,.5);ww/=ww.sum()
def sph(L,t):
    lam=np.exp(-L); ep=t/L;p=1-ep/4;h=np.exp(-2*t)
    v=1/lam
    end=min(30.,L+np.log(2));ends=np.arange(-32,end,1.).tolist()+[end]
    xx=np.concatenate([.5*(a+b+(b-a)*ng) for a,b in zip(ends,ends[1:])])[:,None]
    wt=np.concatenate([.5*(b-a)*wg for a,b in zip(ends,ends[1:])])[:,None]
    R=np.exp(xx);k=lam*R/2
    r=lam*R/(1+k*k);x=(1-k*k)/(1+k*k)
    X=x*x;Y=(r*yy)**2
    dq=2*lam**2/(1+math.sqrt(1+lam**2));q=1+dq
    m=dq*dq*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
    law=wt*ww*R**4/(1+k*k)**4*np.exp(p*(np.log(m)-4*np.log1p((r/lam)**2*(1-dq*dq*yy*yy/4))))
    law/=law.sum()
    def pair(u):
        kappa=np.exp(u);vv=kappa/lam;rr=R*kappa/(1+k*k);rt=np.sqrt(1+vv**(-2))
        lp=u+np.log(rt+x);ln=lp-np.log1p(rr**2)
        dlp=(1/rt+x)/(rt+x);dln=dlp-2*rr**2/(1+rr**2)
        return lp,ln,dlp,dln
    def slope(u):
        lp,ln,dp,dn=pair(u)
        return np.sum(law*(np.exp(ep*ln)*dn-h*np.exp(-ep*lp)*dp))
    u=brentq(slope,-.2,.1,xtol=1e-15)
    lp,ln,dp,dn=pair(u);p0,n0,_,_=pair(0)
    delta=np.sum(law*(np.exp(ep*n0)*np.expm1(ep*(ln-n0))+h*np.exp(-ep*p0)*np.expm1(-ep*(lp-p0))))
    A=2**ep*(2-ep)*(3-ep)/6
    uc=5*2**(-ep)/((4-ep)*A)
    gain=5*ep*2**(-2*ep)/(2*(4-ep)*A)
    assert abs(np.sum(law*np.exp(ep*n0))-A)<1e-12
    return abs(u/(-uc*h)-1),abs(delta/(gain*h*h)-1)
for t in [1.5,2.,2.5,3.,4.]:
    vals=[sph(L,t) for L in [40,65,100]]
    assert all(a<2.5*np.exp(-2*t) and b<4*np.exp(-2*t) for a,b in vals),(t,vals)
    print(f't={t:g}, L=100: relative errors of shift {vals[-1][0]:.6g}, gain over unshifted gauge {vals[-1][1]:.6g}')
print('15 direct physical-density optimizations, with cancellation-safe value differences; no numerical claim of globality.')

# Direct independent 1D tilted-core profile, including transverse curvature
# by spherical conditional mean, and the analytic opposite-core bias.
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
for e in [.013,.083,.19,.38]:
 A=2**e*(2-e)*(3-e)/6
 for h in [.002,.0002,.00002]:
  def f(s,order):
   k=np.exp(s); a=k*k-1
   def integrand(x):
    z=k*k*x/(1+a*x)
    y=6*x*(1-x)*(k/(1+a*x))**e
    return y*(1 if order==0 else (1-2*z) if order==1 else (e*(1-2*z)**2-4*z*(1-z)))
   return A*quad(integrand,0,1,epsabs=1e-13)[0]+h*2**(-e)*np.exp(-e*s)*(1 if order==0 else -1 if order==1 else e)
  u=brentq(lambda s:f(s,1),-.1,.05);u0=-5*h*2**(-e)/(A*(4-e))
  assert abs(u/u0-1)<6*h and f(u,2)<0
  assert abs(f(0,2)-(-A*(4-e)/5+h*e*2**(-e)))<3e-14
print('Independent audit: twelve continuous beta-coordinate tilted-core roots and exact normalized curvatures.')

import sympy as s
z,x,U=s.symbols('z x U',real=True)
# coefficients in z=k^2, x=R^2, U=omega_1^2; truncated Taylor ring
class J:
 def __init__(self,*a):self.a=list(a)+(3-len(a))*[0]
 def __add__(s,o):
  o=Jj(o);return J(*(a+b for a,b in zip(s.a,o.a)))
 __radd__=__add__
 def __neg__(s):return J(*(-x for x in s.a))
 def __sub__(s,o):return s+(-Jj(o))
 def __rsub__(s,o):return -s+o
 def __mul__(s,o):
  o=Jj(o);return J(*(sum(s.a[j]*o.a[i-j] for j in range(i+1)) for i in range(3)))
 __rmul__=__mul__
 def inv(s):
  a,b,c=s.a;return J(1/a,-b/a**2,b**2/a**3-c/a**2)
 def __truediv__(s,o):return s*Jj(o).inv()
 def __rtruediv__(s,o):return o*s.inv()
 def __pow__(s,n):
  r=J(1)
  for _ in range(n): r=r*s
  return r
def Jj(o):return o if isinstance(o,J) else J(s.sympify(o))
Z=J(0,1);q=J(1,4,-4);x1=J(1,-2,2)*x;a=Z*x1
r2=4*a/(1+a)**2
X=1-r2;Y=r2*U;delta=(q-1)**2*U/4
M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
mq=M/(3*(q+3)**2)
# cancellation of (1+x1)^4 against rescaling Jacobian
f=(q+1)**2/4*mq*(1+a)**4*(1+x)**4*J(1,-4,8)/((1+a)**2+(1-delta)*x1)**4
Q=s.factor(s.nsimplify(f.a[2],rational=True))
print('f0',s.simplify(f.a[0]),'f1',s.simplify(f.a[1]))
print('Q',Q)
Qav=s.factor(Q.subs(U,s.Rational(1,4)));print('Qav',Qav)
t=s.symbols('t',positive=True)
G=s.factor(12*t*(1-t)**2*Qav.subs(x,t/(1-t)));print('integrand',G, 'integral',s.integrate(G,(t,0,1)))
assert s.factor(Qav-8*(x-1)/(x+1))==0
assert s.integrate(G,(t,0,1))==-s.Rational(8,5)
import numpy as np
from scipy.special import roots_legendre,roots_jacobi
from scipy.optimize import brentq
from scipy.integrate import quad
xn,wn=roots_legendre(20);yy,ww=roots_jacobi(22,.5,.5);ww/=ww.sum()
def cc(p):
 def corr(y):return ww@np.expm1(p*np.log1p((8*yy**2-2)*y**4/3+y**8))
 near=quad(lambda y:corr(y)/y**5,0,1,epsabs=1e-10)[0]
 if p==.5:return -9+12*(near+quad(lambda y:corr(y)/y,0,1)[0])
 return 12*(near+1/(4-8*p)+quad(lambda y:corr(y)*y**(3-8*p),0,1)[0])-3
def direct(k,p):
 m=4*(1-p);h=k*np.exp(-k*k);t=-np.log(h)
 ends=np.arange(-25,t,.5).tolist()+[t]
 l=np.concatenate([.5*(a+b+(b-a)*xn) for a,b in zip(ends,ends[1:])])[:,None]
 w=np.concatenate([.5*(b-a)*wn for a,b in zip(ends,ends[1:])])[:,None]
 R=np.exp(l);r2=R*R; wt=12*w*ww*R**4/(1+r2)**4
 a=(h*R)**2;rr=4*a/(1+a)**2;X=1-rr;Y=rr*yy**2
 dq=8*k*k/(1+np.sqrt(1+4*k*k));q=1+dq
 M=dq*dq*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 ee=np.exp(-2*k*k);v=(1+a)**2+(1-dq**2*yy**2/4)*ee*r2
 f=(q+1)**2/4*M/(3*(q+3)**2)*(1+a)**4*((1+r2)/v)**4*np.exp(-4*k*k)
 w1=wt*f**p;w2=w1*(h*h*(1+r2)/(1+h**4*r2))**m;yn=(r2-1)/(r2+1);yf=(1-h**4*r2)/(1+h**4*r2)
 def score(s):
  ch,sh=np.cosh(s),np.sinh(s)
  return sum(np.sum(w*(sh+y*ch)*(ch+y*sh)**(-m-1)) for w,y in [(w1,yn),(w2,yf)])
 s=brentq(score,-.25,.05,xtol=8e-16)
 if p==.5:th=-(30*(-np.log(k))+2+2.5*cc(p))*k**4
 elif p<.5:th=-(2+5*cc(p)/(4*p))*k**4
 else:th=-30/((4-m)*(2-m)*(3-m))*k**(2*m)
 return s/th
for p in [.18,.3,.5,.64,.75,.87]:
 vals=[direct(np.exp(-L),p) for L in [3.3,4.4,5.8]]
 assert abs(vals[-1]-1)<.14 and abs(vals[-1]-1)<abs(vals[0]-1)+.0002,(p,vals)
 print(f'p={p}, observed/predicted residual shift {vals[-1]:.7f} at k=exp(-5.8)')
print('Exact corrected density dipole jet and beta integral; 18 physical maximizing-slope integrations across the three fixed-power regimes.')

# Audit S'(0) and S''(0) separately for a smooth signed dipole perturbation.
# Scale-free check of signs, factor 5/(4-m), and gain from moving the center.
from scipy.integrate import quad
from scipy.optimize import brentq
from math import exp,sinh,cosh
for m in [.47,.95,2.,2.82,3.5]:
 a=.0008
 def avg(s,der):
  ch,sh=cosh(s),sinh(s)
  def ff(y):
   den=ch+y*sh
   return .75*(1-y*y)*(1+a*y)*den**(-m)*(-m*(sh+y*ch)/den if der else 1.)
  return quad(ff,-1,1,epsabs=5e-14)[0]
 dip=a/5
 rt=brentq(lambda s:avg(s,1),-.01,.01,xtol=2e-15)
 assert abs(rt/(-5*dip/(4-m))-1)<.0001
 assert abs((avg(rt,0)-avg(0,0))/(5*m/(2*(4-m))*dip**2)-1)<.0002
print('Independent audit: five calibrated dipole perturbations recover the signed displacement and the optimized gain separately.')

import numpy as np
from scipy.special import roots_legendre,roots_jacobi
from scipy.optimize import brentq
from scipy.integrate import quad
xn,wn=roots_legendre(20);yy,ww=roots_jacobi(22,.5,.5);ww/=ww.sum()
def direct(k,p):
 m=4*(1-p);h=k*np.exp(-k*k);t=-np.log(h)
 ends=np.arange(-25,t,.5).tolist()+[t]
 l=np.concatenate([.5*(a+b+(b-a)*xn) for a,b in zip(ends,ends[1:])])[:,None]
 w=np.concatenate([.5*(b-a)*wn for a,b in zip(ends,ends[1:])])[:,None]
 R=np.exp(l);r2=R*R; wt=12*w*ww*R**4/(1+r2)**4
 a=(h*R)**2;rr=4*a/(1+a)**2;X=1-rr;Y=rr*yy**2
 dq=8*k*k/(1+np.sqrt(1+4*k*k));q=1+dq
 M=dq*dq*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 ee=np.exp(-2*k*k);v=(1+a)**2+(1-dq**2*yy**2/4)*ee*r2
 f=(q+1)**2/4*M/(3*(q+3)**2)*(1+a)**4*((1+r2)/v)**4*np.exp(-4*k*k)
 w1=wt*f**p;w2=w1*(h*h*(1+r2)/(1+h**4*r2))**m;yn=(r2-1)/(r2+1);yf=(1-h**4*r2)/(1+h**4*r2)
 def score(s):
  ch,sh=np.cosh(s),np.sinh(s)
  return sum(np.sum(w*(sh+y*ch)*(ch+y*sh)**(-m-1)) for w,y in [(w1,yn),(w2,yf)])
 s=brentq(score,-.25,.05,xtol=8e-16)

 # Compute value and slope of the independently derived single-variable
 # surrogate; B(p) includes the angular layer subtraction.
 def corr(y):
  return ww@np.expm1(p*np.log1p((8*yy**2-2)*y**4/3+y**8))
 B=-3+12*quad(lambda y:corr(y)*(y**(-5)+y**(3-8*p)),0,1,epsabs=8e-12)[0]
 d=4*p-2
 # Evaluate C by its elementary antiderivative, with logarithmic limits.
 C=.5*((-2*np.log(h)+np.log1p(h*h)) if d==0 else (h**(-2*d)-(1+h*h)**(-d))/d)
 C-=.5*((h**(-2*d)-h*h*(1+h*h)**(-1-d))/(1+d) if d!=-1 else h*h*np.log((1+h*h)/(h*h)))
 Xv=h**4*(12*C+B+8*p/5)
 yb,wb=roots_jacobi(40,1,1);wb/=wb.sum()
 def fs(u,der):
  ch,sh=np.cosh(u),np.sinh(u)
  if der:return wb@((sh+ch*yb)*(ch+sh*yb)**(-m-1))+Xv*np.exp(-m*u)
  return wb@((ch+sh*yb)**(-m))+Xv*np.exp(-m*u)
 sp=brentq(lambda u:fs(u,True),-.4,.05)
 ch,sh=np.cosh(s),np.sinh(s)
 actual=np.sum(w1*(ch+sh*yn)**(-m)+w2*(ch+sh*yf)**(-m))
 ss=fs(sp,False)-8*p/5*h**4
 return abs(s-sp)/k**4,abs(actual-ss)/k**4
for p in [.25,.5,.725,.75,.80,.875,.9]:
 vals=[direct(np.exp(-L),p) for L in [3.5,4.1,4.8,5.4]]
 assert all(vals[-1][j]<vals[0][j]+.00003 for j in [0,1]),(p,vals)
 print(f'p={p}: absolute location and value errors divided by k^4 at k=exp(-5.4): {vals[-1][0]:.6g}, {vals[-1][1]:.6g}')
print('28 independent physical and scalar-model optimizations across seven powers, including and above three quarters; calibration, not proof of uniformity.')

# Verify singular C with log-antiderivatives, including near both exceptional
# denominators, in extended precision against split adaptive quadrature.
import mpmath as mp
with mp.workdps(65):
 for d in map(mp.mpf,['-1.84','-1.000000001','-1','-.999999999','-.000000001','0','.000000001','1','1.83']):
  for a in map(mp.mpf,['.1','.0001']):
   def J(v):
    if not v:return mp.log1p(1/a**2)
    return (a**(-2*v)-(1+a*a)**(-v))/v
   C=(J(d)-a*a*J(d+1))/2
   split=mp.quad(lambda y:y**3/(a*a+y*y)**(2+d),[0,a,mp.sqrt(a),1])
   assert mp.almosteq(C,split,rel_eps=mp.mpf('1e-39'))
   if d==1: assert abs(12*a**4*C-3*a**2/(1+a**2)**2)<mp.mpf('1e-55')
print('Independent audit: 18 extended-precision singular integrals, including both logarithmic limits; exact 3/4-centered singular contribution.')

# Physical S4 quadrature in a polar angular chart; symmetric log terms avoid
# catastrophic subtraction at the negative pole, including actual score root.
import numpy as np
from scipy.special import roots_jacobi, roots_legendre
from scipy.optimize import brentq
xx,xw=roots_legendre(32); az,aw=roots_jacobi(18,.5,.5);aw/=aw.sum()
def hess(L,a):
 lam=np.exp(-L); eps=4*np.exp(-(2-a)*L);p=1-eps/4;c=np.exp(a*L)
 sc=brentq(lambda d:np.sinh(2*d)/(4*d)-c,1e-7,a*L+3)
 ends=[0.,lam]
 while 2*ends[-1]<np.pi/2:ends.append(2*ends[-1])
 ends.append(np.pi/2)
 theta=np.concatenate([.5*((u+v)+(v-u)*xx) for u,v in zip(ends,ends[1:])])[:,None]
 w=np.concatenate([.5*(v-u)*xw for u,v in zip(ends,ends[1:])])[:,None]
 r=np.sin(theta);t=np.cos(theta); X=t*t; ya=r*az; Y=ya*ya
 dq=2*lam**2/(1+np.sqrt(1+lam**2));q=1+dq
 M=dq*dq*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 mass=w*aw*r**3*np.exp(p*(np.log(M)-4*np.log1p((r/lam)**2*(1-dq*dq*az*az/4))))
 mass/=mass.sum()
 def rot(d):
  sh=np.sinh(d);ch=np.cosh(d);N=1+(sh*r)**2
  plus=ch+t*sh;minus=N/plus; ze=.5*np.log(N); zo=np.log(plus)-ze
  score=np.sum(mass*np.exp(-eps*ze)*(-r*r*sh*ch*np.cosh(eps*zo)+t*np.sinh(eps*zo))/N)
  return plus,minus,score
 d=brentq(lambda d:rot(d)[2],.6*sc,1.5*sc)
 plus,minus,_=rot(d); F=tr=rad=ang1=ang2=0.
 for B in [plus,minus]:
  wm=.5*mass*np.exp(-eps*np.log(B)); F+=wm.sum()
  zdd=r*r/(B*B);rad+=np.sum(wm*(eps**2*(1-zdd)-eps*zdd))
  ang1+=np.sum(wm*(eps*(1+eps)*ya**2/B**2-eps))
  ang2+=np.sum(wm*(eps*(1+eps)*(r*r-ya**2)/(3*B**2)-eps))
 assert abs((rad+ang1+3*ang2)/(eps*(eps-4)*F)-1)<1e-12
 moment=np.sum(mass*(r/lam)**2)
 return np.array([abs(rad/(-2*eps*eps*d)-1),abs(ang1/(-eps)-1),abs(ang2/(-eps)-1),abs(moment/2-1)])
for a in [.35,.7,1.1,1.5,1.7]:
 vals=[hess(L,a) for L in [14.,24.,36.,48.]]
 assert max(vals[-1])<.065 and vals[-1][0]<vals[0][0],(a,vals)
 print('alpha %.2g, L=48: radial relative error %.4g, transverse max %.4g, second-moment error %.4g'%(a,vals[-1][0],max(vals[-1][1:3]),vals[-1][3]))
print('20 physical roots with all five Hessian eigenvalues, hyperbolic trace identity, axis anisotropy and physical second moment.')
