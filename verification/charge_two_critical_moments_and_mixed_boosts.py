# 06V-XXXVIII: The charge-two half-moment crossover and its log-radius law
# Pole-chart radial integration against S^3 angular weight, integrated in the
# smooth coordinates r=sin(t), u=cos(phi) and both angular signs combined.
import math
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad
u,v=roots_legendre(120); phi=(1+u)*math.pi/4; WW=v*np.sin(phi)**2 # normalized
assert abs(sum(WW)-1)<2e-14
U=np.cos(phi)**2
def calc(l,p,outer=False):
    q=-1+2*math.sqrt(1+l*l); k=4*p; theta=2*k-4
    def f(t):
        r=math.sin(t); c=math.cos(t); Z=r*r; xx=1-Z; yy=Z*U
        if outer:
            m=1-Z+(1+2*U)*Z*Z/12
            am1=np.expm1(p*np.log(m)-math.log(c))
            return r**(-1-theta)*float(WW@am1)*c
        M=(q-1)**2*yy**2+(-2*q*q+16*q-22)*xx*yy+(10*q*q-2)*yy+4*xx*xx+(2*q*q+16*q+22)*xx+(q+1)**2
        D=l*l+Z-(q-1)**2*yy/4
        return r**3*float(WW@((M/(3*(q+3)**2))**p/D**k))
    return quad(f,0,math.pi/2,points=[l,.1,1],epsabs=2e-10,epsrel=3e-12,limit=200)[0]
C=calc(1e-4,.5,True)-.5
assert -.5<C<-.5+1/math.sqrt(8)
worst=0
for l in (.03,.01,.003,.001,.0003):
 L=-math.log(l)
 for th in (-.5,-.25,-1/L,0,1/L,.25,.5):
    p=(th+4)/8
    I=calc(l,p); base=math.expm1(th*L)/th if th else L
    correction=-math.exp(th*L)/(2*(4*p-1))+calc(l,p,True)
    worst=max(worst,abs(I-base-correction)/l)
    assert abs(I-base-correction) < .75*l
print(f"Critical constant by direct quadrature: {C:.10f}.")
print("35 two-sheet full-density comparisons across fixed and varying exponents; maximum absolute remainder divided by lambda below 0.75.")

# Compute absolute (not signed) joint radial/angular discrepancy against the model.
from scipy.special import roots_jacobi
from scipy.integrate import quad
import numpy as np, math
xx,ww=roots_jacobi(42,.5,.5); ww/=ww.sum(); u2=xx*xx
def audit(l,th):
 q=1+2*l*l/(1+math.sqrt(1+l*l)); k=2+th/2;p=k/4; L=-math.log(l)
 def f(t):
  r=math.sin(t); c=math.cos(t); R=r*r; Y=R*u2;X=1-R
  M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
  actual=r**3*(M/(3*(q+3)**2))**p/(l*l+R-(q-1)**2*Y/4)**k
  target=(r**(-1-th)*c if r>=l else 0.)
  return ww@np.abs(actual-target)
 err=quad(f,0,math.pi/2,points=[math.asin(l),math.asin(.1),1.35],epsabs=5e-7,epsrel=2e-6,limit=220)[0]
 assert err/(1+math.exp(th*L))<1.2
for l in (.04,.01,.002,.0003):
 L=-math.log(l)
 for th in (-.49,-1/L,0.,1/L,.49):audit(l,th)
print("20 independent full angular/radial absolute-discrepancy tests of the tilted log-radius law.")


# 06V-XXXIX: Curvature maxima under arbitrary conformal boosts of the equal-scale charge-two instanton
from sympy import symbols, expand, factor
q,W,Z=symbols('q W Z');a=3-q;d=q+3; X=1-W-Z
M=(q-1)**2*W**2+(-2*q*q+16*q-22)*X*W+(10*q*q-2)*W+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
# Expand determinant via sum/product, no floating root evaluation.
Tr=2*a*W+2*(q+5)*Z/3
De=a*a*W*W+2*a*(5-q)*W*Z/3+4*Z*Z/3
assert expand(M-3*(d*d-d*Tr+De))==0
D0=(q-1)*d
assert factor(2*a*(q+1)/(D0+a*(q+1))+a/(d-a)-a*(q+2)/(2*q))==0
import numpy as np
rng=np.random.default_rng(631039)
def G(q,y):
 w,z=y;Y=w*w;X=1-Y-z*z
 den=(q+1)**2-(q-1)**2*Y-4*X
 num=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 return den/num**.25
def unit():
 u=rng.normal(size=2);return u/np.linalg.norm(u)
for q in (1.01,1.4,2.,2.44,2.7,2.99):
 for _ in range(700):
    u=unit()*rng.random();v=unit()*rng.random();t=rng.uniform(.05,.95)
    assert G(q,t*u+(1-t)*v) < t*G(q,u)+(1-t)*G(q,v)
 cnt=0
 for a in np.linspace(0,np.pi/2,71):
    n=np.array([np.cos(a),np.sin(a)])
    # Check raw radial derivative against axial h.
    h=(3-q)*(q+2)/(2*q);eps=2e-6
    g=np.array([(np.log(G(q,n+eps*e))-np.log(G(q,n-eps*e)))/(2*eps) for e in np.eye(2)])
    assert n@g>=h-2e-9
    if n@g+np.linalg.norm(g)<1:
      for tau in [0.,.003]:
        b=(g+tau*n)/(1-n@g-tau)
        if np.linalg.norm(b)>=1:continue
        R=(1+b@n)/G(q,n)
        for j in range(25):
            x=unit()*np.sqrt(rng.random());assert (1+b@x)/G(q,x)<=R*(1+1e-10)
        cnt+=1
 if q<=np.sqrt(6):assert cnt==0
 else:assert cnt>0
print("Symbolic determinant and threshold identities; 4,200 strict convexity comparisons and 426 radial derivative/finite-boost merger tests including oblique directions.")

# Full 5-coordinate sphere optimization independently of the meridian KKT parametrization.
from scipy.optimize import minimize
import numpy as np
def full_loss(x,b,q):
 T=x[0];Y=x[-1]**2;X=T*T;M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
 D=(q+1)**2-(q-1)**2*Y-4*X
 return -(1+b@x)*max(M,1e-15)**.25/max(D,.01)
rng=np.random.default_rng(928542)
for q in (1.82,2.51,2.86):
 for bt in (-.14,0.,.07):
  b=np.array([bt,.11,-.13,.07,.24])
  roots=[]
  for sign in (-1,1):
   # initializing near each sign can produce local extrema; compare the better one
   x0=np.array([sign*1.,.05,-.1,.1,.05]);x0/=np.linalg.norm(x0)
   res=minimize(full_loss,x0,args=(b,q),method='SLSQP',bounds=[(-1,1)]*5,constraints=[{'type':'eq','fun':lambda x:x@x-1}],options={'ftol':2e-13,'maxiter':180})
   assert res.success
   roots.append((res.fun,res.x))
  x=min(roots,key=lambda pair:pair[0])[1];v=x[1:4];B=b[1:4]
  assert np.linalg.norm(v-np.dot(B,v)*B/np.dot(B,B))<1e-6
  if bt:assert x[0]*bt>0
  else:
   assert abs(roots[0][0]-roots[1][0])<1e-9
   if q<2.8:assert roots[0][1][0]*roots[1][1][0]<0
   else:assert max(abs(pair[1][0]) for pair in roots)<3e-6
  for j in range(300):
   y=rng.normal(size=5);y/=np.linalg.norm(y)
   assert full_loss(x,b,q)<=full_loss(y,b,q)+1e-7
print("18 independent five-coordinate constrained optimizations; alignment, sign selection and 2,700 round-sphere challengers checked.")


# 06V-XL: The cubic response of a charge-two curvature peak at merger
import mpmath as m
m.mp.dps=42
def dot(u,v):return (u.T*v)[0]
count=0
for q0,phi in [('2.65','.05'),('2.85','.08'),('2.96','.16'),('2.8','0')]:
 q=m.mpf(q0);phi=m.mpf(phi); n=m.matrix([m.cos(phi),m.sin(phi)])
 def G(w,z):
    Y=w*w; X=1-Y-z*z
    D=(q+1)**2-(q-1)**2*Y-4*X
    M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
    return D/M**m.mpf('.25')
 xx=(n[0],n[1]);G0=G(*xx);g=m.matrix([m.diff(G,xx,(1,0)),m.diff(G,xx,(0,1))])/G0
 H=m.matrix([[m.diff(G,xx,(2,0)),m.diff(G,xx,(1,1))],[m.diff(G,xx,(1,1)),m.diff(G,xx,(0,2))]])
 K=dot(n,m.lu_solve(H,n)); b0=g/(1-dot(n,g)); L0=1+dot(b0,n);c0=L0/G0
 assert m.norm(b0)<1
 for xi in (-1,0,1):
    xi=m.mpf(xi); f0=lambda t:c0*t**3/(2*K)+L0*xi*t-1
    hi=m.mpf(1)
    while f0(hi)<=0: hi*=2
    t0=m.findroot(f0,(0,hi),solver='bisect',tol=m.mpf('1e-35'),maxsteps=160)
    assert t0>0
    for eps in (m.mpf('1e-9'),m.mpf('1e-12')):
        tau=xi*eps**(m.mpf(2)/3);b=(g+tau*n)/(1-dot(n,g)-tau);c=(1+dot(b,n))/G0
        def f(t,p):
            rr=m.sqrt(1-t*t);w=rr*m.cos(p);z=rr*m.sin(p)
            return (1+b[0]*w+b[1]*z+eps*t)/G(w,z)
        rt,rp=m.findroot(lambda t,p:(m.diff(f,(t,p),(1,0)),m.diff(f,(t,p),(0,1))),(t0*eps**(m.mpf(1)/3),phi),tol=m.mpf('1e-33'))
        gain=(t0-L0*xi*t0*t0/2-c0*t0**4/(8*K))/G0
        assert abs(rt/(t0*eps**(m.mpf(1)/3))-1)<m.mpf('3e-5')
        assert abs((f(rt,rp)-c)/(gain*eps**(m.mpf(4)/3))-1)<m.mpf('3e-5')
        count+=1
print(count,"high-precision raw-density joint root and gain comparisons across axial and oblique merger points, both signs of detuning and criticality.")

# Compare the fixed strictly merged response via its independent raw meridian root.
import mpmath as mp
mp.mp.dps=45
for qi,ph in [('2.77','0'),('2.73','.05'),('2.88','.13')]:
 q=mp.mpf(qi); ph=mp.mpf(ph)
 def U(w,z):
  X=1-w*w-z*z;Y=w*w;D=(q+1)**2-(q-1)**2*Y-4*X
  M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
  return D/M**mp.mpf('.25')
 n=mp.matrix([mp.cos(ph),mp.sin(ph)]);G0=U(*n);gg=mp.matrix([mp.diff(U,tuple(n),j) for j in ((1,0),(0,1))])/G0
 for tau in map(mp.mpf,('.013','.045')):
  bf=(gg+tau*n)/(1-mp.fdot(gg,n)-tau); assert mp.norm(bf)<1
  ll=1+mp.fdot(bf,n)
  for ep in map(mp.mpf,('1e-8','2e-10')):
   def J(t,h):
    yy=mp.matrix([mp.cos(h),mp.sin(h)])*mp.sqrt(1-t*t)
    return (1+mp.fdot(bf,yy)+ep*t)/U(*yy)
   t,h=mp.findroot(lambda t,h:(mp.diff(J,(t,h),(1,0)),mp.diff(J,(t,h),(0,1))),(ep/(ll*tau),ph))
   assert abs((t/ep)*ll*tau-1)<mp.mpf('2e-7')
   assert abs((J(t,h)-ll/G0)*2*G0*ll*tau/(ep*ep)-1)<mp.mpf('2e-7')
print("12 independent high-precision strict-merger susceptibility and gain replays at fixed positive detuning.")

