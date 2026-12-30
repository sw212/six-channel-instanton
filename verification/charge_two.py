"""Finite algebraic and numerical checks for the higher-charge companion.

The global results use geometric proofs, not these samples.
"""
from itertools import product
import math
import numpy as np
import sympy as sp

rng = np.random.default_rng(20261230)
counts = {}

def count(name, n=1):
    counts[name] = counts.get(name, 0) + n

def mul(q, r):
    a, u = q[0], q[1:]
    b, v = r[0], r[1:]
    return np.r_[a*b - u@v, a*v + b*u + np.cross(u, v)]

def conj(q):
    return q*np.array([1., -1., -1., -1.])

def curv(q):
    return np.column_stack([mul(mul(conj(q), np.r_[0., e]), q)[1:] for e in np.eye(3)])

def check(a, b, tol=4e-10):
    assert np.allclose(a, b, atol=tol, rtol=tol), (a, b)

# The squared norm of either Hodge projection of a decomposable area
# is half the full squared norm. Singular-frame equations require
# s_i^2=s_j^2 for positive s_i; the symbolic products verify the elimination.
v = sp.symbols("s1:5", positive=True)
a, b, c, d = v
assert sp.expand((a*b-c*d)*c+(a*c-b*d)*(-b)-d*(b*b-c*c)) == 0
assert sp.expand((a*b-c*d)*d+(a*d-b*c)*(-b)-c*(b*b-d*d)) == 0
count("singular-frame elimination", 2)
for _ in range(200):
    u, w = rng.integers(-5, 6, size=(2,4))
    p = np.outer(u,w)-np.outer(w,u)
    e = np.array([p[0,1],p[0,2],p[0,3]])
    f = np.array([p[2,3],-p[1,3],p[1,2]])
    assert e@f == 0
    assert (e-f)@(e-f) == e@e+f@f == (e+f)@(e+f)
    count("decomposable area")
x, h, hp, eps = sp.symbols("x h hp eps", positive=True)
assert sp.diff(eps*sp.Function("chi")(x)/x,x) == eps*sp.diff(sp.Function("chi")(x),x)/x-eps*sp.Function("chi")(x)/x**2
count("annular radial derivative")

# Quaternion-ADHM covariance eigenvalues, with both low and general charges.
for k in range(1,9):
    for _ in range(100):
        qs = rng.normal(size=(k,4))
        T = sum(curv(q) for q in qs)
        g0,g1,g2,g3 = np.linalg.eigvalsh(qs.T@qs)[::-1]
        diag = np.array([g0+g1-g2-g3,g0-g1+g2-g3,g0-g1-g2+g3])
        check(np.linalg.svd(T,compute_uv=False), np.abs(diag))
        check(np.linalg.det(T), np.prod(diag), 1e-8)
        if k==2:
            w1,w2 = np.sum(qs**2,axis=1)
            c = qs[0]@qs[1]
            d = math.hypot(w1-w2,2*c)
            check(np.linalg.svd(T,compute_uv=False),[w1+w2,d,d])
        count("ADHM covariance")

# Scalar parameter T defines the exact unequal-scale orbit.
# Calculate actual ADHM f and normalized quaternion frame, not only
# the reduced scalar constraints.
for _ in range(150):
    Tpar = math.exp(rng.uniform(-2,3))
    lam = np.exp(rng.uniform(-1,1,2))
    l2 = lam**2
    y = 2*l2*Tpar/(l2+np.sqrt(l2*l2+4*l2*Tpar))
    D2 = sum(y)-2*np.prod(y)/Tpar
    D = math.sqrt(D2)
    t = (y[0]-y[1]+D2)/(2*D)
    rho2 = y[0]-t*t
    assert rho2>0
    check(rho2, np.prod(y)*(1-np.prod(y/Tpar))/D2)
    rho = math.sqrt(rho2)
    u0 = 1/math.sqrt(1+sum(l2/y))
    alpha = u0*lam*np.array([t,t-D])/y
    beta = u0*lam*rho/y
    U = np.c_[alpha,beta,np.zeros((2,2))]
    f = np.linalg.inv(np.diag(y)+np.outer(lam,lam))
    vals, vecs = np.linalg.eigh(f)
    q = (vecs*np.sqrt(vals))@vecs.T@U
    G = q@q.T
    check(G, np.eye(2)*np.trace(G)/2)
    sig = np.linalg.svd(sum(curv(v) for v in q),compute_uv=False)
    check(sig[1:], [0,0])
    P = alpha@beta
    Q = beta@beta
    r = math.hypot(P,0.5-Q)
    assert 0<=r<0.5
    check(P*P+Q*Q-Q, r*r-0.25)
    count("unequal-scale rank-one sphere")

for y in [0.01,0.1,0.5,1,2,10,100]:
    D2=2*y*y/(y+1)
    rho2=y-D2/4
    u0=1/math.sqrt(1+2/y)
    P=0.0
    Q=2*(u0*math.sqrt(rho2)/y)**2
    check(Q,1/(y+1))
    assert (abs(Q-.5)<1e-12)==(y==1)
    count("equal-scale exception")

# Unit clutching defect and excess normal perturbation.
D=np.diag([1.,5.,7.])
for sgn,tgn in product([-1,1],repeat=2):
    q=np.array([sgn*3/math.sqrt(2),0,tgn/math.sqrt(2),0])
    T=curv(conj(q))-D
    assert np.linalg.matrix_rank(T,tol=1e-9)==1
    count("unit clutching rank-one points")
for _ in range(40):
    a,b,c=np.sort(rng.uniform(.2,5,3))
    D=np.diag([a,b,c])
    for sgn,tgn in product([-1,1],repeat=2):
        n=sgn*np.array([math.sqrt(b-a),0,tgn*math.sqrt(c-b)])/math.sqrt(c-a)
        P=np.eye(3)-np.outer(n,n)
        An=P@D@P-np.trace(P@D@P)*P/2
        check(An,0)
        z=np.array([n[2],0,-n[0]])
        assert abs(n@D@z)>1e-12
        count("excess Euler zeros")
        for _ in range(4):
            re,im,e,f=rng.normal(size=4)
            L=np.array([[re,-im],[im,re]])
            A=np.array([[e,f],[f,-e]])
            check(np.linalg.det(L+A),re*re+im*im-e*e-f*f)
            count("normal determinant cone")

# Independently integrate the latitude transport by small quaternion steps.
# This is a finite fixture, not a proof of the holonomy principle.
for r in (0.,.07,.2,.39,.49):
    for alpha in (0.,.35,1.1,math.pi/2,2.4,math.pi):
        dt=2*math.pi/8192
        h=np.array([1.,0.,0.,0.])
        for i in range(8192):
            phi=(i+.5)*dt
            n=np.array([math.sin(alpha)*math.cos(phi), math.sin(alpha)*math.sin(phi),math.cos(alpha)])
            dn=np.array([-math.sin(alpha)*math.sin(phi),math.sin(alpha)*math.cos(phi),0.])
            v=(.5-r)*np.cross(n,dn)
            z=np.linalg.norm(v)*dt
            if z:
                step=np.r_[math.cos(z),math.sin(z)*v/np.linalg.norm(v)]
                h=mul(step,h)
        expected=-2*math.cos(2*math.pi*math.sqrt(r*r*math.sin(alpha)**2+math.cos(alpha)**2/4))
        check(2*h[0],expected,2e-7)
        count("latitude transport")

r=sp.symbols("r", real=True)
energy=8*sp.pi*(sp.Rational(1,4)-r*r)**2
assert sp.simplify(-sp.diff(energy,r)/(8*sp.pi)-r*(1-4*r*r))==0
count("Yang-Mills flow identity")
z,s=sp.symbols("z s", real=True)
f=z*(z*z-s)/(1-s*z*z)
assert sp.factor(sp.diff(f,z)*(1-s*z*z)**2-(-s*z**4+(3-s*s)*z*z-s))==0
assert sp.diff(f,z).subs(z,0)==-s
count("Blaschke derivative",2)
for a in np.linspace(0,.995,200):
    v=a*a/(1+a**4)
    s=6*v/(1+math.sqrt(1+12*v*v))
    check(a*a/(1+a**4),s/(3-s*s))
    check(-s*a**4+(3-s*s)*a*a-s,0)
    assert 0<=s<1
    count("vortex midpoint separation")

for name,n in counts.items():
    print(f"{name}: {n} PASS")
print(f"Total: {sum(counts.values())} finite checks passed.")
