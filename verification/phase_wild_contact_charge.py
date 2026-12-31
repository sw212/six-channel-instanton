from itertools import combinations
import numpy as np
r=np.random.default_rng(67444)
# Compact-pair analogue for finite simplicial complexes, exact Betti numbers over F2.
def subcomplex(top):
    return {x for t in top for n in range(1,len(t)+1) for x in combinations(t,n)}
def rk(cols):
    piv={}
    for v in cols:
        while v and v.bit_length() in piv: v ^= piv[v.bit_length()]
        if v:piv[v.bit_length()]=v
    return len(piv)
def betti(S,k):
    bydim={i:sorted(s for s in S if len(s)==i+1) for i in range(k-1,k+2)}
    def dr(i):
        ix={s:j for j,s in enumerate(bydim[i-1])}
        cols=[]
        for t in bydim[i]:
            v=0
            for f in combinations(t,i):v ^= 1<<ix[f]
            cols.append(v)
        return rk(cols)
    return len(bydim[k])-dr(k)-dr(k+1)
hits=[0,0]
for it in range(280):
    # Include some triangulated spheres with nonzero H2/H3.
    tops=[s for j in [3,4,5] for s in combinations(range(8),j) if r.random()<.04]
    if it%3==0:tops+=list(combinations(range(4),3))
    if it%5==0:tops+=list(combinations(range(5),4))
    A=subcomplex(tops); C=subcomplex([s for s in combinations(range(10),2) if r.random()<.3]); B=A|C
    assert all(len(s)<=2 for s in B-A)
    for k in [2,3]:
        v=betti(A,k); hits[k-2]+=v>0; assert v==betti(B,k)
assert min(hits)>0
print(f'560 finite H2/H3 checks after graph attachment; nonzero original groups in {hits[0]}, {hits[1]} paired examples.')
# Barycentric radial projection from interior point c through x to the first boundary.
def project(c,x):
    d=x-c;t=min(-c[i]/d[i] for i in range(3) if d[i]<0)
    return c+t*d
for i in range(4000):
    c=r.dirichlet([2]*3); x=r.dirichlet([1]*3)
    if i%2:
        x[i%3]=0; x/=sum(x)
    y=project(c,x)
    assert -1e-10<=min(y)<1e-10 and abs(sum(y)-1)<1e-10
    if i%2:assert np.max(abs(x-y))<1e-10
print('4000 radial simplex projections; all land in the edge graph and fix boundary charts.')

# Induced degree >=2 chain groups are literally unchanged when attaching a graph.
for j in range(360):
    A=subcomplex([s for s in combinations(range(7),4) if r.random()<.2])
    B=A|subcomplex([s for s in combinations(range(9),2) if r.random()<.55])
    high=lambda T:{s for s in T if len(s)>=3}
    assert high(A)==high(B)
    # Old triangle boundaries land entirely in old edges (even though new edges exist).
    assert all(f in A for t in B if len(t)==3 for f in combinations(t,2))
for j in range(600):
    th=np.linspace(0,2*np.pi,201)
    m=int(r.integers(-4,5)); z=np.exp(1j*m*th)*(1+.4*np.cos(3*th))+0.29*np.exp(-2j*th)
    assert abs((np.unwrap(np.angle(z))[-1]-np.unwrap(np.angle(z))[0])/(2*np.pi)-m)<1e-9
print('360 induced-chain inclusions and 600 meridian tests under nonvanishing perturbations.')

import numpy as np
r=np.random.default_rng(8026)
# Smooth sign-changing normal for one nonsmooth V-shaped graph:
# E(t²-x²)sign(t) plus a compensating negative bump on t<|x|.
# More simply: g=E(t−x)E(t+x)−[E(x−t)+E(−x−t)].
# Smooth and correct sign for t−|x|, including t=|x|; t and x range bounded.
def E(a):return np.exp(-1/np.maximum(1e-9,a))*(a>0)
def g(x,t):return E(t-x)*E(t+x)-E(x-t)-E(-x-t)
for j in range(2000):
    x=r.uniform(-.4,.4); d=r.choice([-1,1])*r.uniform(.04,1.1); t=abs(x)+d
    assert np.sign(g(x,t))==np.sign(d) and g(x,abs(x))==0
ang=np.linspace(0,2*np.pi,1001)
for j in range(60):
    x=r.uniform(-.4,.4); rho=r.uniform(.25,.9);t=abs(x)+rho*np.cos(ang);v=rho*np.sin(ang)
    old=g(x,t)
    for z in np.linspace(0,1,7):
        h=(1-z)*old+z*(t-abs(x))+1j*v
        assert min(abs(h))>1e-9
        winding=(np.unwrap(np.angle(h))[-1]-np.unwrap(np.angle(h))[0])/(2*np.pi)
        assert abs(winding-1)<1e-8
print('2000 sign tests of a C-infinity normal at a Lipschitz corner; 420 degree-one meridians under seven stages of the sign homotopy.')

# At fixed x, the max of an arbitrary finite family of affine forms can have a
# smooth sign separator: all t-l_j positive on the epigraph; some negative below.
for j in range(180):
    slopes=np.linspace(-.6,.6,4); lines=slopes*r.uniform(-.3,.3)+r.uniform(-.2,.2,4)
    phi=max(lines);ang=np.linspace(0,2*np.pi,401); rad=r.uniform(.4,.8)
    d=phi+rad*np.cos(ang)[:,None]-lines
    gs=np.prod(E(d),axis=1)-np.sum(E(-d),axis=1)
    beta=gs+1j*rad*np.sin(ang)
    assert min(abs(beta))>1e-6 and abs(np.sum(np.angle(beta[1:]/beta[:-1]))/(2*np.pi)-1)<1e-8
print('180 meridians of independent four-facet convex graph sign separators.')

