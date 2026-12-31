import numpy as np
r=np.random.default_rng(63100)
# R^2-valued convex normal approximants; each summand dominates common point scale.
for i in range(2000):
    ang=r.uniform(-np.pi,np.pi); a=np.array([np.cos(ang),np.sin(ang)])
    dirs=ang+r.uniform(-.69,.69,8); e=np.stack([np.cos(dirs),np.sin(dirs)],axis=1)
    f=r.uniform(0,1); amp=f+r.uniform(0,2,8); weights=r.dirichlet(np.ones(8))
    b=(weights*amp)@e
    assert b@a>=.75*f and np.linalg.norm(b)>=.75*f
for i in range(200):
    w=r.uniform(-.6,.6,2); U=np.array([abs(w[0])+abs(w[1])*.1,max(w[1],w[0]*.3)])
    th=np.linspace(0,2*np.pi,601); phi=th+.58*np.sin(4*th+w[0]); rad=.1+np.sin(th+w[1])**2
    R=np.exp(1j*th); b=rad*np.exp(1j*phi)
    for t in [0,.1,.5,.84,1]:
        h=t*b+(1-t)*R
        assert min(abs(h))>.07 and abs(sum(np.angle(h[1:]/h[:-1]))/(2*np.pi)-1)<1e-7
print('2000 positive-dot compensation checks; 1000 degree-one transverse homotopies. Finite diagnostics only.')
# Check exact local coordinate argument and hard quantitative angular bound
# using deterministic representative rational data, independent of winding samples.
from fractions import Fraction as Q
from random import Random
gen=Random(310631)
for i in range(600):
    x,y,z,v=(Q(gen.randint(-30,30),17) for _ in range(4))
    # v=n2+z^2-w1*n1 transforms z=n1, weak tilt, strong normal.
    n1=z;n2=v-z*z+x*z
    assert n2+n1*n1-x*n1==v and n1==z
    u=abs(x)/5+abs(y)/7; d=z-u
    # sign choices in 1D slice, any convex sum stays on its half-ray
    b=d**3
    for h in [Q(1,7),Q(1,2),Q(6,7)]:assert (h*b+(1-h)*d)*d>=d*d*(1-h)
for i in range(600):
    # If direction differs by at most |R|/8, obtain dot cosine >=7/9>3/4.
    x,y=gen.randint(2,51),gen.randint(2,51); c,d=gen.randint(-9,9),gen.randint(-9,9)
    e,g=Q(c*x,144),Q(d*y,144); n=x*x+y*y
    assert e*e+g*g<=Q(n,64)
    dot=x*(x+e)+y*(y+g)
    assert dot>0 and dot*dot>=Q(9,16)*n*((x+e)**2+(y+g)**2)
print("600 exact vertical shears, 1800 sign homotopies and 600 rational angular-cap inequalities.")
