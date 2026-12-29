import sympy as s
t=s.Symbol('t',real=True)
i=s.I
a,b,c=(3441+i*5994+(686-578*i)*t,5285-4722*i+(-201+263*i)*t,-720+1215*i+(-1842-2376*i)*t)
def norm(x):return s.expand(x*s.conjugate(x))
L=norm(a)+norm(b)+norm(c)
for j in range(6):
 z=((1+i*s.sqrt(3))/2)**j
 y=-a*z**2+s.conjugate(c)*z**4-s.conjugate(b)*z**5
 d4=s.expand(3*L-norm(y))
 p=s.expand(d4-2*L if j%2 else 4*s.Rational(48,100)*L-d4)
 coeff=[p.subs(t,0),p.subs(t,0)+p.coeff(t,1)/2,p.subs(t,1)]
 assert all(s.sign(v)==1 for v in coeff)
 print(j,[float(v)for v in coeff])
