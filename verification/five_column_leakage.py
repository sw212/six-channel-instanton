from math import sin, cos, pi, sqrt
from itertools import combinations
n=0
err=constant=0.
for M in range(3,101):
    constant=max(constant,2*sqrt(80/3)*(1+1/sqrt(M)))
    for i in range(5):
        lhs=rhs=0.
        for r in range(M):
            p=[sin((r+1)*(j+1)*1.234567+i)*pi*2 for j in range(5)]
            for j in range(5):
                lhs+=(cos(p[j])-cos(p[i]))**2+(sin(p[j])-sin(p[i]))**2
                rhs+=2*(1-cos(p[j]-p[i]))
        err=max(err,abs(lhs-rhs))
        assert abs(lhs-rhs)<1e-10
        n+=1
g=0
for inds in combinations(range(5),3):
    a=[[5*int(r==i)-1 for r in range(5)] for i in inds]
    G=[[sum(x*y for x,y in zip(v,w)) for w in a] for v in a]
    det=G[0][0]*(G[1][1]*G[2][2]-G[1][2]*G[2][1])-G[0][1]*(G[1][0]*G[2][2]-G[1][2]*G[2][0])+G[0][2]*(G[1][0]*G[2][1]-G[1][1]*G[2][0])
    assert det==6250
    g+=1
assert n==490 and g==10 and constant<17
print(f'{n} phase-defect checks; all {g} Gram determinants equal 6250')
print(f'Identity discrepancy < 1e-10; constant bound {constant:.9f} < 17')

