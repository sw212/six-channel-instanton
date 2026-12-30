import numpy as np
rng=np.random.default_rng(2026)
def sample(m,n):
    return rng.normal(size=(m,n))+1j*rng.normal(size=(m,n))
count=0
curv=0
for m,n in [(3,5),(4,5),(5,5),(6,6),(8,6),(7,9)]:
    for i in range(80):
        C=sample(m,n)
        U,s,Vh=np.linalg.svd(C,full_matrices=True)
        s=np.pad(s,(0,n-len(s)))
        V=Vh.conj().T
        g=s[n-3]-s[n-2]
        assert g>0
        blocks=[]
        for j in range(4):
            E=sample(m,n)
            dG=V.conj().T@(E.conj().T@C+C.conj().T@E)@V
            T=-dG[:n-2,n-2:]/(s[:n-2,None]**2-s[n-2:]**2)
            assert np.linalg.norm(T,'fro')<=np.linalg.norm(E,'fro')/g+1e-10
            Eh=U.conj().T@E@V
            for a in range(n-2):
                for ii in range(n-2,n):
                    term=s[a]*Eh[a,ii]
                    if ii<m:term+=s[ii]*np.conj(Eh[ii,a])
                    assert abs(dG[a,ii]-term)<1e-9
            blocks.append(T)
            count+=1
        Fs={(i,j):blocks[i].conj().T@blocks[j]-blocks[j].conj().T@blocks[i] for i in range(4) for j in range(i+1,4)}
        four=2*np.trace(Fs[0,1]@Fs[2,3]-Fs[0,2]@Fs[1,3]+Fs[0,3]@Fs[1,2])
        assert abs(four)<=sum(np.linalg.norm(F,'fro')**2 for F in Fs.values())+1e-9
        curv+=1
print(f"{count} differentiated rectangular Gram block and gap bounds")
print(f"{curv} complementary curvature-pair estimates")
print("Local numerical diagnostics, not a computation of the global second Chern class.")

from itertools import combinations
for m,n in [(3,4),(5,5),(6,6),(9,5)]:
    for j in range(50):
        A=rng.normal(size=(m,n))
        B=A-A.mean(axis=0)-A.mean(axis=1)[:,None]+A.mean()
        v=sum((A[i,k]-A[i,l]-A[h,k]+A[h,l])**2 for i,h in combinations(range(m),2) for k,l in combinations(range(n),2))/(m*n)
        assert np.isclose(v,np.linalg.norm(B,'fro')**2)
        row=rng.normal(size=(m,1));col=rng.normal(size=(1,n))
        D=A+row+col
        assert np.allclose(D-D.mean(axis=0)-D.mean(axis=1)[:,None]+D.mean(),B)
print("200 phase-plaquette variance and rephasing identities")
pauli=[np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
T=[np.eye(2)/np.sqrt(2)]+[1j*a/np.sqrt(2) for a in pauli]
F={(i,j):T[i].conj().T@T[j]-T[j].conj().T@T[i] for i in range(4) for j in range(i+1,4)}
assert all(np.isclose(np.linalg.norm(a,'fro')**2,2) for a in F.values())
assert np.isclose(abs(2*np.trace(F[0,1]@F[2,3]-F[0,2]@F[1,3]+F[0,3]@F[1,2])),12)
print("Quaternionic tangent-plane trace-metric normalization checked")
