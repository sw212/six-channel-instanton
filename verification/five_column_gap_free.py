import numpy as np
rng=np.random.default_rng(1926)
count=0
gapless=0
for M in (3,4,5,8,16):
    for trial in range(100):
        C=np.exp(1j*rng.uniform(-np.pi,np.pi,(M,5)))
        C=C*np.conj(C[0])
        e=np.ones(5)/np.sqrt(5)
        i=trial%5
        v=5*np.eye(5)[i]-np.sqrt(5)*e
        t=0.2*(rng.normal()+1j*rng.normal())
        k=v+t*e
        other=rng.normal(size=5)+1j*rng.normal(size=5)
        Q=np.linalg.qr(np.column_stack((k,other)))[0]
        r=np.linalg.norm(C@Q,2)
        z=C@k
        w=C@e/np.sqrt(5)
        A=np.eye(M,dtype=complex)-np.outer(w,np.eye(M)[0])
        assert np.allclose(C@v,A@z,atol=1e-11)
        assert np.isclose(np.linalg.norm(A,2),np.linalg.norm(w))
        R=np.tile(C[:,i,None],(1,5))
        s=np.linalg.svd(C,compute_uv=False)
        defect=np.linalg.norm(C-R,'fro')**2
        assert np.isclose(defect,2*np.real(np.vdot(C[:,i],C@v)))
        S=np.sum(s[1:]**2)
        assert S<=defect+1e-10
        assert S<=5*(M-np.linalg.norm(w)**2)+1e-10
        if r<np.sqrt(5):
            assert defect<=2*np.sqrt(20*M*(M-1))*r/np.sqrt(1-r*r/5)+1e-10
            assert r+1e-10>=S/np.sqrt(80*(M-1)*(M-S/5)+S*S/5)
            gapless+=1
        count+=1
# Verify contact-compatible rank-one configurations with no singular gap.
for M in (3,4,8):
    C=np.ones((M,5),dtype=complex)
    e=np.ones(5)/np.sqrt(5)
    v=5*np.eye(5)[0]-np.sqrt(5)*e
    Q=np.linalg.qr(np.column_stack((v,np.array([0,1,-1,0,0]))))[0]
    assert np.linalg.norm(C@Q)<1e-12
    assert np.linalg.matrix_rank(C)==1
print(f"{count} rectangular contact-compatible reference fixtures")
print(f"{gapless} local finite-residual contact inequalities")
print("3 exact rank-one gapless fixtures")
print("Finite local diagnostics; nontrivial global reference guaranteed by the analytic hypothesis, not simulated.")

