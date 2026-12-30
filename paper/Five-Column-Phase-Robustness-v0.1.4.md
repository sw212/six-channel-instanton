# Quantitative robustness of the five-column phase obstruction

Stefan Welsh · 30 December 2026 · AI-assisted research draft; independent human review pending.

The exact topological minimality theorem of the [charge-one manuscript, v0.1.2](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.2) excludes five phase columns with a rank-two kernel of nonzero second Chern class. This companion extends that lower bound to approximate rank, and gives a rigorous finite-mesh rejection test for fits to a specified nontrivial projector. Both conclusions concern continuous rectangular matrices, independently of any ASD or connection hypothesis.

## 1. Quantitative leakage and contact points

This note concerns continuous unit-phase $M\times5$ matrices on $S^4$, $M\ge3$, whose bottom two right singular directions form a bundle $K$ with $c_2(K)\ne0$, separated by $\sigma_3>\sigma_4$. Singular values are decreasing and padded on the right. Write $m=\inf\sigma_3$ and $\delta=\sup\sigma_4$. Then
$$
  \delta\ \ge\ f_M(m):=\frac{m^2}{\sqrt{20M(M-1)+m^4/5}}
    \ \ge\ \frac{3m^2}{\sqrt{185}\,M}.
$$
This improves $2m^2/(17M)$ in the earlier working estimate. It is an obstruction, not a globally optimal constant or a construction. Neither smoothness nor an ASD equation is used.

**Topology.** Dephase the first row by a continuous diagonal unitary on the right. Singular values do not change and the kernel-direction bundle is carried isomorphically, even though its connection need not be preserved. Take $e=(1,1,1,1,1)/\sqrt5$, $H=e^\perp$. If $\delta<\sqrt5$, then for every $k\in K$ the first coordinate of $Ck$ gives $\sqrt5|e^*k|\le \sigma_4\|k\|$. Thus orthogonal projection $K\to H$ embeds it as a rank-two bundle $L$. By Whitney's formula in the trivial rank-four $H$, $H^2(S^4;\mathbb Z)=0$ implies $c_2(L^\perp\cap H)=-c_2(K)\ne0$. For every $i$, projecting $v_i=5e_i-\sqrt5 e$ onto this complex rank-two complement produces a global section. Its nonzero Euler class forces a zero, so $v_i\in L$ there. Any three of the $v_i$ have Gram determinant $6250$; hence at least three distinct contact points are required for the five sections. This argument applies throughout $\delta<\sqrt5$, including beyond the smaller range of the earlier uniform contact estimate.

**Sharper row estimate.** At a contact let $k=v_i+t e\in K$, $z=Ck$, and let $w=Ce/\sqrt5$ be the vector of row means. Then $w_1=1$, $z_1=\sqrt5t$, $\|w\|\le\sqrt M$, and exactly
$$
 Cv_i=(I-w e_1^*)z.
$$
Here $e_1$ on the right is the first output coordinate in $\mathbb C^M$. The lower block of this matrix is $[-w_{2:M},I_{M-1}]$, its top row is zero. Hence its squared operator norm is $1+\|w_{2:M}\|^2=\|w\|^2$. This uses the first-row cancellation rather than estimating the two terms separately. Also
$$
 \|k\|^2=20+|t|^2\le20+\sigma_4^2\|k\|^2/5 .
$$
Let $R$ repeat the $i$th column in each of the five positions. Unit modulus gives the exact squared Frobenius defect $2\operatorname{Re}\sum_r\overline{C_{ri}}(Cv_i)_r$; its first summand vanishes. The best-rank-one residual and Cauchy–Schwarz imply, at each of the three or more contacts,
$$
 \sum_{j=2}^5\sigma_j^2
 \ \le\ \|C-R\|_F^2
 \ \le\ \frac{2\sqrt{20M(M-1)}\,\sigma_4}
                    {\sqrt{1-\sigma_4^2/5}}.
$$
The left side dominates $2m^2$. Replacing the increasing right side by its value at $\delta<\sqrt5$, squaring and rearranging proves $\delta\ge f_M(m)$. For $\delta\ge\sqrt5$ the same inequality is trivial because $f_M(m)<\sqrt5$. Finally $m^2\le5M/3$ from the squared Frobenius norm $5M$, giving $20M(M-1)+m^4/5\le(185/9)M^2$. In particular the earlier $17M$ estimate follows. At $\delta\le\sqrt5/2$, the displayed local coefficient is at most $2\sqrt{80/3}\,M<11 M$ instead of $17M$.

**Local scaling example, not global sharpness.** Take five rows $\exp(itp)$, $\exp(-itp)$, $\exp(itq)$, $\exp(-itq)$, and $(1,1,1,1,1)$, with $p=(0,1,-1,0,0)$, $q=(0,0,0,1,-1)$, exponentials entrywise. At $t\to0$, the rank-three first-order truncation has error $O(t^2)$; the normalized differences of the second and third columns and of the fourth and fifth columns are exact right singular vectors with singular values $2|\sin t|$. The leading singular value is bounded away from zero. Thus $\sigma_3=\Theta(|t|)$, $\sigma_4,\sigma_5=O(t^2)$, and $C(4,-1,-1,-1,-1)^T=O(t^2)$. The pointwise square-root scale cannot be improved solely by a triangle-defect argument. This matrix does not carry a nonzero Chern bundle and yields no claim about the globally optimal exponent or constant.

Independent diagnostics checked the phase-defect identity over 490 deterministic matrix/coordinate fixtures and all ten simplex triples, with maximal numerical identity discrepancy 1.71×10^-13; the uniform constant bound follows analytically. This is a working robustness criterion for approximate rank, not a replacement for the existing exact six-channel existence theorem. Numerical use requires a globally continuous gapped singular-projector bundle with independently verified nonzero second Chern class, not merely unrelated sampled matrices.

## 2. Finite-mesh rejection

**Inputs.** Fix a verified finite $h$-net $V\subset S^4$, in the round metric, and a known rank-two orthogonal projector $Q:S^4\to M_5(\mathbb C)$ with $c_2(\operatorname{im}Q)\ne0$ and verified operator-norm Lipschitz constant $\Lambda$. Suppose the proposed continuous phase matrix $C:S^4\to M_{M\times5}(\mathbb C)$, $M\ge3$, has verified operator-norm Lipschitz constant $L$ and satisfies $\|A_v-C(v)\|\le\eta$ at the given samples. All matrices and the reference projector must use the same global ambient identification. Set $D=\eta+Lh$, $S=\sqrt{5M}$. For each $v\in V$ obtain certified lower bounds $\alpha_v\le\sigma_3(A_v)$ and upper bounds $\beta_v\ge\sigma_4(A_v)$, $r_v\ge\|A_vQ(v)\|$.

**Test.** Define
$$
a_v=\alpha_v-D,\qquad R_v=r_v+D+S\Lambda h,\qquad
a=\min_v a_v,\quad b=\max_v\min(\beta_v+D,R_v).
$$
If $R_v<a_v$ at every vertex, then the bottom-two right singular bundle of any admissible extension is globally gapped and isomorphic to $\operatorname{im}Q$. Consequently, if also
$$
b<f_M(a)=\frac{a^2}{\sqrt{20M(M-1)+a^4/5}},
$$
no continuous unit-phase extension can satisfy all the supplied bounds. The strict inequalities must be certified, not evaluated with unbounded floating-point error.

**Proof.** For any $x\in S^4$, choose $v\in V$ within distance $h$. Singular-value perturbation gives $\sigma_3(C(x))\ge a_v$ and $\sigma_4(C(x))\le\beta_v+D$. Since $\|C(x)\|\le\|C(x)\|_F=S$, the triangle inequality gives
$$
\|C(x)Q(x)\|\le r_v+\|C(x)-A_v\|+\|C(x)\|\|Q(x)-Q(v)\|\le R_v.
$$
The min-max principle gives $\sigma_4(C(x))\le\|C(x)Q(x)\|$. Thus $R_v<a_v$ guarantees the global singular gap. Write $P(x)$ for the continuous bottom-two right projector. For $z\in\operatorname{im}Q(x)$, the two singular subspaces have orthogonal images under $C(x)$, so
$$
a_v\|(I-P(x))z\|\le\|C(x)z\|\le R_v\|z\|.
$$
It follows that $P(x):\operatorname{im}Q(x)\to\operatorname{im}P(x)$ is injective and hence invertible, continuously in $x$. Its inverse is bounded by $(1-(R_v/a_v)^2)^{-1/2}$ locally. This identifies the bundles and their second Chern classes. Finally $\inf\sigma_3(C)\ge a>0$, $\sup\sigma_4(C)\le b$; the theorem in Section 1 and monotonicity of $f_M$ require $b\ge f_M(a)$, proving rejection.

**Alternative projector test.** Where residuals are inconvenient, let $P_v$ be the sample bottom-two projector, $g_v=\sigma_3(A_v)^2-\sigma_4(A_v)^2$, and $E=(2S+\eta)D$. The Gram-matrix difference from $A_v^*A_v$ is at most $E$. If $g_v>E$, $\sigma_3(A_v)-\sigma_4(A_v)>2D$, and $\|P_v-Q(v)\|+\Lambda h+\sqrt2 E/(g_v-E)<1$ at every vertex, the same bundle identification follows. Indeed, for each of the two true bottom eigenvectors, its projection on the top sample eigenspace has norm at most $E/(g_v-E)$, by the eigenvector equation and the Gram eigenvalue perturbation inequality. The two-vector Frobenius bound yields the stated $\sqrt2$ factor. For equal-rank orthogonal projectors the largest principal-angle sine is their difference norm; therefore $\|P(x)-Q(x)\|<1$. Here one may use $b=\max_v(\beta_v+D)$ in the rejection test. Compute certified enclosures for each term.

These are sufficient rejection conditions for a specified nontrivial reference, not a test of arbitrary unlabelled local frames, nor a proof of feasibility when the inequalities fail. No arbitrary sampled projector field or empirical Lipschitz estimate supplies the global hypotheses. This extension is analytical; no new numerical instanton fit has been asserted. It does not change the exact six-channel existence theorem or claim global sharpness of the leakage constant.

## 3. Verification and limitations

From the repository root, run the following (NumPy required for the last two):

```bash
python3 verification/five_column_leakage.py
python3 verification/five_column_mesh.py
python3 verification/five_column_sharpening.py
```

 Compare the results with their included reference logs. The first checks 490 phase-defect identities and ten exact Gram determinants; the second checks 500 rectangular phase-matrix fixtures, with 500 direct residual and 500 Gram perturbation bounds. The third independently checks 8,318 exact identities, rational inequalities and local SVD fixtures. An independent AI-agent audit rederived the projection and Euler argument, constant, local example, Gram bound and min-max residual test. Numerical checks are local diagnostics, not certified global fits. Global statements are justified by the analytic proofs. No global sharpness, higher-charge phase construction, numerical Chern integration or change to the original proof is claimed.

## References

- S. Welsh, [Six channels realize the charge-one instanton, v0.1.2](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.2), December 2026.
- J. Milnor and J. Stasheff, [Characteristic Classes](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/milnorcc.pdf#page=65), Euler class and sections.
- [Singular-value perturbation, Lemma 3.4](https://congma1028.github.io/Teaching/STAT37797_2024/Lectures2021/spectral_method_l2_theory.pdf#page=10).

Stefan Welsh supplied the exact topological lower-bound argument; OpenAI ChatGPT and Codex agents developed and checked the extensions and prepared the manuscript and verification. Not human peer reviewed.
