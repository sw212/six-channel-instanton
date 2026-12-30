# Charged-plane incidence and two-bubble gradient bounds

Stefan Welsh · 30 December 2026 · AI-assisted research companions, human review pending. The original charge-one existence proof remains unchanged.

# Part I. Charged-plane incidence and the exact five-column constant-matrix minimax

06V-XVIII · Stefan Welsh · 30 December 2026 · AI-assisted research addendum; human review pending.

This is a bundle/residual theorem, not an ASD existence claim. The constant-matrix equality is an optimized result over arbitrary reference fields, not a statement that a given reference is optimal.

Let $C:S^4\to M_{M,5}(\mathbb C)$ be continuous, not necessarily a phase matrix, and let $K$ be a continuous rank-two subbundle of the trivial five-bundle with second Chern number $n$. Write $r(x)=\|C(x)|_{K_x}\|$, $\rho=\sup_x r(x)$. For another (possibly moving) complex two-plane bundle $L$ in the same trivial bundle, write $j=\langle c_2(L),[S^4]\rangle$. If $n+j\ne0$, at some $x$ we have $K_x\cap L_x\ne0$ and hence
$$
 \rho\ge\inf_x\sigma_{\min}(C(x)|_{L_x}).
$$
All singular values are ordered decreasingly and padded by zero to the five singular values of the domain (the square roots of the eigenvalues of $C^*C$). On a restricted plane the minimum likewise means the smallest singular value including zeros.

**Proof.** If there are no contacts, projection embeds $K$ in $L^\perp$ (rank three) with line complement. Every line bundle here has vanishing first Chern class, so $c_2(L^\perp)=c_2(K)$ by Whitney, but $c_2(L^\perp)=-c_2(L)$. This contradiction does not require residual smallness, a singular-value gap, or transversality.

## Signed contacts

 For smooth transverse data the signed number of contacts is $-(n+j)$, with the usual complex orientations and the projection from $K$ to $L^\perp$. To see the sign, on the bundle of lines $p:\mathbb P(K)\to S^4$ let $u=c_1(\ell^*)$ for the tautological line. The projection section of $\ell^*\otimes p^*L^\perp$ vanishes precisely on intersection lines. Its oriented zero number is its top Chern number. In this six-dimensional total space,
$$
c_3(\ell^*\otimes p^*L^\perp)=u^3+u p^*c_2(L^\perp)
=-u p^*(c_2(K)+c_2(L)).
$$
Indeed the complex rank-one quotient $p^*K/\ell$ has first Chern class $u$, hence $p^*c_2(K)=-u^2$. The dual tautological line restricts to degree $+1$ on each projective line. Integration proves the formula. A two-dimensional intersection would generate a full projective line of zeros and cannot occur for a transverse section of the same real rank as the total-space dimension. Thus transverse zeros correspond one-to-one with base contacts, with at least $|n+j|$ distinct points. The unsigned count is not asserted for arbitrary nontransverse data.

## Direct phase-pair test

 For each pair of coordinate columns $a,b$ take the constant plane $L_{ab}$. If $n\ne0$, there exists a (pair-dependent) point where
$$
 M-|C_a^*C_b|=\sigma_{\min}([C_a,C_b])^2\le r(x)^2
$$
for unit-modulus columns, by the explicit $2\times2$ Gram matrix. In particular $\min_\theta\|C_a-e^{i\theta}C_b\|\le\sqrt2\rho$ somewhere for *each* pair, not at a common point. A single pair uniformly below correlation $M-\rho^2$ excludes that residual bound. This can detect a rank-two constant phase matrix where $\sigma_3=0$ makes XVI's tail substitution using $m$ vacuous. For any fixed pair the restricted operator changes by at most the operator norm sampling error; no eigenvector tracking is needed.

## Separated spectral cutoff: necessary and sufficient

 Suppose $\max_x\sigma_3(C(x))<R<\min_x\sigma_2(C(x))$ for some $R$. Let $E$ be the rank-three spectral bundle of the lowest three eigenvalues of $C^*C$, and $L=E^\perp$. There exists a rank-two reference of prescribed charge $n$ with $\rho<R$ if and only if $\langle c_2(E),[S^4]\rangle=n$. Necessity is the preceding theorem because $\sigma_{\min}(C|_L)=\sigma_2$; alternatively directly project $K$ injectively into $E$. For sufficiency, every complex rank-three bundle over the real four-sphere has a nowhere-zero section. Trivialize it on two hemispheres: the transition image of a unit vector on the equator gives a map $S^3\to S^5$, nullhomotopic since $3<5$, which extends to the opposite ball. Its orthogonal complement $K\subset E$ has $c_2(K)=c_2(E)$ and $\rho\le\max\sigma_3<R$. This says nothing about a connection constraint on $K$ or the case when the cutoff touches the spectrum.

## Constant-matrix minimax

 For a constant $M\times5$ matrix $C_0$ and any $n\ne0$, the minimum, over all continuous rank-two references of charge $n$, of $\sup_x\|C_0|_{K_x}\|$ is exactly $\sigma_2(C_0)$. Choose constant $L$ spanned by two leading right singular vectors for the lower bound, allowing ties. For the upper bound, choose the fixed four-plane spanned by the four trailing right singular vectors and put in it the pullback of the quaternionic Hopf line under a sphere map of suitable signed degree. This gives any specified $n$ and $\|C_0|_{K_x}\|\le\sigma_2(C_0)$ pointwise. Thus the minimum is attained. This uses no singular gap, phase assumption or differentiability. It does not yield equality for a variable matrix field or for a prescribed reference. For $n=0$ the separate answer is $\sigma_4(C_0)$, by the ordinary minimax principle using a constant bottom two-plane.

## An orientation check in a transverse model

Write the standard Hopf two-plane in the first four coordinates, in its affine chart with ordered complex coordinates $(a,b)$, as the span of the columns of
$$
 \begin{pmatrix}1&0\\0&1\\a&b\\-\bar b&\bar a\\0&0\end{pmatrix}.
$$
Compactify this chart by the plane spanned by $e_3,e_4$. Give the chart its complex coordinate orientation and the line fibre its complex orientation. Projection of the constant vector $e_3$ to this Hopf plane, in the normalized orthonormal frame, has components proportional to $(\bar a,\bar b)$, so its unique zero has index $+1$ and $n=1$. Take $L=\operatorname{span}(e_1,e_5)$. Its only contact is at $(a,b)=(0,0)$, along the first displayed column. With line coordinate $(1,w)$, the incidence equations in the complement are $(w,a+bw,-\bar b+\bar a w)=0$. Their derivative has real determinant $-1$: a permutation of complex coordinate blocks preserves orientation, and $b\mapsto-\bar b$ reverses it. The plane at infinity has no contact. This independently fixes the sign of the abstract formula in this orientation.

**Checks and sources.** The companion script verifies the orientation calculation, phase-pair identities and constant-matrix formulas on repeated, zero and separated spectra. Numerical fixtures test those computations, not bundle topology. No claim of priority, optimal variable-field formula, or connection-preserving deformation is made.

Topological background (Whitney product, naturality and Euler class): Allen Hatcher, [Vector Bundles and K-Theory, Theorem 3.2 and §3.2](https://pi.math.cornell.edu/~hatcher/VBKT/VB.pdf#page=82). The derivations above give the particular bundle-contact and signed count formulas rather than invoking an unverified contact heuristic.


# Part II. Phase-gradient lower bounds at each charge-two instanton core

**06V-XIX · 30 December 2026.** Consider the round unit four-sphere in the stereographic chart in which the two equal-scale 't Hooft centres are fixed at $p=\pm e_1$. The potential of the exact anti-self-dual (ASD) connection is
$$
 f_\ell(x)=1+\frac{\ell^2}{|x-e_1|^2}+\frac{\ell^2}{|x+e_1|^2}.
$$
The charge-two chart of 06V-VIII has $\ell=2\sqrt{1-s}/(1+s)$, $0\le s<1$. No phase realization of this connection is assumed to exist.

Suppose a smooth matrix $C$ of unit-modulus entries has $N\ge4$ columns and positive singular gap $g=\sigma_{N-2}-\sigma_{N-1}$. Suppose the projected connection on the rank-two bottom right singular bundle is gauge-equivalent to the indicated ASD connection in this chart, not merely of the same charge. Lift the phases to a real array $\Phi$ on the simply connected sphere. Set $\Psi=\Phi(I-\mathbf1\mathbf1^T/N)$, $H(X,Y)=\langle d_X\Psi,d_Y\Psi\rangle_F$ and $L=\max_{|X|=1}\sqrt{H(X,X)}$ for the round norm. Different phase lifts give the same derivatives.

**Local budget.** In either shrinking stereographic ball $B(p,R\ell)$, $R>0$ fixed,
$$
 \liminf_{\ell\to0}\int_{B(p,R\ell)}g^{-4}\sqrt{\det H}\,d\mathrm{vol}
 \ \ge\ \frac{2\pi^2}{3}
 \left(1-\frac{3}{(1+R^2)^2}+\frac{2}{(1+R^2)^3}\right).
$$
The determinant is taken in a round orthonormal basis. Each of two fixed disjoint neighbourhoods of the centres must therefore supply a budget at least $2\pi^2/3$ in the limit.

**Pointwise core bound.** At each centre separately, for every $\ell$ in the family,
$$
 \ell\,\frac{L(p)}{g(p)}\ \ge\ \sqrt{2}\,\sqrt{1+\ell^2/4}.
$$
In particular, a uniformly positive gap forces gradient growth of order at least $\ell^{-1}$ at both specified points, not just somewhere on the sphere. If $L(p)\le A$, then $g(p)\le A\ell/(\sqrt{2}\sqrt{1+\ell^2/4})$ there.

## Why row motion alone may be removed

Exponentiating $\Psi$ multiplies $C$ on the left by a diagonal unitary. This fixes $C^*C$, its bottom projector $P$ and the actual connection $P\,d$. A column rephasing does not have this property. In any direction the off-diagonal derivative $T_X=(1-P)d_XP|_{\operatorname{im}P}$ satisfies $\|T_X\|_F\le \sqrt{H(X,X)}/g$ by the singular-gap estimate of 06V-XVII. Consequently the pullback Grassmann trace metric is bounded as a quadratic form by $g^{-2}H$. Its four-volume density is at most $g^{-4}\sqrt{\det H}$. For complementary complex ranks at least two, [Lim, Jung and Yang, Theorem S2(a)](https://arxiv.org/html/2612.21554v1) gives the comass $3/(2\pi^2)$ for $\operatorname{ch}_2$ in precisely this trace metric. For an ASD connection in the normalization $\int |F|^2=8\pi^2|k|$, the absolute second Chern character density equals $|F|^2/(8\pi^2)$. Therefore
$$
 |F|^2\le 12g^{-4}\sqrt{\det H}\le 12(L/g)^4 .
$$

## Energy in each ball

At either centre $x=p+\ell X$, the potential converges smoothly on compact annuli to $1+|X|^{-2}$. The rescaled Euclidean energy density tends there to $48/(1+|X|^2)^4$, the charge-one BPST density in this normalization. It integrates to $8\pi^2$: the radial area factor in four dimensions is $2\pi^2 r^3$. The four-dimensional curvature energy measure is conformally invariant. Integrating first on compact annuli inside $|X|<R$, then exhausting the punctured ball using positivity, gives the stated lower bound after division by 12. The enclosed fraction is the primitive of $6u/(1+u)^4$ vanishing at $u=0$, evaluated at $u=R^2$. Sending $R$ to infinity proves the fixed-neighbourhood assertion. These arguments alone give $\liminf\ell\sup_{B(p,R\ell)}L/g\ge\sqrt2$ by approaching $X=0$ through fixed nonzero $X$.

## The removable centre at finite scale

For the stronger pointwise statement, fix $\ell>0$ and write $u=x-p$, $r=|u|$. In a neighbourhood of $p$ the other pole is a smooth term $h(u)=1+\ell^2/|2p+u|^2$ with $h(0)=1+\ell^2/4$. Compare the potentials $f=\ell^2/r^2+h(u)$ and $f_0=\ell^2/r^2+h(0)$. Their logarithmic difference is the smooth function
$$
 \log\!\left(1+\frac{r^2(h(u)-h(0))}{\ell^2+r^2h(0)}\right)=O(r^3),
$$
whose first and second derivatives are $O(r^2)$ and $O(r)$. In the same singular 't Hooft gauge the gauge potential is a fixed linear combination of first derivatives of $\log f$ (see [Jackiw, Nohl and Rebbi](https://doi.org/10.1103/PhysRevD.15.1642)). Thus $A-A_0=O(r^2)$, $d(A-A_0)=O(r)$ and $A_0=O(r^{-1})$. The difference of curvatures is $O(r)$, including the commutator term. Multiplying a potential by a constant has no effect on $A$; the comparison is exactly a BPST core of scale $\ell/\sqrt{h(0)}$. Continuity of the regular curvature norm at the removable centre now gives the exact Euclidean density $48 h(0)^2/\ell^4$ there. The stereographic round conformal factor $2/(1+|x|^2)$ equals one at $p$. Applying the pointwise comass estimate proves the finite-scale assertion.

The accompanying independent calculation checks the radial bi-Laplacian normalization symbolically, compares the exact two-pole density to its centre limit at 72 rational near-core points, and distinguishes row from column rephasing on an explicit complex Gram matrix. These finite checks do not supply a phase realization, prove optimality within phase matrices, or make a claim about arbitrary conformal representatives. AI-assisted research manuscript; not human peer reviewed.


## Reproduce

Run `python3 verification/five_column_incidence.py` and `python3 verification/two_bubble_gradient.py` (NumPy and SymPy), and compare with the corresponding hyphenated reference logs.
