---
title: "Curvature rank and conformal moduli of charge-two instantons"
subtitle: "Companion to Six channels realize the charge-one instanton"
author: "Stefan Welsh"
date: "Research draft · 30 December 2026 · v0.1.3"
geometry: margin=28mm
fontsize: 11pt
documentclass: article
toc: true
numbersections: true
---

# Introduction

The charge-one problem concerns an entrywise unit-modulus matrix field on the round four-sphere, of constant complex rank four and with a rank-two kernel carrying the actual BPST connection. The [v0.1.2 manuscript](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.2) gives an AI-audited, computer-assisted smooth existence proof and a topological lower bound. That manuscript and its finite certificates are unchanged by this companion.

Here we investigate the distinct higher-charge problem. The same matrix width and conditioning are sufficient for the topological bundle class of every nonzero charge, but not automatically for an exact ASD connection: the direct pullback ansatz is rigid and admits concentrating almost-ASD sequences. A curvature-rank obstruction gives an independent necessary diagnostic. At charge two we obtain a particularly explicit connection-level target: the entire rank-one locus is a round two-sphere, its restricted connection has a single gauge invariant, and the latter labels the ambient unframed conformal class by the two-vortex reduction.

The analytic deductions below use the cited classical ADHM, JNR and Witten results as inputs. The accompanying finite checks verify algebraic and numerical fixtures, not the global geometry. This is a research draft with AI review; independent human peer review is pending. No claim is made that any exact six-channel charge-two ASD realization has been constructed or excluded, nor of priority for the classical inputs.

# Higher charge, pullback rigidity and bubbling

**Scope.** A corollary of the established six-channel charge-one solution, plus a quantitative construction in a restricted pullback class. This is not a construction of a smooth higher-charge ASD connection.

## Theorem

Orient the round $S^4$ so the projected BPST connection of the charge-one phase matrix $C_1:S^4\to\mathbb C^{6\times6}$ is ASD and $\langle c_2(K_1),[S^4]\rangle=1$. Let $P$ denote the orthogonal projector onto $K_1=\ker C_1$. All entries of $C_1$ have modulus one and its rank is four everywhere.

1. For every nonzero integer $k$, the minimum number of rows and columns for a continuous unit-modulus matrix of constant rank with a rank-two kernel of second Chern number $k$ is six. It is attained by a smooth square matrix of rank four, and its extreme singular values agree with those of $C_1$ over the sphere.

2. For any smooth $f:S^4\to S^4$, the connection induced by $C_1\circ f$ is the pullback of BPST. If it is nonflat and ASD for the round domain metric, $f$ is an orientation-preserving Möbius transformation. In particular its charge is one. If it is ASD and $f$ has no regular point, it is flat; equivalently every derivative has rank at most one.

3. For every fixed positive integer $k$, there are smooth degree-$k$ maps $f_\varepsilon$ such that the induced phase matrices have the same uniform conditioning bounds as $C_1$, and $\int_{S^4}|(f_\varepsilon^*F_1)^+|^2\,d\mathrm{vol}=O_k(\varepsilon^4).$    For $k>1$ this infimum is zero but unattained in the degree-$k$ pullback class. Under the standard Yang–Mills normalization the energies tend to $8\pi^2 k$. This is a bubbling sequence, not a smooth limit of charge $k>1$.

The self-dual analogue reverses orientations and the charge sign.

## Proof of topological sharpness

The earlier rectangular lower bound applies to every nonzero second Chern number, not just one. Dephase the first row by a continuous unitary diagonal matrix. For at most four columns the two-dimensional kernel lies in a trivial bundle of rank at most three; the complement has rank at most one, so its Chern classes vanish on $S^4$. For five columns the complement inside the first-row hyperplane is complex rank two with nonzero Euler class. Project the constant vector $(4,-1,-1,-1,-1)^T$ onto that complement. At a zero the vector lies in the kernel; equality in the triangle inequality forces every row to be proportional to the all-ones row, contradicting rank three. The cokernel in the trivial row bundle must similarly have rank at least two, because a line or zero complement would force the image and kernel classes to vanish. Thus $N\geq6$ and $M\geq N$ if the kernel has rank two and its second Chern number is nonzero.

Choose any smooth degree-$k$ self-map of the sphere. The matrix $C_k=C_1\circ f$ has kernel $f^*K_1$. Naturality of $c_2$ gives charge $k$; nonzero degree makes $f$ onto, so all singular-value extrema and the unit-modulus rank constraints are exactly preserved. Also $P_k=P\circ f$, and the Grassmannian connection $P_kd$ is $f^*(Pd)$, with curvature $f^*F_1$.

## Rigidity of an ASD pullback

In an oriented orthonormal target frame, the three Lie-algebra components of $F_1$ span $\Lambda^-$ at every point, as follows directly from the nonvanishing BPST curvature scalar times the anti-self-dual 't Hooft basis. In particular if $f^*F_1$ is ASD, every pullback of a target ASD two-form is ASD.

At a regular point, the square of a nonzero ASD form is a negative multiple of the volume form. Pullback therefore has the same sign only for an orientation-preserving derivative. For positive singular values $s_1,\ldots,s_4$ in oriented singular frames the three ASD basis forms impose

$$
s_1s_2=s_3s_4,\quad s_1s_3=s_2s_4,\quad s_1s_4=s_2s_3.
$$

Division by the positive products gives $s_1=s_2=s_3=s_4$. Thus on each connected component of the regular set $f$ is conformal, and the classical Liouville theorem identifies it with one global Möbius transformation restricted to that component. Equality of the map and its derivative extends by continuity to the closure. The Möbius derivative remains invertible, so each boundary point is again regular and joins the same component locally. The component is therefore both open and closed in the connected sphere; the transformation agrees with $f$ everywhere.

At a rank-deficient point the wedge square of each pulled-back target two-form vanishes. An ASD two-form of square zero must itself vanish. If the derivative had rank at least two, two independent image vectors would span a plane on which at least one ASD form evaluates nontrivially: the ASD projection of the decomposable area form has squared norm half its squared norm. Hence a critical derivative has rank at most one. If every point is critical, all curvature components vanish. Conversely rank at most one annihilates every two-form. This proves claim 2. Reflection yields the SD statement.

## Quantitative almost-ASD phase fields at higher charge

Fix $k$ disjoint domain balls with orientation-preserving conformal coordinates $x\in B_R(0)\subset\mathbb R^4$, with conformal metric coefficients smooth and bounded above and below on their closures. Use oriented stereographic coordinates $X$ on the target excluding its north pole. Let $Y=X/|X|^2$ be the target coordinate near that pole, with $Y=0$ at the pole. Choose a smooth radial cutoff $\chi$ with $0\leq\chi\leq1$, $\chi=1$ near $[0,R/2]$ and $\chi=0$ near $R$.

Inside each ball, use $X=x/\varepsilon$ for $|x|\leq R/2$. On the surrounding annulus define the map by

$$
Y=\varepsilon\chi(|x|)\frac{x}{|x|^2}.
$$

For small $\varepsilon$ the annulus is inside the north-pole chart. The formulas agree on a collar of the inner boundary and the outer map is constant on a collar. Define $f_\varepsilon$ to be the north pole elsewhere. These are smooth maps. The target point $X=0$ has exactly $k$ preimages at the domain centers with positive orientation, so their degree is $k$.

Inside the balls of radius $R/2$ the map is conformal and orientation-preserving; its pulled-back curvature is ASD. Outside all balls it is flat. On each fixed annulus the derivative of $Y$ is $O(\varepsilon)$ uniformly, and the target BPST curvature is bounded in this chart. The pullback of a bounded two-form is $O(\varepsilon^2)$ there. The metric constants and the volumes of the annuli are independent of $\varepsilon$, so the sum of the squared self-dual curvature integrals is $O_k(\varepsilon^4)$. The topological energy identity is $\|F\|_{L^2}^2=8\pi^2 k+2\|F^+\|_{L^2}^2$ for the trace convention in which an ASD connection of charge one has energy $8\pi^2$. This proves claim 3. The regular points and degree contradict claim 2 when $k>1$, hence zero defect is never attained for those degrees.

## Consequence and remaining problem

The higher-charge topological realisation is exact, and the lack of an ASD energy gap in the restricted pullback class means that driving the numerical ASD residual to zero does not prove smooth convergence. A distinct connection-preserving embedding of a charge-$k$ bundle, or an obstruction covering all such embeddings, is needed to decide the six-channel ASD problem for $k>1$. No larger-channel minimality claim follows.

## Sources and reproducibility

- [Frozen six-channel release v0.1.2](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.2).

- Iwaniec and Martin, *Geometric Function Theory and Non-linear Analysis*, §2, Liouville's theorem, [DOI](https://doi.org/10.1093/oso/9780198509295.003.0002).

The accompanying verification checks finite instances of the singular-frame equations and decomposable area-form identity, the annular derivative formula, ADHM Gram and rank-locus identities, the excess-bundle compression, angular holonomy and the normalized critical divisor. The global proof is analytic. The script does not certify a smooth higher-charge ASD field.

## Strong residual tests still fail to exclude concentration

For the same family, let $A_\varepsilon=f_\varepsilon^*A_1$ and $F_\varepsilon=f_\varepsilon^*F_1$. Write $C^m_{A_\varepsilon}$ for the supremum norms of covariant derivatives through order $m$, using the fixed round Levi–Civita connection on tensor indices. For each fixed nonnegative integer $m$,

$$
\|F_\varepsilon^+\|_{C^m_{A_\varepsilon}}
+\|d_{A_\varepsilon}^*F_\varepsilon\|_{C^m_{A_\varepsilon}}
=O_{k,m}(\varepsilon^2).
$$

Both terms vanish identically in the conformal cores and the constant exterior. On the fixed annuli the expression $Y=\varepsilon\chi(|x|)x/|x|^2$ and every fixed coordinate derivative of it are $O(\varepsilon)$. In a regular target frame the pullback connection coefficients are $O(\varepsilon)$, while every curvature coefficient and its derivatives are $O(\varepsilon^2)$, because pullback of a two-form contains two derivative factors. Covariant derivatives and the smooth round Hodge projection retain these bounds. The collars agree smoothly. The Bianchi identity and $d_A^*=-*d_A*$ on two-forms imply $d_A^*F=-2*d_AF^+$, so the same estimates hold for the Yang–Mills residual.

Nevertheless the curvature itself concentrates. Denote the distinct bubble centers by $p_1,\dots,p_k$. With the energy normalization above,

$$
|F_\varepsilon|^2\,d\mathrm{vol}
\ \rightharpoonup\
8\pi^2\sum_{i=1}^{k}\delta_{p_i},
\qquad
\|F_\varepsilon\|_{L^p}\asymp_{k,p}\varepsilon^{4/p-2}
\quad(2<p\leq\infty).
$$

In each core, $X=x/\varepsilon$ is exact; four-dimensional curvature energy is conformally invariant. In the $X$ coordinate the BPST energy density is proportional to $(1+|X|^2)^{-4}$; each core therefore exhausts $8\pi^2$ energy. For $p>2$, the conformal metric factors on the fixed domain balls are bounded above and below, and rescaling the $p$-th curvature integral gives the stated power. The annular energy is $O_k(\varepsilon^4)$. More quantitatively, for any Lipschitz scalar test function $h$, the error in the energy-measure limit is bounded by $O_k(\varepsilon)\operatorname{Lip}(h)+O_k(\varepsilon^4)\|h\|_\infty$: the first absolute moment of the rescaled BPST energy density is finite, and the omitted target tail beyond radius $R/(2\varepsilon)$ has mass $O(\varepsilon^4)$.

The fourth singular value and condition-number extrema of the corresponding phase matrix remain unchanged. Thus combining arbitrarily small fixed-order PDE residuals with uniform matrix conditioning does not exclude bubble collapse. Any numerical search for an exact higher-charge six-channel ASD field should also track full-curvature concentration, for example a local energy supremum over shrinking balls or a uniform $L^p$ curvature bound with $p>2$. These estimates concern the explicit pullback family; they do not settle the unrestricted higher-charge ASD existence problem.

## A curvature-rank obstruction beyond the pullback ansatz

Let $E$ be a rank-two SU(2) bundle on the oriented round $S^4$, with $k=\langle c_2(E),[S^4]\rangle$. The orientation is the one used above, in which BPST has charge one and is ASD. Regard the trace-free curvature as real bundle maps $R^\pm:\operatorname{ad}E\to\Lambda^\pm$, using an invariant inner product on $\mathfrak{su}(2)$.

**Necessary condition.** For every $k\ne1$, the map $R^-$ is singular at some point, for *any* connection on $E$. In particular, an ASD connection of higher charge cannot have three independent Lie-algebra curvature directions everywhere.

Indeed, the formal Chern roots of $E$ are $x,-x$, those of $(\operatorname{ad}E)_{\mathbb C}$ are $2x,0,-2x$, and therefore $p_1(\operatorname{ad}E)=-4c_2(E)$. BPST's everywhere invertible curvature map identifies its real adjoint bundle with $\Lambda^-$, so $\langle p_1(\Lambda^-),[S^4]\rangle=-4$ in this convention. An everywhere invertible $R^-$ would identify the two bundles and force $k=1$.

**Quantitative version.** Write $R=(R^-,R^+)$. For $k\ne1$,

$$
\inf_{q\in S^4}\sigma_{\min}(R(q))
\ \leq\ \sup_{q\in S^4}\|R^+(q)\|_{\rm op}.
$$

At a point where $R^-$ is singular take a unit vector in its kernel. The norm of its full curvature image is precisely the norm of its self-dual image, which proves the inequality. In particular a uniform curvature-injectivity floor $m>0$ implies a self-dual defect at least $m$. This is independent of the phase matrix's nonzero singular values. The bubbling family above evades the inequality by losing full curvature injectivity, including in its flat exterior.

**Additional isolated-defect consequence.** Suppose the singular set of $R^-$ is finite. Then for $k\ne1$ there is at least one point of that set at which the entire map $R^-$ vanishes, not merely one of its singular values. For an exact ASD connection this means that the curvature itself vanishes somewhere, *under this extra finiteness hypothesis*.

To see this, enclose the finitely many singular points in disjoint coordinate balls. Away from those balls the polar orthogonal part of $R^-$ is an isomorphism of the adjoint and ASD-form bundles. Both bundles are trivial on the complement, which has the homotopy type of a wedge of three-spheres. The determinant sign is constant on the connected complement, and replacing the isomorphism by its negative if necessary makes it oriented. On the boundary of each ball, choose oriented orthonormal frames extending over the ball, and normalize the matrix by polar decomposition. This gives a map to $\mathrm{SO}(3)$, with a homotopy class in $\pi_3(\mathrm{SO}(3))\cong\mathbb Z$. The class does not depend on the extending frames. The sum of the signed local integers is the difference of the two global clutching integers, up to a common choice of sign: its absolute value is $|k-1|$. In fact, choose frames on the complement related by the isomorphism; in these frames the clutching maps for the two bundles differ precisely by the local boundary maps. The clutching integers add over the balls and each generator corresponds to a Pontryagin number of magnitude four, as follows from the SU(2) double cover and $p_1(\operatorname{ad}E)=-4c_2(E)$.

If the matrix at the singular point is nonzero, choose the first domain basis vector so that its image is nonzero there and throughout a smaller ball. On the boundary use Gram–Schmidt instead of polar decomposition, with orientation adjusted as above. Both are homotopic retractions of the corresponding component of the invertible matrices onto the orthogonal matrices. The first orthonormalized target column extends continuously over the whole ball by normalization of that nonzero image. Complete it to an oriented orthonormal frame over the ball, possible because the ball is contractible. Relative to this extending frame the boundary map fixes the first vector and hence lies in $\mathrm{SO}(2)$. Its class in $\pi_3(\mathrm{SO}(3))$ is zero. Thus every isolated singularity at which the map has positive rank has zero local clutching integer. Since the sum is nonzero for $k\ne1$, at least one isolated singularity has rank zero.

If the degeneracy set is not finite, this added conclusion about a curvature zero does not follow. In particular a search for higher-charge nonvanishing curvature must allow a nonisolated rank-drop locus, rather than imposing that every curvature direction is everywhere present or that all defects are isolated. Neither statement excludes a distinct exact higher-charge phase embedding.

The everywhere-invertible obstruction is a special case of the characteristic-class constraint in definite connection geometry; see [Fine and Panov, *Symplectic Calabi–Yau manifolds, minimal surfaces and the hyperbolic geometry of the conifold*, §2](https://arxiv.org/abs/0802.3648). The isolated-defect argument above is a clutching refinement in this specific $S^4$ setting; no literature priority is asserted. The same statements apply to the trace-free part of a projected U(2) connection over $S^4$, where the determinant bundle is topologically trivial.

## Local algebraic sharpness of the clutching index

As a statement about bundle maps rather than actual ASD curvature, every integer local index is possible at an isolated rank-zero point. Identify a coordinate ball with quaternions $q\in\mathbb H$, and the two oriented real rank-three fibres with $\operatorname{Im}\mathbb H$. For $m\ne0$ define $P_m(q)=q^m$ if $m>0$, and $\overline q^{\,|m|}$ if $m<0$. The polynomial real-linear map $v\mapsto P_m(q)v\overline{P_m(q)}$ vanishes at zero and is invertible everywhere else; its three singular values are $|q|^{2|m|}$. Its polar part on the unit three-sphere is the adjoint of the quaternion power map, with lift $q\mapsto q^m$. This lift has degree $m$: in polar coordinates $q=\cos t+u\sin t$, $0\le t\le\pi,\ u\in S^2$, the signed pulled-back volume density is $m\sin^2(mt)\,dt\,d\omega$, whose integral divided by the volume of $S^3$ is $m$. For index zero, $|q|^2 I$ provides an isolated rank-zero example.

Thus no bound on an individual nonzero local index follows from continuity or smoothness of rank-three bundle maps alone. The construction is not a solution of the ASD curvature equations or an assertion of realizability by a phase embedding.

## Corank two is unavoidable

**Strengthened theorem.** Let $U,V$ be oriented real rank-three bundles over a closed oriented four-manifold $X$, and let $T:U\to V$ be continuous. If the Pontryagin numbers differ, then $T$ has rank at most one somewhere. In particular, for every connection of charge $k\ne1$ in our $S^4$ convention, the ASD curvature map $R^-$ loses at least two independent directions at some point.

Choose bundle metrics. On the unit sphere bundle $\pi:S(U)\to X$, let $L=u^\perp$ be the plane perpendicular to the tautological unit vector $u$, oriented as the sphere fibre. Give $L$ its metric complex structure, and use the metric on $L$ to identify the real dual with $L$. Then the real restriction bundle $\operatorname{Hom}_{\mathbb R}(L,\pi^*V)$ can be viewed as the complex rank-three bundle $L\otimes_{\mathbb C}(\pi^*V)_{\mathbb C}$. The restriction $T|_L$ is a section of this bundle. Its zeros are precisely the points $(x,u)$ for which $L\subseteq\ker T_x$.

Write $l=e(L)=c_1(L)$. Since $\pi^*U=\mathbb R\oplus L$, one has $l^2=\pi^*p_1(U)$. The complexified bundle $V_{\mathbb C}$ has $c_1=0,\ c_2=-p_1(V)$ and $c_3=0$ on a four-dimensional base. The top Chern class of the restriction bundle is therefore

$$
c_3=l^3-l\,\pi^*p_1(V)
=l\,\pi^*(p_1(U)-p_1(V)).
$$

The fibre integral of $l$ is 2, the Euler number of the tangent bundle of the two-sphere. Hence the Euler number of the restriction bundle is

$$
2\langle p_1(U)-p_1(V),[X]\rangle .
$$

If it is nonzero, the restriction section must vanish, giving a two-dimensional kernel. This argument requires no smoothness or transversality of $T$.

**Conditional signed count.** If the restriction section is transverse to zero, each rank-one point gives exactly two antipodal zeros and rank-zero points are excluded (their entire sphere fibre would be a zero set). The antipodal map reverses the fibre orientation of $S(U)$; in the restriction bundle it reverses the complex structure, hence its real orientation in complex rank three. Consequently the two local signs agree. Dividing the Euler number by two, the signed sum over rank-one points is $\langle p_1(U)-p_1(V),[X]\rangle$. For $R^-$ on $S^4$ this is $4(1-k)$; under the stated transverse hypothesis there are at least $4|k-1|$ distinct rank-one points. Actual ASD connections are not assumed to satisfy this hypothesis.

**Stronger numerical diagnostic.** Use $\sigma_2(R)$ for the middle singular value of the full trace-free curvature map $R=(R^-,R^+)$, ordered nonincreasingly. Then for $k\ne1$,

$$
\inf_{q\in S^4}\sigma_2(R(q))
\leq \sup_{q\in S^4}\|R^+(q)\|_{\mathrm{op}}.
$$

At the rank-at-most-one point, $\ker R^-$ has dimension at least two. It intersects the span of the two largest right singular directions of $R$ nontrivially. For a unit vector in the intersection, its full curvature image equals its self-dual image in norm, and is at least $\sigma_2(R)$ at that point. A uniform middle-singular-value floor, not just a full-injectivity floor, is therefore incompatible with arbitrarily small ASD residual for higher charge.

This strengthens the earlier curvature-rank test and is independent of phase-matrix conditioning. It neither requires rank-zero curvature nor settles existence of an unrestricted higher-charge six-channel ASD embedding. The earlier conclusion about rank-zero curvature under a *finite entire singular set* remains separate. The proof uses standard Euler and characteristic-class identities; no priority claim is made.

## Sharpness of the transverse count for abstract bundle maps

The preceding bound $4|k-1|$ is sharp among smooth real rank-three bundle maps on $S^4$ with transverse rank-one contacts. This does not assert sharpness within ASD connections.

For a single unit clutching defect identify the coordinate ball with quaternions and write $q=rh$, with $r>0,\ h\in S^3$. Let $0<a<b<c$, $D=\operatorname{diag}(a,b,c)$, and choose $\varepsilon>0$ small. Inside the ball consider

$$
T(q)v=qv\bar q-\varepsilon Dv,\qquad v\in\operatorname{Im}\mathbb H .
$$

Thus $T=r^2 Q-\varepsilon D$ for $Q=\operatorname{Ad}_h\in\mathrm{SO}(3)$. At a rank-at-most-one point, $r>0$, and $T$ vanishes on some two-plane $L$. Putting $t=r^2/\varepsilon$, the restriction $tQ|_L=D|_L$ implies

$$
\left.(D^2-t^2I)\right|_{L\times L}=0 .
$$

The quadratic form has a totally isotropic two-plane exactly when $t=b$: outside this value its positive, negative and zero indices permit at most a one-dimensional isotropic subspace. At $t=b$ its radical is the $e_2$ axis, and there are precisely two possible planes

$$
L_\pm=\operatorname{span}\{e_2,\sqrt{c^2-b^2}\,e_1\pm\sqrt{b^2-a^2}\,e_3\}.
$$

On each $L_\pm$, $D/b$ is an isometry. It has a unique oriented orthogonal extension $Q_\pm$ to the whole three-space. The extensions are distinct, since equality would give $bQ=D$. Each $Q_\pm$ has exactly two unit-quaternion lifts. Hence there are exactly four rank-one points, all at radius $\sqrt{\varepsilon b}$. None has rank zero because $D$ has unequal singular values.

To verify transversality, work on the oriented plane double cover with local variables $(t,Q,L)$ of total dimension six. At a zero the section is $S=(tQ-D)|_L$. An infinitesimal null variation of $S$ preserves to first order the restricted form $D^2-t^2I$ on $L$. Take an orthonormal basis $e_2,z$ of $L$, with $z$ in the $e_1,e_3$ plane; write $n$ for a normal. The $(e_2,e_2)$ equation first yields $\dot t=0$ because $e_2$ is in the radical. The $(e_2,z)$ and $(z,z)$ equations then force both coefficients of the plane variation $L\to L^\perp$ to vanish, since $\langle n,(D^2-b^2I)z\rangle\ne0$. Finally the null variation of $S$ gives $\dot Q|_L=0$; a skew infinitesimal rotation fixing two independent vectors is zero. The six-by-six derivative is injective and therefore invertible. The quaternion covering and the radial change of variables are local diffeomorphisms at these points.

The perturbation can be multiplied by a smooth radial cutoff equal to one for $r^2\leq2\varepsilon c$, zero well inside the boundary of the ball. On the transition region $r^2>\varepsilon c$, so $r^2 Q-\varepsilon\chi D$ is invertible by the operator norm bound; it creates no additional singularities there. Near the boundary the unperturbed map is a positive scalar times $\operatorname{Ad}_h$, homotopic to the unit clutching map, and the positive scalar can be interpolated to one in the collar. For opposite index use $\bar q vq$ in the same formula.

Oriented rank-three bundles over $S^4$ are classified by the integer in $\pi_3(\mathrm{SO}(3))$, with the Pontryagin number four times this integer up to convention. To construct a map between $U$ and $V$, use an isomorphism off disjoint balls and distribute the difference of clutching integers into unit defects of a single sign on $|\langle p_1(U)-p_1(V),[S^4]\rangle|/4$ balls. This follows by clutching additivity, or by constructing $V$ from $U$ by the unit modifications on these balls and using the classification to identify the resulting bundle with $V$. Install the local maps above, with the collar matching the respective clutching isomorphism. If the integers agree, use a global isomorphism. The resulting maps attain exactly $|\langle p_1(U)-p_1(V),[S^4]\rangle|$ transverse rank-one points and no rank-zero points. The signed count is necessarily the one from the Euler calculation.

For example $D=\operatorname{diag}(1,5,7)$ and $\varepsilon=1$ gives $t=5$ and $z=(e_1\pm e_3)/\sqrt2$. The four points are $q=\pm(3/\sqrt2\pm \mathbf j/\sqrt2)$ with the signs independent. The accompanying finite verification checks their ranks and the local rotation identity.

This provides explicit local algebraic models meeting the topological bound; the rank-two part of the singular locus is not isolated. It is a bundle-map construction, not a solution of the ASD Yang–Mills equations, and does not resolve the exact higher-charge phase-embedding question.

# ADHM curvature rank at low charges

For a smooth charge-$k$ round ASD SU(2) instanton, use quaternionic ADHM in a stereographic chart: $\Delta=a+bx$, $b=(0,I_k)^T$, $\Delta^\dagger\Delta=f^{-1}$ real positive, and $\Delta^\dagger U=0,\ U^\dagger U=1$. The standard projection identity $I-UU^\dagger=\Delta f\Delta^\dagger$ gives the curvature by differentiating $U^\dagger dU$: it is $dU^\dagger(I-UU^\dagger)\wedge dU=U^\dagger b\,dx\,f\wedge d\bar x\,b^\dagger U$, with conjugation of $x$ chosen for the ASD convention. Absorbing the common nonzero metric factor and convention into the curvature map, it is therefore

$$
T(t)=\sum_{\nu=1}^k\bar q_\nu t q_\nu,\qquad q=f^{1/2}b^\dagger U,\quad t\in\operatorname{Im}\mathbb H.
$$

The real square root of $f$ commutes with the quaternionic coefficients. Coordinates may be chosen with the point under consideration away from the excluded stereographic point. See [Bruzzo et al., ADHM reality condition](https://arxiv.org/abs/hep-th/0008225) and [Houghton, canonical quaternionic ADHM form](https://arxiv.org/abs/hep-th/9905009).

**Spectral identity for all charges.** Write $Q$ for the real $4\times k$ matrix of quaternion components of the $q_\nu$, and $G=QQ^T$, with eigenvalues $g_0\ge g_1\ge g_2\ge g_3\ge0$. Any oriented orthonormal change of the real quaternion coordinates has the form $q_\nu\mapsto a q_\nu b$ for unit quaternions $a,b$ (the Spin(4) double cover). This replaces $T$ by left and right rotations, preserving its singular values and determinant. Diagonalize $G$ by such a change. Since conjugation by $\mathbf i,\mathbf j,\mathbf k$ fixes its own imaginary axis and negates the other two, the oriented diagonal form of $T$, before restoring the common scalar, is

$$
\begin{aligned}
d_1&=g_0+g_1-g_2-g_3,\\
d_2&=g_0-g_1+g_2-g_3,\\
d_3&=g_0-g_1-g_2+g_3.
\end{aligned}
$$

Thus the singular values are $d_1,d_2,|d_3|$, in descending order. The only way curvature can vanish is $G$ scalar. The scalar cannot be zero for a smooth nontrivial instanton: all $q_\nu=0$ implies $b^\dagger U=0$, hence $U=(u,0,\ldots,0)^T$, $|u|=1$; the equation $\Delta^\dagger U=0$ forces the entire fixed top ADHM row to vanish. The constant first coordinate is then a kernel frame on the chart, giving a flat connection, contrary to positive charge.

Since $\operatorname{rank}G\le k$, every instanton of charge one, two or three has nowhere-zero curvature. More generally a rank-one point has $g_0=g_1>g_2=g_3$. For $k=2,3$, necessarily $g_2=g_3=0$, so this is exactly a rank-two Gram matrix with equal nonzero eigenvalues. The previous Pontryagin obstruction guarantees such a point for every $k=2,3$. At $k=3$ a rank-two curvature point can also occur; it requires $d_3=0<d_2$. These are necessary pointwise conditions, not assertions of realizability of arbitrary Gram fields as ADHM data.

**Charge two.** Let $w_\nu=|q_\nu|^2$, and $c=\operatorname{Re}(\bar q_1q_2)$. The two nonzero candidates for Gram eigenvalues are the eigenvalues of the real $2\times2$ matrix $\left(\begin{smallmatrix}w_1&c\\c&w_2\end{smallmatrix}\right)$. The singular values of $T$ are

$$
w_1+w_2,\quad \sqrt{(w_1-w_2)^2+4c^2},\quad \sqrt{(w_1-w_2)^2+4c^2}.
$$

In particular rank two never occurs, and the nonempty rank-one locus is precisely $w_1=w_2,\ c=0$. The determinant in the oriented convention is nonnegative. The rank-one set cannot be finite: the earlier isolated-singular-set clutching theorem would then force a curvature zero. Two scalar equations describe the set locally; they need not have independent derivatives for all ADHM data.

**Failure of ordinary rank-one transversality for charges two and three.** At a rank-one point with $\operatorname{rank}G=2$, rotate quaternion coordinates and mix the summands by a fixed real orthogonal matrix so that $q_1=s,\ q_2=s\mathbf i,\ q_\nu=0$ for $\nu>2$, $s>0$. The curvature matrix at the point is $\operatorname{diag}(2s^2,0,0)$. For a rank-one $3\times3$ matrix in this form, the normal space to the rank-one stratum is its lower-right $2\times2$ block. In the differential of $T$, the terms from the zero summands vanish. For the first two summands, the differential of the lower-right block has equal diagonal entries and opposite off-diagonal entries: directly, for $q=a+b\mathbf i+c\mathbf j+d\mathbf k$, the two diagonal entries are $a^2-b^2+c^2-d^2,\ a^2-b^2-c^2+d^2$, while the symmetric off-diagonal part is $4cd$. Along $1,\mathbf i$, the derivative of $c^2-d^2$ and $cd$ vanishes. The normal derivative has rank at most two, not four. Frame changes and the common metric factor do not alter this conclusion. This proves nontransversality at every actual charge-two or charge-three rank-one point, and indeed every rank-one point of any charge whose quaternion covariance has rank two.

Accordingly the sharp transverse abstract bundle-map count in the transverse bundle-map theorem cannot be used as the number of defects of charge-two or charge-three ASD curvature. At charge three the rank-one set may still have isolated *nontransverse* contacts; the finite-entire-singular-set theorem only rules out a finite full singular locus. The rank-one criteria provide concrete search diagnostics without solving the exact six-channel realization for higher charge. The charge-one theorem and its immutable release are unaffected. No literature priority is claimed for this linear-algebra deduction from ADHM.

## An exact charge-two rank-one sphere

The equally scaled two-centre ’t Hooft instanton gives a concrete case where the rank-one locus is a smooth two-sphere, not a collection of isolated contacts.

Choose distinct centres $a_1,a_2\in\mathbb R^4\cong\mathbb H$ separated by $D>0$, and common ADHM scale $\lambda>0$. Put $r_i=|x-a_i|$. In canonical ADHM form the top row is $(\lambda,\lambda)$ and the lower block is $\operatorname{diag}(a_i-x)$; the data obey reality and are regular even at the centres. On their complement write $U_0=(1+\lambda^2/r_1^2+\lambda^2/r_2^2)^{-1/2}$, $U_i=\lambda(x-a_i)U_0/r_i^2$. Thus $f^{-1}=\operatorname{diag}(r_1^2,r_2^2)+\lambda^2\mathbf 1\mathbf 1^T$, where $\mathbf 1=(1,1)^T$.

The scalar real Gram condition on $q=f^{1/2}b^\dagger U$ says that the real Gram of $b^\dagger U$ is a positive scalar multiple of $f^{-1}$. Divide out $U_0^2$. The new Gram has diagonal entries $\lambda^2/r_i^2$ and off-diagonal entry $\lambda^2 (x-a_1)\cdot(x-a_2)/(r_1^2r_2^2)$. Equality of the two diagonal ratios is equivalent to $r_1=r_2$: the function $\lambda^2/[y(y+\lambda^2)]$ is strictly decreasing for $y>0$. On the perpendicular bisector write $y=r_1^2=r_2^2$; the dot product is $y-D^2/2$. The remaining off-diagonal condition is exactly

$$
(y-D^2/2)(y+\lambda^2)=\lambda^2y.
$$

The unique positive root is $y=D^2/4+\sqrt{D^4/16+D^2\lambda^2/2}$. With $\rho$ the distance from the midpoint in the perpendicular bisector, $y=D^2/4+\rho^2$. Hence the complete finite rank-one locus is the sphere

$$
(x-\tfrac12(a_1+a_2))\cdot(a_2-a_1)=0,\qquad
|x-\tfrac12(a_1+a_2)|^4=D^4/16+D^2\lambda^2/2.
$$

The centres do not contribute extra points: as one centre is approached, $U_0$ and the other lower coordinate vanish while its own lower coordinate has unit norm. Since $f$ has a positive finite limit there, the real covariance approaches rank one (and curvature rank three), up to the local unit-quaternion gauge. At infinity the lower coordinates have common leading quaternion direction and coefficient $\lambda/|x|$, and $f^{1/2}=|x|^{-1}(I+O(|x|^{-1}))$. The leading covariance is rank one with strictly positive normalized weight after the conformal round-metric factor (which grows as $|x|^4$ on curvature), so the three singular values have equal positive limits. Infinity is not a rank-one curvature point.

The two scalar Gram equations cut out this sphere regularly: the diagonal-ratio difference has nonzero derivative along the line of centres; on its zero hyperplane the off-diagonal condition is the displayed quadratic, with positive-root derivative $2y-D^2/2>0$, and $\rho>0$. This is a regular codimension-two locus in the charge-two ADHM solution, but not an ordinary transverse contact with the rank-one stratum of all real $3\times3$ maps. It gives an exact target for any proposed six-channel charge-two connection.

## Classification at charge two: every rank-one locus is a round two-sphere

The preceding sphere result extends to arbitrary unequal positive scales and, using the classical completeness of the JNR ansatz at charge two, to every smooth charge-two SU(2) instanton on round $S^4$.

First replace the top ADHM row by $(\lambda_1,\lambda_2)$ with both $\lambda_i>0$, retaining two distinct centres with separation $D>0$. Write $y_i=r_i^2$. The same scalar real-Gram condition gives a single positive parameter $t$ satisfying

$$
y_i(y_i+\lambda_i^2)=\lambda_i^2t,\qquad
D^2=y_1+y_2-\frac{2y_1y_2}{t}.
$$

There is exactly one $t>0$: set $y_i(t)=(\sqrt{\lambda_i^4+4\lambda_i^2t}-\lambda_i^2)/2$, and $u_i=y_i/t=\lambda_i^2/(y_i+\lambda_i^2)\in(0,1)$. The right side of the distance equation is $y_1(1-u_2)+y_2(1-u_1)$, a strictly increasing continuous function of $t$, tending to zero at zero and infinity at infinity. The corresponding triangle with sides $r_1,r_2,D$ is strictly nondegenerate, since its cosine between the radius vectors is $\sqrt{u_1u_2}\in(0,1)$. Hence the intersection of the two distance spheres in $\mathbb R^4$ is exactly one round $S^2$. Its squared radius is $y_1y_2(1-u_1u_2)/D^2>0$, and its affine three-plane is perpendicular to the line of centres. The same local gauge and infinity calculations as above work with unequal positive scales. The locus is regular: the diagonal equality defines the smooth curve $(y_1(t),y_2(t))$; the displayed strictly increasing distance equation cuts that curve with nonzero derivative. The distance map is submersive at all points of the sphere because the two radius vectors are independent.

Now use the classical fact that the JNR ansatz exhausts smooth charge-two SU(2) instantons up to gauge; see [Lang (2025), §1.1, p.5](https://arxiv.org/pdf/2501.07406#page=5), which states the completeness at charges one and two, and the original [Jackiw–Nohl–Rebbi conformal construction (1977)](https://doi.org/10.1103/PhysRevD.15.1642). This is an input from instanton theory, not a parameter-counting argument offered as a proof of completeness here. Use the conformal description with three distinct poles $a_0,a_1,a_2$ of positive weights $w_i$ (including the two-centre form if one pole is already at infinity). The orientation-preserving quaternionic fractional map $x=a_0+z^{-1}$ sends the zeroth pole to infinity. The Kelvin-transformed JNR potential is

$$
|z|^{-2}\sum_{i=0}^2\frac{w_i}{|a_0+z^{-1}-a_i|^2}
=w_0+\sum_{i=1}^2\frac{w_i}{|a_i-a_0|^2|z-(a_i-a_0)^{-1}|^2}.
$$

After dividing by the constant $w_0$, this is exactly the unequal-scale two-centre potential; the standard conformal transformation of the JNR connection is up to gauge. Curvature rank is unchanged by gauge and orientation-preserving conformal pullback. Conformal transformations of $S^4$ map round subspheres to round subspheres. Thus **every smooth charge-two ASD SU(2) instanton has rank three away from exactly one round embedded two-sphere and rank one everywhere on that sphere**. This is a statement about curvature, not the phase-matrix kernel or an abelian-projected monopole current. The actual defect has codimension two; its local equations are regular in the unequal-scale JNR chart but its curvature matrix remains nontransverse to the codimension-four abstract rank-one stratum.

This classification sharpens the previous topological nonemptiness and infinitude results, subject only to the cited classical completeness theorem. Its pointwise proof uses ADHM, two elementary monotone scalar equations and conformal invariance. There is no conclusion here that exact six-channel realization of a charge-two connection exists or is impossible.

# The excess Euler bundle of the charge-two rank-one sphere

The rank-one sphere of the actual charge-two ASD curvature can be regarded as the clean, nontransverse representative of the four isolated defects of the abstract rank-three bundle-map theorem. The kernel and cokernel each have nontrivial Euler class on this sphere. A direct, arbitrarily small perturbation of the curvature **as a bundle map**, not as a Yang–Mills connection, gives exactly four simple rank-one points.

## The kernel, cokernel and normal derivative

Use the unequal-scale two-centre ADHM chart from the ADHM calculation; take the centres real and write $x=t+\rho n$ with $n\in S^2\subset\operatorname{Im}\mathbb H$, $\rho>0$. The rank-one locus is $\Sigma=\{t=t_*,\rho=\rho_*\}$. A smooth canonical ADHM gauge is available on a tubular neighbourhood of this sphere, disjoint from the two centres. The lower coordinates of $U$, and hence both components of $q=f^{1/2}b^\dagger U$, lie in the real two-plane $\mathbb R\oplus\mathbb R n$. Write $q_j=a_j+b_j n$, where the coefficients depend only on $t,\rho$. Multiplication by such quaternions preserves the axis $\mathbb Rn$ and its perpendicular plane $E_n=n^\perp$, the latter carrying the complex structure $J_n v=n\times v$. With the ASD curvature viewed as a map from the imaginary ASD basis to the adjoint basis, and discarding its common nonzero scalar factor, its two blocks are

$$
T|_{\mathbb R n}=w_1+w_2>0,\qquad
T|_{E_n}=z I_{\mathbb C},\qquad
z=\sum_{j=1}^2(a_j-\mathrm i b_j)^2,\quad w_j=a_j^2+b_j^2 .
$$

The transpose convention interchanges the two bundles and conjugates the complex scalar without changing the argument. At $\Sigma$, $z=0$. Thus both $\ker T$ and $\operatorname{coker}T$ are the bundle $n\mapsto n^\perp$, canonically isomorphic in this chart to $TS^2$. In particular the absolute Euler number of each oriented plane bundle is 2. The radial coordinate change and the gauge/conformal pullback from JNR completeness carry these abstract bundles to every genuine smooth charge-two instanton.

The two scalar Gram equations of the ADHM calculation define the sphere regularly. Indeed, writing $c=\operatorname{Re}(\bar q_1q_2)$, the equality

$$
|z|^2=(w_1-w_2)^2+4c^2
$$

implies $|dz(\xi)|^2=|d(w_1-w_2)(\xi)|^2+4|dc(\xi)|^2$ at $\Sigma$ by expansion along each tangent vector $\xi$. Consequently $z$ gives smooth local normal coordinates $(\operatorname{Re}z,\operatorname{Im}z)$ near the entire sphere; the map depends only on the two radial variables. The normal space to the rank-one stratum of all $3\times3$ real maps at $T|_\Sigma$ is $\operatorname{Hom}_{\mathbb R}(\ker T,\operatorname{coker}T)$. The derivative identifies $N\Sigma$ with its complex-linear component $\operatorname{Hom}_{\mathbb C}(E,E)$, which is a trivial complex line.

The quotient, or excess normal bundle, is the complex-antilinear line $\operatorname{Hom}_{\mathbb C}(\bar E,E)$, whose first Chern class is

$$
c_1(\operatorname{Hom}_{\mathbb C}(\bar E,E))
=c_1(E)-c_1(\bar E)=2c_1(E),\qquad
\left|\int_\Sigma c_1(\operatorname{Hom}_{\mathbb C}(\bar E,E))\right|=4.
$$

Here the absolute value allows for the curvature-map orientation convention. This gives the local geometric source of the earlier abstract signed contact count $4(1-k)$ at $k=2$.

More explicitly, for any sufficiently small smooth perturbation in the $C^1$ norm, the nonzero axis block remains invertible and rank one is equivalent to the vanishing of its $2\times2$ Schur complement. Split the complement into complex-linear and antilinear parts using the intrinsic $J_n$ splitting on $E_n$. The normal implicit function theorem solves the linear component uniquely as a small normal graph over $\Sigma$. The remaining condition is a zero of a section of the excess complex line. If these zeros are transverse, their signed sum (in the complex orientation of the line) is four, up to the choice of orientation. No additional contacts arise outside the normal neighbourhood for sufficiently small perturbations because the original curvature has rank three there on a compact set.

## An explicit perturbation with four contacts

Let $D=\operatorname{diag}(a,b,c)$ act on $\operatorname{Im}\mathbb H$, with $a<b<c$. Set $P_n=I-nn^T$. On $E_n$ let

$$
A_n=P_n D P_n-\tfrac12\operatorname{tr}(P_n D P_n)P_n .
$$

This vanishes on $n$ and is real self-adjoint and trace-free on $E_n$; it anticommutes with $J_n$, so defines a section of the excess line. It vanishes precisely when the compression of $D$ to $n^\perp$ is scalar. Cauchy interlacing forces the scalar to be $b$. The two-dimensional subspaces on which the quadratic form $D-bI$ vanishes are exactly the planes containing $e_2$ and one of the two lines

$$
v_\pm=\frac{\sqrt{c-b}\,e_1\pm\sqrt{b-a}\,e_3}{\sqrt{c-a}} .
$$

Indeed the quotient by the radical $\mathbb Re_2$ has signature $(1,1)$, whose null lines are precisely these. The four unit normals are

$$
n=\pm\frac{\sqrt{b-a}\,e_1\mp\sqrt{c-b}\,e_3}{\sqrt{c-a}}
$$

with the internal sign paired with the choice of plane. At each of these four points let $v$ be the unit tangent null vector and $w=e_2$. For a tangent variation $\dot n=\alpha v+\beta w$, choose a tangent orthonormal frame with derivatives $\dot v=-\alpha n,\ \dot w=-\beta n$ at the point. The derivative of the two independent traceless compression entries, the diagonal difference and off-diagonal entry, is

$$
(-2\alpha\,n^TDv,\ -\beta\,n^TDv).
$$

Since $n^TDv\ne0$, this derivative is invertible, proving all four zeros simple. There are no other zeros. All four have the same index because the excess Euler number has absolute value four.

Choose a smooth cutoff $\chi(t,\rho)=1$ on a smaller collar of the sphere, supported in its tubular neighbourhood. In the chart define the perturbed map by

$$
T_\epsilon=T+\epsilon\chi A_n
$$

and retain the original map elsewhere, restoring its nonzero common scalar factor if used. The axis block remains positive. A complex-linear map and complex-antilinear map on $E_n$ sum to zero only if both vanish. Therefore, for any sufficiently small nonzero $\epsilon$, rank one occurs exactly at $z=0,\ A_n=0$; these four points are transverse to the rank-one stratum since the two independent $z$ directions and the two independent $A_n$ directions span its normal space. No curvature-map rank-zero point is introduced. This produces the four-contact resolution directly around the actual rank-one sphere, rather than by constructing a different bundle map on a separate clutching ball.

In the collar with $\chi=1$, a local complex trivialization of the excess line writes $A_n(v)=\eta(n)\bar v$. The determinant of the planar block $v\mapsto z v+\epsilon\eta(n)\bar v$ is

$$
|z|^2-\epsilon^2|\eta(n)|^2.
$$

In particular the nearby rank-two locus obeys $|z|=\epsilon|\eta(n)|$ for positive $\epsilon$, except at the four rank-one points where both terms vanish. Since $\eta$ is a local complex coordinate at each simple zero, this is the exact real quadratic cone in four normal/along-sphere coordinates near each rank-one point. It makes the local change of determinant sign explicit.

These are abstract bundle-map perturbations, not a deformation through genuine charge-two ASD curvatures; the latter retain their round rank-one spheres by the ADHM calculation. Nor is this a charge-two six-channel existence or impossibility theorem. The background for transferring the result to all charge-two instantons is the classical [JNR conformal construction](https://doi.org/10.1103/PhysRevD.15.1642) and [Lang's statement of charge-two JNR completeness, §1.1](https://arxiv.org/pdf/2501.07406#page=5). The excess-bundle calculation and explicit anisotropic compression are derived here without a literature priority claim.

# Holonomy and conformal moduli of the charge-two rank-one sphere

**The restricted connection need not be abelian even though the curvature has only one Lie-algebra direction along the sphere.** In the unequal-scale two-centre chart of the ADHM calculation, the holonomy along loops contained in the rank-one sphere is the full SU(2), except when the two scales are equal to each other and to the centre separation. In that exceptional case the holonomy is U(1), with eigenline Chern numbers $+1,-1$.

Use centres $a_1=0,a_2=D$ on the real axis, write $x=t+\rho n$ on the rank-one sphere, and let $y_i=|x-a_i|^2$. Here $t,\rho,y_i$ are fixed, with $n\in S^2\subset\operatorname{Im}\mathbb H$. In the smooth ADHM gauge of the ADHM calculation, $U_0=(1+\lambda_1^2/y_1+\lambda_2^2/y_2)^{-1/2}$ is constant on the sphere, and the lower frame components are $U_i=\alpha_i+\beta_i n$, where $\alpha_i=U_0\lambda_i(t-a_i)/y_i,\ \beta_i=U_0\lambda_i\rho/y_i$. Set

$$
P=\sum_i\alpha_i\beta_i,\qquad Q=\sum_i\beta_i^2.
$$

The restricted connection and its curvature in this quaternion convention are

$$
A=U^\dagger dU=P\,dn-Q\,n\,dn,\qquad
F=(P^2+Q^2-Q)\,dn\wedge dn.
$$

These follow from $n^2=-1,\ n\,dn=-dn\,n$, and constant coefficients on the sphere. Since $Q>0$ and $P^2\le Q(1-U_0^2-Q)$, the curvature coefficient is strictly negative. In particular the curvature of the restricted connection never vanishes; it selects the unit adjoint direction $n$. The covariant derivative of that direction is

$$
D_A n=dn+[A,n]=(1-2Q)\,dn-2P\,n\,dn.
$$

On the simply connected sphere, the holonomy group is connected. The only proper nontrivial connected Lie subgroup of SU(2) is conjugate to U(1). By the holonomy principle and the Ambrose–Singer theorem, a proper holonomy reduction must preserve a parallel unit adjoint vector, which, because the curvature never vanishes, has to be $n$ or $-n$. Conversely, a parallel $n$ gives such a reduction. Thus the restricted holonomy is U(1) exactly if $P=0,\ Q=1/2$; otherwise it is SU(2).

To identify the exception, use the sphere parameter $T>0$ (called $t$ in the scalar equations of the ADHM calculation, not the axial coordinate $t$ here):

$$
y_i(y_i+\lambda_i^2)=\lambda_i^2T,\quad
D^2=y_1+y_2-\frac{2y_1y_2}{T},\quad
2Dt=y_1-y_2+D^2.
$$

The equation $P=0$, after division by $U_0^2\rho>0$, is $t/(T-y_1)+(t-D)/(T-y_2)=0$. Multiplying its numerator by $2D$ gives $(y_1-y_2)(2T-2y_1y_2/T)$. The second factor is positive since $T>y_i$. Hence $P=0$ iff $y_1=y_2$, equivalently $\lambda_1=\lambda_2=\lambda$. With $y=y_1=y_2$, the distance equation becomes $D^2=2y^2/(y+\lambda^2)$ and $\rho^2=y-D^2/4$. Substitution gives $Q=\lambda^2/(y+\lambda^2)$; thus $Q=1/2$ iff $y=\lambda^2$, equivalently $D=\lambda$. At the exception, regarded as a complex two-dimensional representation, $n$ has two eigenlines with eigenvalues $+\mathrm i,-\mathrm i$. The smooth ADHM frame identifies these eigenspaces with the usual opposite Hopf lines over the unit sphere of imaginary quaternions, of Chern numbers $\pm1$.

## A single Wilson loop detects the exception

Every great circle of the parametrizing unit sphere has the same fundamental-representation trace of parallel transport. For example write $n(s)=\mathbf i\cos s+\mathbf j\sin s$, $0\le s\le2\pi$. Then $n\,dn=\mathbf k\,ds$ and $dn=g\mathbf j g^{-1}ds$, with $g(s)=\exp(s\mathbf k/2)$. For parallel transport $h'(s)=-A(\partial_s)h(s),\ h(0)=1$, putting $h=g v$ gives the constant equation

$$
v'=-[P\mathbf j+(1/2-Q)\mathbf k]v.
$$

Since $g(2\pi)=-1$, the exact holonomy trace is

$$
\operatorname{tr} h(2\pi)=-2\cos(2\pi\sqrt{P^2+(1/2-Q)^2}).
$$

The preceding Cauchy–Schwarz estimate implies $0\le P^2+(1/2-Q)^2\le1/4-U_0^2Q<1/4$. Consequently this trace equals $-2$ precisely in the abelian exception. This is a connection-level diagnostic, unlike the pointwise rank of the curvature. The JNR conformal pullback carries the restricted holonomy classification to any charge-two connection presented in the two-centre conformal chart; the great circles used for the trace are those of that chart, or their conformal images. The ambient classification is proved below by vortex reduction.

For the holonomy theorem see [Thomas Walpuski, *Gauge Theory*, §4.13, Theorem 4.67](https://walpuski.com/Teaching/WS2324/DifferentialGeometry3/GaugeTheoryS.pdf#page=67). The restricted-frame calculation and loop formula above are direct consequences of the ADHM chart; no literature priority claim is made. They do not give an exact six-channel realization at charge two or change the charge-one theorem.

## Complete gauge invariant of the identified sphere restriction

The great-circle trace has a stronger implication within this constant-coefficient restricted family. Write $A_0=-\tfrac12 n\,dn$ and $A=A_0+P\,dn+(\tfrac12-Q)n\,dn$. From $n^2=-1$ and the anticommutation identity, $D_{A_0}n=0$. For constant real $\theta$, the global gauge $g(n)=\exp(\theta n)$ is parallel for $A_0$, preserves $A_0$, and conjugates the last two coefficients by a planar rotation of angle $2\theta$ (with sign depending on gauge convention). Consequently every restriction is gauge-equivalent, over the **identified parametrizing sphere**, to

$$
A_r=-(\tfrac12-r)n\,dn,\quad r=\sqrt{P^2+(\tfrac12-Q)^2}\in[0,\tfrac12).
$$

The existing great-circle formula $-2\cos(2\pi r)$ is strictly increasing on this interval, so it determines the gauge-equivalence class, not merely whether the connection is abelian. Every $r$ in the interval occurs in the equal-scale chart: $D^2=2y^2/(y+\lambda^2)$ makes $y/\lambda^2$ vary continuously over $(0,\infty)$ as $D/\lambda$ varies over that interval, and $P=0$, $Q=\lambda^2/(y+\lambda^2)$.

For a latitude of polar angle $\alpha$ take $n(\phi)=q(\phi)n_0q(\phi)^{-1}$ with $q=\exp(k\phi/2)$ and $k\cdot n_0=\cos\alpha$. In that rotating frame the transport generator is $r(k-\cos\alpha\,n_0)+\tfrac12\cos\alpha\,n_0$. Its perpendicular and parallel components have squared lengths $r^2\sin^2\alpha$ and $\tfrac14\cos^2\alpha$; the returning frame contributes $q(2\pi)=-1$. Hence the exact fundamental trace is

$$
-2\cos\left(2\pi\sqrt{r^2\sin^2\alpha+\tfrac14\cos^2\alpha}\right).
$$

At the equator this recovers the great-circle invariant and at a pole it is $2$. The case $r=0$ gives the abelian monopole formula. These provide exact connection-preserving fixtures for a prospective charge-two realization; the calculation at this stage classifies the restricted family; the ambient classification is proved separately below. It does not extend the charge-one existence theorem. In conformally transformed charts the loops are the corresponding image circles.

## Intrinsic Yang–Mills flow on the unit round parametrizing sphere

Use the invariant pairing normalized by $|n|=1$ and the unit round metric of the identified sphere. For the canonical connection $A_r$, the curvature is $F_r=(r^2-1/4)dn\wedge dn$. In the outward orientation $*(dn\wedge dn)=2n$ and $*dn=-n\,dn$. Since $D_{A_r}n=2r\,dn$, its full intrinsic coderivative is

$$
d_{A_r}^{*}F_r=-*d_{A_r}*F_r=4r(r^2-1/4)n\,dn.
$$

The energy $\frac12\int|F_r|^2$ is $8\pi(1/4-r^2)^2$ and $\|\partial_r A_r\|_{L^2}^2=8\pi$, agreeing with the full gradient. Thus the intrinsic negative gradient flow preserves the family, not just its projection onto a variational ansatz:

$$
\dot r=r(1-4r^2),\qquad q=4r^2,\qquad \dot q=2q(1-q).
$$

For $0<q(0)<1$ its exact solution is $q(s)=q(0)/[q(0)+(1-q(0))e^{-2s}]$, tending to the flat endpoint $r=1/2$. The only intrinsic Yang–Mills member of the actual range $0\le r<1/2$ is the stationary reducible $r=0$ connection, unstable in the family. Generic ambient ASD therefore does not make the sphere restriction intrinsically Yang–Mills. This is a useful connection-level PDE fixture, not an ambient Yang–Mills flow, a statement for a nonround conformally induced metric, or a higher-charge six-channel realization. The energy normalization is consistent with [Atiyah–Bott, Yang–Mills equations over Riemann surfaces](https://www.uvm.edu/~cvincen1/files/teaching/spring2019-math382/atiyahbott.pdf#page=28).

## Ambient conformal classification from the vortex midpoint

The parameter $r$ in the sphere holonomy calculation classifies more than the restriction: for the smooth unframed charge-two class, it is a complete gauge and orientation-preserving conformal invariant. This uses two classical completeness inputs: charge-two JNR completeness already invoked in the ADHM calculation, and Witten's SO(3)-invariant instanton/vortex correspondence. In the two-centre chart the rotational equivariance is explicit. The [Manton–Rink review, §§1, 4.1 and 5](https://arxiv.org/pdf/0912.2058) gives the finite-action reconstruction, charge equal to vortex multiplicity, and degree $N+1$ Blaschke data. Use a consistent orientation convention for ASD rather than SD throughout.

On each unit orbit sphere the equivariant angular connection can be written $A=A_0+(\operatorname{Re}\phi/2)n\,dn+(\operatorname{Im}\phi/2)dn$, with $A_0=-n\,dn/2$, up to conjugation of the complex coefficient. This normalization follows directly by expanding its curvature:
$$
F_{\rm angular}=\frac{|\phi|^2-1}{4}\,dn\wedge dn .
$$
The vacuum $|\phi|=1$ is flat on the orbit, and the monopole connection corresponds to $\phi=0$. Residual gauges $\exp(\theta n)$ rotate this complex coefficient through twice the angle. Comparing to $P\,dn-Qn\,dn$ therefore gives $|\phi|=2\sqrt{P^2+(1/2-Q)^2}=2r$ at the unique rank-one orbit. The axial components of the equivariant connection are the residual Abelian connection; there are no additional framing variables in the unframed correspondence. The PSL(2,R) isometries of the upper half-plane lift by real-coefficient quaternionic fractional transformations to orientation-preserving conformal transformations on $S^4$, with the sphere direction $n$ unchanged. Gauge equivalences of smooth reconstructed fields extend over the excluded axis. Locally an intertwining gauge $g$ on the complement satisfies $dg=gA'-Ag$ (up to gauge convention); compactness of SU(2) and smooth local connection coefficients give a bounded derivative. The complement of a codimension-three line in a small ball admits paths of length bounded by a constant times Euclidean distance, so $g$ extends uniquely and continuously across the line. The first-order equation holds distributionally across the line (a cutoff around it has boundary error tending to zero), hence $g$ is smooth by the equation and repeated differentiation. The same argument applies at the omitted stereographic point.

Normalize the unordered pair of vortex zeros in the disk to $\pm a$, $0\le a<1$. Their hyperbolic separation determines $a$ uniquely. By [Heins' finite critical-divisor uniqueness theorem, as stated in Kraus–Roth Remark 2.6](https://www.sciencedirect.com/science/article/pii/S0001870813001084), the degree-three product is unique up to target disk automorphism; such postcomposition leaves the vortex gauge class unchanged. An explicit normalized representative is
$$
f_s(z)=\frac{z(z^2-s)}{1-sz^2},\qquad
\frac{a^2}{1+a^4}=\frac{s}{3-s^2},\quad 0\le s<1.
$$
Indeed its derivative has numerator $-sz^4+(3-s^2)z^2-s$, with the two interior critical points $\pm a$; both sides of the displayed scalar equation increase from zero to $1/2$, and at $s=0$ the product is $z^3$. The vortex Higgs norm is $(1-|z|^2)|f_s'(z)|/(1-|f_s(z)|^2)$. The half-turn $z\mapsto-z$ preserves the vortex data, hence induces a gauge-conformal symmetry. Since the rank-one locus is exactly one orbit, its disk point must be fixed by this half-turn and is therefore $0$. The Higgs norm there is $s$.

Consequently $s=2r$ and the exact separation equation is
$$
\boxed{\frac{a^2}{1+a^4}=\frac{2r}{3-4r^2}.}
$$
Equal $r$ gives equal unordered vortex configurations up to disk isometry, hence gauge-conformally equivalent instantons. Conversely the rank-one sphere is intrinsic and the curvature norm density integrates to $8\pi(1/4-r^2)$, independent of the chosen metric on that two-dimensional sphere under conformal change. An ambient gauge-conformal equivalence preserves this integral, and it is injective on the allowed $r$-interval. Thus $r$ indeed gives the complete ambient conformal label. In the equal-centre-scale chart the case $r=0$ is exactly $D=\lambda$; in vortex coordinates it is the coincident pair, not a generic accidental restriction. This derivation uses the classical correspondence rather than claiming new instanton completeness. It gives a useful reduction of higher-charge test targets to a one-parameter family at charge two, but does not establish any six-channel realization at that charge.

# Conclusion

The new results separate three questions: the topological width of a phase matrix, the PDE residual of its projection connection, and the gauge-conformal class of the actual ASD field. Charge one remains the proven realization target of the original manuscript. For charge two, the round rank-one sphere, its excess Euler bundle, its exact holonomy profile, and the vortex-midpoint invariant give precise, connection-level tests for a candidate realization. The unconstrained six-channel charge-two existence problem remains open in this research programme.

The finite checks are reproducible using `python3 verification/charge_two.py` from the repository root, with NumPy and SymPy. Mathematical conclusions depend on the analytic derivations and the cited classical results, not on sampling. Contributions and status are as described in the original repository: Stefan Welsh specified and directed the research; OpenAI ChatGPT and Codex agents assisted in derivation, review, drafting and finite verification. No independent human peer review has been completed.
