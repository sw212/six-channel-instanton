# Variable five-column residual minimax and conformal two-bubble peak bounds

Stefan Welsh · 30 December 2026 · AI-assisted research companions, human review pending. The original charge-one existence proof remains unchanged.

# 06V-XX. The five-column minimax for a variable matrix with continuous extremal planes

Let $C:S^4\to M_{M,5}(\mathbb C)$ be continuous. Its five singular values $\sigma_1\ge\cdots\ge\sigma_5\ge0$ are the square roots of the eigenvalues of the domain Gram matrix, including zeros. Assume the trivial domain admits continuous orthogonal two-plane bundles $B,L$ spanned pointwise by two bottom and two top singular directions, respectively. For instance, strict pointwise inequalities $\sigma_2>\sigma_3>\sigma_4$ suffice. A continuous choice may exist at ties, but existence at arbitrary crossings is not assumed.

## Exact infimum

Write $q(E)=\langle c_2(E),[S^4]\rangle$, $n_0=q(B)$, $m=\max_x\sigma_4(C(x))$, and $t=\min_x\sigma_2(C(x))$. Among all continuous rank-two subbundles of the trivial domain with prescribed $q(K)=n$, set $\rho_n=\inf_K\max_x\|C(x)|_{K_x}\|_{\mathrm{op}}$. Then
$$
 \rho_{n_0}=m,\qquad \rho_n=\max(m,t)\quad (n\ne n_0).
$$
The first infimum is attained by $B$. If $m>t$, every charge attains its infimum. In general a minimizing plane field need not exist; the equality example below distinguishes this result from the constant-matrix theorem.

**Lower bound.** Every two-plane meets the span of four leading right singular directions, giving the pointwise lower bound $\sigma_4$. The plane $B_x$ realizes it. The direct sum of $B$, $L$, and their orthogonal line complement is trivial, so the Whitney formula and $H^2(S^4;\mathbb Z)=0$ imply $q(L)=-q(B)$. If $K$ misses $L$ in every fibre, $K\oplus L$ injects continuously into the trivial five-bundle; its complement is a line, and the same formula forces $q(K)+q(L)=0$. Thus for $n\ne n_0$ an intersection exists where the norm is at least $\sigma_2(C(x))\ge t$.

## Charge insertion at a minimum of the second singular value

Choose $p$ attaining $t$. Extend an orthonormal singular basis of $B_p$ to one of the ambient five-space, reserving the final two indices for $B_p$; this is possible even at ties. The four-plane $V$ of the trailing four vectors contains $B_p$ and $\|C(p)|_V\|=t$. Near $p$ let $P(y)$ project onto $B_y$ and $U(y)$ be the unitary polar factor of
$$
 W(y)=P(y)P(p)+(I-P(y))(I-P(p)).
$$
Here $W(p)=I$ and $WP(p)=P(y)W$; hence $W^*W$ commutes with $P(p)$, and $U$ continuously transports $B_p$ to $B_y$. For each $\eta>0$ a small closed ball $D$ about $p$ has $\|C(y)U(y)|_V\|\le t+\eta$ throughout.

Take a map $Z:D\to\operatorname{Gr}_2(V)$ equal to $B_p$ on a boundary collar and of relative charge $n-n_0$. Indeed identify $V$ unitarily with $\mathbb H^2$ so that $B_p$ is a quaternionic coordinate line. Pull back the tautological Hopf line along a based map $D/\partial D\simeq S^4\to\mathbb H P^1$ of the corresponding signed degree, collapsing a collar to the basepoint. The Hopf line has second Chern number of magnitude one; choose the sign for the prescribed orientation. Put $K_y=U(y)Z(y)$ inside and $K=B$ outside. In the $U$-trivialization the original ball had the constant plane; gluing the modified ball to the oppositely oriented original ball gives the indicated difference of second Chern numbers (equivalently, addition of clutching classes in $\pi_3(U(2))$). Thus $q(K)=n$ and $\max_x\|C|_{K_x}\|\le\max(m,t+\eta)$. Taking $\eta\downarrow0$ gives the equality of infima. If $m>t$, choose $0<\eta<m-t$ for attainment.

## Failure of attainment when the thresholds coincide

Fix $p\in S^4$ and smooth $0\le f\le1$ vanishing only at $p$. Let
$$
 C(y)=\operatorname{diag}(4,2+f(y),2+f(y)/2,2,2).
$$
Fixed coordinate planes give the extremal flag and $m=t=2$. At $y\ne p$ the positive semidefinite matrix $C^*C-4I$ has kernel exactly $B_y=\operatorname{span}(e_4,e_5)$. Norm at most two on a two-plane forces that plane to equal $B_y$. Continuity forces the same plane at $p$, so the only attainable charge at cost two is zero. All other charges approach but never attain cost two.

The example uses general continuous matrices, not entrywise phases. The infimum formula does apply to phase matrices when their extremal flag exists. Neither result is an existence or nonexistence statement about an ASD connection. The unrestricted six-channel problem is not being reopened.

## Verification

The replay checks polar transports, shrinking-ball bounds and exact nullspace dimensions. It also tests the lower and upper estimates in varying unitary frames with strictly ordered and degenerate spectra, including rank-deficient rectangular matrices. These are finite algebraic diagnostics. Incidence, charge insertion, the infimum, and nonattainment are proved above. Independent AI-assisted audit; not human peer reviewed.


# Optimizing a two-core curvature peak over round conformal gauges

**06V-XXI · 30 December 2026.** On the unit round four-sphere write $E_\ell=|F_\ell|^2$ for the squared curvature norm of the equal-scale charge-two 't Hooft connection with poles $p=\pm e_1$ in stereographic coordinates and potential $f_\ell=1+\ell^2/|x-e_1|^2+\ell^2/|x+e_1|^2$. The round metric is $\lambda(x)^2 dx^2$, $\lambda=2/(1+|x|^2)$. Normalize the energy to $8\pi^2$ per unit charge. Define
$$
 J_\ell=\inf_\phi \max_{S^4}|\phi^*F_\ell|^2,
$$
where $\phi$ ranges over the conformal automorphisms. If only orientation-preserving maps are allowed the same minimum results.

**Theorem.** The conformal minimum is attained, and as the cores shrink,
$$
 J_\ell=48\ell^{-4}\left(1+\tfrac32\ell^2+o(\ell^2)\right).
$$
The leading constant and first relative correction are therefore unchanged by conformal optimization. The maxima in the displayed fixed representative do not occur exactly at the poles for small $\ell$: the normalized centre value is $(1+\ell^2/4)^2$, with coefficient only $1/2$. The minimizer in boost coordinates is unique for every scale; this does not assert a unique conformal map, or that its boost vanishes at finite scale.

## The boost minimization

Represent the sphere by the future null rays $(1,y)$, $|y|=1$, in Minkowski space. A Lorentz transformation with first row $(a,b)$ takes $(1,y)$ to $(a+b\cdot y)(1,\widetilde y)$, $a=\sqrt{1+|b|^2}$. Differentiating along the null cone shows that the round length factor at $y$ is $(a+b\cdot y)^{-1}$: the null term and its cross term vanish in the Minkowski squared length. Every $b\in\mathbb R^5$ occurs, and changing the left spatial rotation does not change that factor. Use this for the **inverse** conformal map and change variables to $y$ in the maximum. A two-form's squared norm gains the fourth power of the forward scale. Hence
$$
 J_\ell^{1/4}=\min_b V(b),\quad
 V(b)=\max_y E_\ell(y)^{1/4}\left(\sqrt{1+|b|^2}+b\cdot y\right).
$$
The two antipodal round pole points have equal positive $E_\ell(p)=48(1+\ell^2/4)^2/\ell^4$ by 06V-XIX. They give $V(b)\ge E_\ell(p)^{1/4}a$, so $V$ is coercive. For two different boosts take an active $y$ at an interior point of their connecting segment. Its weight is positive; strict convexity of $\sqrt{1+|b|^2}$ gives strict inequality in the convexity test. Thus the minimizing boost exists and is unique. Reflection $x\mapsto-x$ acts on the round sphere by $(v,w)\mapsto(-v,w)$ for $v\in\mathbb R^4$, $w=(|x|^2-1)/(1+|x|^2)$. Since $E_\ell$ has this symmetry, the unique boost is $(0,\beta)$.

## Locating the maxima of the fixed representative

Away from the poles $f=f_\ell$ is harmonic. With $q=\nabla f$ and $H=D^2 f$, two differentiations of $\Delta\log f=-|q|^2/f^2$ give the flat density
$$
 -\tfrac12\Delta^2\log f
 =\|H\|_F^2/f^2-4q^T Hq/f^3+3|q|^4/f^4.
$$
The round density is $\lambda^{-4}$ times this expression. On a bounded chart region with nearest-pole distance $r\ge R\ell$, $R\ge1$, bounds $|\nabla^j(f-1)|\le C_j\ell^2 r^{-2-j}$ for $j=1,2$ and $f\ge1$ give $E_\ell\le C\ell^4r^{-8}$. For $|x|>3$ one has $r\asymp |x|$ and $\lambda^{-4}=O(|x|^8)$, so instead $E_\ell\le C\ell^4$, including the point at infinity by continuity. For sufficiently large fixed $R$, these bounds exclude every maximizer outside the two $R\ell$ balls.

Fix $x=p+\ell X$, $|X|\le R$. Up to the biharmonic term $-\log|X|^2$ away from zero, the smooth rescaled log-potential is
$$
 h(X)=\log(1+|X|^2 d(X)),\qquad
 d(X)=1+\ell^2/|2p+\ell X|^2.
$$
On each fixed ball $d(X)-(1+\ell^2/4)=O_R(\ell^3)$ in $C^4$ (also in every fixed $C^k$). Since $1+|X|^2d$ is bounded below, the same $C^4$ estimate holds on replacing $d(X)$ by the constant $d_0=1+\ell^2/4$ in $h$. The pointwise regular part of $-\Delta_X^2 h/2$ thus has uniform error $O_R(\ell^3)$ including $X=0$, by smooth continuation; no distributional mass at the singular gauge origin is included. The constant-$d_0$ expression is exactly $48d_0^2/(1+d_0|X|^2)^4$. As a result,
$$
 \frac{\ell^4 E_\ell(p+\ell X)}{48}
 = (1+\ell p\cdot X+\ell^2|X|^2/2)^4
 \frac{d_0^2}{(1+d_0|X|^2)^4}
 +O_R(\ell^3).
$$
Uniform convergence first places all maxima in a fixed small neighborhood of $X=0$. There the last display is bounded above by $1-c|X|^2+C\ell |X|+C\ell^2$ for absolute positive $c,C$. Since the centre value is at least one, every maximizer has $|X|=O(\ell)$. Put $X=\ell z$. Uniformly on bounded $z$ the expression becomes
$$
 1+\ell^2\left(\tfrac12+4p\cdot z-4|z|^2\right)+O(\ell^3).
$$
The coefficient equals $3/2-4|z-p/2|^2$. Comparing a maximizer with $z=p/2$ proves that every fixed-chart maximizer in this core has $x=p+\ell^2(p/2+o(1))$ and that the maximum $E_{\max}$ has the claimed expansion.

## Why conformal optimization cannot remove the correction

Take a reflected pair of maxima; they have the same latitude $w=O(\ell^2)$ and opposite first four round coordinates. For any boost their larger weight factor is at least $a+b_5w\ge\sqrt{1-w^2}$, by minimization of $\sqrt{1+b_5^2}+b_5w$. The trial boost zero attains $E_{\max}$, so
$$
 E_{\max}(1-w^2)^2\ \le\ J_\ell\ \le\ E_{\max}.
$$
The relative gap is $O(\ell^4)$, below the reported correction. For the optimizing scalar boost, $\sqrt{1+\beta^2}+\beta w\le1$ and hence $|\beta|\le2|w|/(1-w^2)=O(\ell^2)$. Neither inequality identifies the exact finite-scale optimal map.

**Consequence for phases.** If a unit-entry phase matrix realizes any orientation-preserving conformal representative of this actual ASD connection as the bottom rank-two singular-bundle connection, 06V-XIX proves $|F|^2\le12(L/g)^4$ for row-centred round derivative norm $L$ and positive singular gap $g$. Consequently $\sup L/g\ge (J_\ell/12)^{1/4}=\sqrt2\,\ell^{-1}(1+3\ell^2/8+o(\ell^2))$. Sharpness here is for the curvature minimization only; no existence or matching phase realization is proved.

[06V-XIX, charge-two companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.7) supplies the curvature normalization, removable centre and conditional phase inequality; see also [Jackiw, Nohl and Rebbi](https://doi.org/10.1103/PhysRevD.15.1642) for the multi-instanton ansatz. The exact algebra checks accompanying this note supplement the analytic compactness and maximum arguments. AI-assisted manuscript; not human peer reviewed.



## Reproduce

Run the following commands (NumPy and SymPy):

```sh
python3 verification/variable_minimax.py
python3 verification/conformal_peak.py
```

Compare with the corresponding hyphenated reference logs.
