# Charge-two fractional moments: from polynomial escape to the inverse-logarithmic layer

## Escaping boosts throughout the polynomial detuning range

06V-LIV. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

In the balanced charge-two problem set $L=\log(1/\lambda)$, $p=1-c\lambda^2$, $\epsilon=4c\lambda^2$. Suppose $c\to\infty$ and $c\lambda^2(1+L)^5\to0$. This includes $c=\lambda^{-\alpha}$ for **every** fixed $0<\alpha<2$. Let $s_c>0$ satisfy $\sinh(2s_c)=4c s_c$. Modulo rotations, there are exactly two maximizing boosts. Both lie on the pole axis, at rapidities $\pm(s_c+o(1))$. With $H_c(s)=4c(2cs^2-\sinh^2s)$,
$$
 \sup I_p/I_p(0)=1+\lambda^4 H_c(s_c)+O(\lambda^6 c^3(1+L)^5).
$$
The error is $o(\lambda^4 c^2)$, and even $o(\lambda^4)$ when $c^3\lambda^2(1+L)^5\to0$ (hence for $\alpha<2/3$). It follows that the leading gain is $2\lambda^4 c^2(\log c)^2(1+o(1))$ and the unsigned rapidity is $(\log c+\log\log c+\log4)/2+o(1)$. No additive $o(\lambda^4)$ is asserted for arbitrary polynomial $c$, nor any construction of phase rows.

**Global localization.** The first reciprocal-mass cap estimate of 06V-L confines all maximizers to $D\le 2L+C$. Its uniform pair estimate still holds since $\epsilon(1+L)^2=o(1)$. For $F\ge1$ it implies $\log(1+a\lambda^2\sinh^2D)\le C\epsilon D^2=o(1)$, hence $e^{2D}\le Cc(1+L)^2$. Enlarge this last upper bound by a fixed absolute factor so that it also includes the unit neighborhoods of all maximizers and $s_c\pm1$; the latter satisfy $e^{2s_c}\asymp c s_c$, $s_c=O(1+L)$. Let $D_*$ denote the radius of that enlarged ball. In particular $\lambda e^{D_*}=o(1)$, rather than merely a crude bound exponential in an unknown multiple of $D_*$.

**Exact transverse elimination without losses in the exponents.** Write $b=vP+w$, $A_b=\sqrt{1+|b|^2}$ and $Z=\log(A_b+b\cdot y)$. Its spherical Lipschitz constant is at most $\sinh D$, by maximizing $|b|\sqrt{1-t^2}/(A_b+|b|t)$ over $-1\le t\le1$. Couple $y$ to $\operatorname{sign}(T)P$ at expected spherical distance $O(\lambda)$ using $\mathbb E r^2=O(\lambda^2)$, $r^2=1-T^2$; the polar law is fair. Thus uniformly throughout the enlarged ball,
$$
 (F-1)/\epsilon= -\tfrac12\log(1+|w|^2)+O(\lambda e^{D_*}+\epsilon D_*^2).
$$
The exponential expansion here uses $\epsilon D_*=o(1)$. The error is $o(1)$; all maximizers have $w=o(1)$. Moreover the error tends to zero with two transverse derivatives in a fixed tube around the axis. Indeed $B=A_b+b\cdot y\ge1/(2A_b)$ and $|\nabla_b B|^2=2B/A_b-1/A_b^2$. Consequently the first three derivatives of $\log B$ are bounded by absolute constants, since $|D_b^2B|\le1/A_b$ and $|D_b^3B|\le C/A_b^2$. The third derivatives of $(F-1)/\epsilon$ are bounded as well; normalized exponentials satisfy $e^{\epsilon |Z|}=O(1)$. Symmetric second differences in transverse directions with mesh $h$ now bound the second derivative error by $O(h+h^{-2}\|\mathrm{error}\|_\infty)$, and polarization treats cross terms. The chosen enlarged ball contains these neighborhoods (the map $b\mapsto D$ is 1-Lipschitz). Strictly negative transverse Hessian throughout the tube, and the exact reflection at $w=0$, give exact axiality.

**Quantitative axial estimate.** On $|s|\le D_*$, let $Z=\log(\cosh s+T\sinh s)$, $x=r^2\sinh^2s$. Symmetry gives $\mathbb E Z=\tfrac12\mathbb E\log(1+x)$. The error in replacing the logarithm by $x$, including its first two derivatives, is $O(r^4 e^{4D_*})$ using $x'=2r^2\sinh s\cosh s$, $x''=2r^2\cosh(2s)$ and the elementary derivatives of $\log(1+x)-x$. Comparing $Z^2$ to its value at the nearer pole gives an expected $C^2$ error of at most $C(1+D_*)^2e^{2D_*}\mathbb E r^2$: $|1-|T||\le r^2$, $|\partial_T Z|\le e^{2D_*}$, $\partial_T Z'=B^{-2}$, $Z''=1-(Z')^2$, $|Z'|\le1$. The exponential Taylor remainder has $C^2$ size $O(\epsilon^3(1+D_*)^3)$ under $\epsilon D_*=o(1)$. Finally the explicit physical integrals from LI and XLVIII give
$$
 \mathbb E r^2=2\lambda^2+O(\lambda^4(1+L+c)),\qquad
 \mathbb E r^4=O(\lambda^4(1+L)).
$$
The second estimate survives here: the rescaled integral through $2/\lambda$ introduces only $\exp(O(c\lambda^2L))=O(1)$ relative to the power at $p=1$. The first follows by the uniform $O(\lambda^2)$ derivative in $p$. Substitution using $e^{2D_*}\le Cc(1+L)^2$ bounds the $C^2$ error of $F-1-\lambda^4H_c$ by $C\lambda^6 c^3(1+L)^5$. In particular, divided by $\lambda^4 c^2$ this tends to zero. The model gap away from the two unit neighborhoods of $\pm s_c$ is at least a constant times $c^2s_c$ by monotonicity and integration of $H_c''\le-kc^2s_c$ there. Strict curvature within the two neighborhoods gives exactly one maximizer in each by evenness. Their displacement tends to zero by the derivative estimate. Optimizing the uniform value error proves the stated bound.

Beyond the quantitative remainder above (see 06V-LV for the leading optimizing gauge): $1-p$ comparable to or larger than $L^{-5}$ but below the already studied inverse-logarithm transition. The fifth logarithmic power is a sufficient error budget, not a proven boundary.

Source: [Earlier charge-two fractional-moment companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.24). The checked computations below are supporting diagnostics; exact axiality and global uniqueness use the analytic proofs.

## The optimizing gauge across the whole intermediate and inverse-logarithmic fractional layer

06V-LV. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Write $L=\log(1/\lambda)$, $\epsilon=4(1-p)>0$, $c=\epsilon/(4\lambda^2)$ and $F=I_p/I_p(0)$. All boosts are described modulo isometry. For the balanced charge-two family the following two statements concern its *global* conformal moment maximum.

1. If $c\to\infty$ and $t=\epsilon L\to0$, then exactly two maximizing boosts are axial, at signed rapidities $\pm(s_c+o(1))$, where $\sinh(2s_c)=4cs_c$, $s_c>0$. Their gain $F_{\max}-1\sim\epsilon^2s_c^2/2$. This leading formula covers arbitrarily slow approach to the inverse-log scale. It supplies no additive fourth-order accuracy throughout this range.
2. If $t$ stays in a compact subinterval of $(0,\infty)$, define $R$ with density proportional to $r^3/(1+r^2)^4$ on $r\ge0$. There is exactly one $\kappa_t>0$ satisfying
$$
 \mathbb E\frac{\kappa_t^2 R^2}{1+\kappa_t^2R^2}=\tfrac12(1-e^{-2t}).
$$
The two global maximizing boosts are exactly axial, at signed rapidities $\pm[L+\log(2\kappa_t)+o(1)]$. The normalized optimal value improves the earlier leading boundary law to
$$
 F_{\max}=\cosh(t)+\epsilon\left[\sinh(t)\log(2\kappa_t)-\tfrac12 e^t\mathbb E\log(1+\kappa_t^2 R^2)\right]+o(\epsilon).
$$
The correction is to the ratio with the *actual balanced moment*, not directly to the unnormalized total. Parameter $t$ here is four times the detuning parameter in 06V-XLV. These conclusions do not produce an exact phase realization.

**Stationary radial localization.** At $b=n\sinh D$ put $x=n\cdot y$, $A=1+(1-x^2)\sinh^2D$, $h=\operatorname{artanh}(x\tanh D)$, $W=A^{-\epsilon/2}\cosh(\epsilon h)$. Central symmetry gives $F=\mathbb E_p W$; the exact radial derivative divided by $\epsilon$ is
$$
 \mathbb E_p W[-(1-x^2)\sinh D\cosh D+x\tanh(\epsilon h)]/A .
$$
The reciprocal bound of 06V-L excludes $D>2L+C$. Thus $W$ is bounded above and below uniformly when $t$ is bounded. At any nonzero radial stationary point, $\mathbb E_p W(1-1/A)\le \tanh(\epsilon D)\mathbb E_p(W/A)$, since $\coth D\ge1$. In the first regime the occupation cap estimate $\mathbb P_p(1-x^2\ge a\lambda^2)\ge1/2$ gives $\lambda^2\sinh^2D\le C\epsilon D=o(1)$, with absolute $a>0$. In the second, $\mathbb E_p(1/A)\ge c_0>0$, whence $\mathbb P_p(1-x^2\le C_0 e^{-2D})\ge c_1>0$ for $D\ge1$. The density bound $C\lambda^{-4}$ and round cap volume $O(e^{-4D})$ imply $D\le L+C_1$. The same positive-mass cap must meet the polar core of angular radius $C_2\lambda$ about one of $\pm P$, because the two cores together carry arbitrarily high mass for large $C_2$ (06V-XLVIII). Therefore the distance of the axis $\pm n$ from the real pole axis is $O(e^{-D}+\lambda)$, and the transverse Cartesian component $w$ of $b$ stays bounded. Lower localization in regime two follows by $F\le\cosh(\epsilon D)$ and the axial trial $D=L$ which achieves $\cosh(t)+O(\epsilon)$ by the compact calculation below. Since $t$ stays away from zero, $D\ge L-C_3$. The balanced chart is not a maximizer here. In regime one it is excluded by its positive axial Hessian (XLVIII).

**Very near the invariant power ($t\to0$).** On a fixed enlargement of the maximizing ball we have $\lambda e^D=O(\lambda+\sqrt{\epsilon L})=o(1)$. Couple $y$ to its nearer pole, at expected distance $O(\lambda)$. For $Z=\log(\sqrt{1+|b|^2}+b\cdot y)$ the spherical Lipschitz constant is at most $\sinh D$. Since $e^{\epsilon D}$ is bounded, the error in $(F-F_0)/\epsilon$ from replacing the law by the fair polar pair is $o(1)$, with
$$
 F_0(v,w)=(1+|w|^2)^{-\epsilon/2}
   \cosh(\epsilon\operatorname{arsinh}(v/\sqrt{1+|w|^2})).
$$
Projection to $(v,0)$ raises the polar-pair moment by at least $(1+|w|^2)^{\epsilon/2}$ as a ratio. Since $F_0$ stays bounded below, every actual optimizer has $w=o(1)$. The comparison holds in transverse $C^2$ on a fixed tube by the uniform third derivative and finite-difference argument of LIV (first three derivatives of the boost logarithm in Cartesian boost coordinates are absolutely bounded). There $(\log F_0)/\epsilon$ has the same limiting transverse Hessian as $-\log(1+|w|^2)/2$: the first two $w$ derivatives of $\operatorname{arsinh}(v/\sqrt{1+|w|^2})$ are bounded independently of $v$ and $\tanh(\epsilon D)=o(1)$. The function $F_0=1+o(1)$ throughout and its scaled transverse gradients are bounded in the tube, so the same Hessian statement holds for $F_0/\epsilon$. Strict negativity and the exact reflection show axiality.

On the positive axis let $x=|T|$, $r^2=1-x^2$, $u=r^2\sinh^2s$. The variable $r^2/\lambda^2$ is uniformly integrable with mean $2+o(1)$ by the rescaled physical core density in XLVIII. Whenever $\lambda^2\sinh^2s=o(1)$,
$$
 \mathbb E_p[r^2/(1+u)]=(2+o(1))\lambda^2,\qquad
 \mathbb E_p[r^2u/(1+u)^2]=o(\lambda^2).
$$
The same holds with weight $W=1+o(1)$ since $\epsilon s=o(1)$. For $s\to\infty$, $0\le s-h\le C r^2+\tfrac12\log(1+u)$ using $h=\log(\cosh s+x\sinh s)-\tfrac12\log(1+u)$; hence $\mathbb E(s-h)=o(1)$. The positive term in the stationary equation is therefore $(1+o(1))\epsilon s$ while the magnitude of the negative term is $(2+o(1))\lambda^2\sinh s\cosh s$. The maximizing $s$ actually diverges: on every fixed interval $0<s\le D_0$ the ratio of the positive term to $\epsilon s$ tends uniformly to one by $x\to1$ in probability (the ratio extends continuously to zero); the negative term is $O_{D_0}(\lambda^2s)$. Thus $\sinh(2s)/(4cs)\to1$, giving $s=s_c+o(1)$.

For uniqueness differentiate the exact axial slope on $|s-s_c|\le1$. Uniformly there $\lambda^2\sinh^2s\asymp\epsilon s=o(1)$. Differentiating the negative term gives $-(2+o(1))\lambda^2\cosh(2s)$: the denominator correction is $O(\cosh(2s)\mathbb E r^2u/(1+u)^2)$ and $|W'|\le C\epsilon W$ by $|Z'|\le1$. Differentiating the positive term costs $O(\epsilon)+O(\epsilon s\,\mathbb E[u/(1+u)])=o(\epsilon s)$ using $|h'|=x/(1+u)\le1$. The slope is strictly decreasing, so there is exactly one positive maximizing radius. Finally $|F-\cosh(\epsilon s)|\le C\epsilon\mathbb E\log(1+u)+C\epsilon\tanh(\epsilon s)\mathbb E(s-h)=O(\epsilon^2 s)+o(\epsilon^2s)$, proving the claimed relative gain.

**Compact limiting optimization at $0<t<\infty$.** Take the positive polar orientation $v>0$, $\kappa=\lambda v$, and transverse $w\in\mathbb R^4$. Localization puts $(\log\kappa,w)$ in a fixed compact set; for the trial $D=L$, $\kappa\to1/2$. On the positive hemisphere write $y=(x,r\omega)$ with $x\ge0$, $r^2=1-x^2$, $\omega\in S^3$. As $\lambda\to0$, $(r/\lambda)\omega$ converges in law to the isotropic $U=R\omega$ above, by XLVIII. Let $B_+=\sqrt{1+|b|^2}+v x+r w\cdot\omega$, and $N=B_+B_-$ for the reflected $B_-$. With $w_\parallel=w\cdot\omega$, the exact identities are
$$
 N=1+(v r-xw_\parallel)^2+|w|^2-w_\parallel^2,\quad
 Z_+=\log B_+=L+\log(2\kappa)+h_+,
 \quad Z_-=-Z_++\log N .
$$
Here $h_+\to0$ in the core, uniformly on parameter compacts, as do its first two parameter derivatives. It and these derivatives are bounded everywhere: $B_+/v$ is uniformly bounded away from zero and infinity there. The first two derivatives of $\log N$ in $(\log\kappa,w)$ are uniformly bounded for bounded $w$, since $N\ge1+(vr-xw_\parallel)^2$ and $vr\le |vr-xw_\parallel|+|w|$. The value is at most $C+2\log(1+r/\lambda)$. On compact core coordinates, $N\to1+|w-\kappa U|^2$ with two derivatives. The physical radial bound $R^3(1+R^2)^{-4p_0}$ for any fixed $p_0>3/4$ dominates all fixed logarithmic moments and a small extra power, uniformly. Expanding $e^{-\epsilon(Z_+-L)}$ and $e^{-\epsilon(Z_-+L)}$ with the integrable second-order Taylor remainder gives in parameter $C^2$ on compacts
$$
 \frac{F-\cosh t}{\epsilon}=
 \sinh t\log(2\kappa)-\tfrac12 e^t\mathbb E\log(1+|w-\kappa U|^2)+o(1).
$$
The same expansion proves the axial trial bound used in localization, independently of any optimizer assumption.

**Unique optimizer and nondegeneracy.** The density of $U$ on $\mathbb R^4$ is strictly radially decreasing. For each radius, a centered ball contains strictly more mass than its nontrivial translate: pair the two set differences by reflection in their perpendicular bisector. Layer integration for the strictly increasing logarithmic cost therefore gives its strict minimum in $w$ at zero. Its Hessian there is a positive scalar matrix: the angular average of the diagonal second derivative of $\log(1+|z|^2)$ is $(2+|z|^2)/(1+|z|^2)^2$. At $w=0$ differentiation in $\log\kappa$ gives the stated root, strictly decreasing objective derivative because $2\mathbb E[\kappa^2 R^2/(1+\kappa^2R^2)^2]>0$. The two blocks have zero mixed Hessian by radial symmetry. The root is unique as the expectation increases from zero to one. Uniform compactness, strict maximality and local negative definite Hessian (uniform for compact $t$ intervals) give exactly one positive-pole maximizer, lying *exactly* on the axis by the simultaneous transverse reflection. Central symmetry gives the mirror boost. This proves the correction and locations. As $t\downarrow0$, $\kappa_t^2\sim t/2$ since $\mathbb E R^2=2$, matching the adjacent rapidity law in its common formal limit; as $t\to\infty$, $\kappa_t\to1$ by beta-prime inversion symmetry. These endpoint limits of the limiting function do not assert a uniform second-order expansion for $t\to0$ or $t\to\infty$.

Source: [Earlier charge-two fractional-moment companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.24). The checked computations below are supporting diagnostics; exact axiality and global uniqueness use the analytic proofs.
