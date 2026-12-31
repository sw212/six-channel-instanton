# Charge-two fractional moments: the entropy endpoint and finite-tilt retuning

## The entropy endpoint selects the two zoom gauges

06V-LX. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Use $k=\lambda/2$, $h=k e^{-k^2}$, $L'=\log(1/h)$, and the balanced equal-scale charge-two conformal moment $S_p(\phi)=\int \rho_\phi^p d\nu$, $\rho_\phi=|\phi^*F|^2/3$, in normalized round volume. For $p>0$ set $E_p(\phi)=(S_p(\phi)-1)/p$; define $E_0(\phi)=\int\log\rho_\phi d\nu$. At $p=0$ the raw $S_0=1$ in every gauge; it is the right derivative, **not the raw zeroth moment**, that selects gauges.

Fix $0<p_0<1/2$. Uniformly on the full closed interval $0\le p\le p_0$, for all sufficiently small $k$ the only global maximizing boosts modulo rotations are two exactly axial ones, at rapidities
$$
 \pm\{L'-[2+5a(p)/4]k^4+o(k^4)\},\qquad
 \max E_p=a(p)k^4+o(k^4).
$$
For $p>0$ put $a(p)=A(p)/p$ with the subcritical coefficient from XLVII; at zero,
$$
 a(0)=12\int_0^\infty \langle\log g(y,u)\rangle\,dy/y^5
 =6\left\langle\sqrt{1-b^2}\arccos b\right\rangle>0,\qquad b=(4u^2-1)/3.
$$
Here $u$ is one coordinate of a uniform point of $S^3$, $g=1+2b y^4+y^8$. The formula includes every joint $p=p(k)\downarrow0$ with no speed restriction. The normalized gain from moving off the corrected center is $[5m/8](a(p)+8/5)^2 k^8+o(k^8)$ uniformly, $m=4(1-p)$; this is not an eighth-order expansion of the full moment.

**Global tightness despite the degenerating curvature.** At each pole the balanced density on its own physical hemisphere is between fixed positive multiples of its single round template's conformal Jacobian. Indeed, in the corrected chart the relative density $f$ of XLVII is bounded above and below on its hemisphere $y=hR\le1$: the physical angular polynomial at zero scale is $1-r^2+r^4(1+2u^2)/12$, strictly positive on the closed unit interval, with uniform small-scale perturbation. In the exact expression of LVII the remaining factor is uniformly comparable to one there: $1+h^2R^2\in[1,2]$, and the denominator $(1+h^2R^2)^2+(1-\delta)e^{-2k^2}R^2$ is comparable to $1+R^2$. Thus in *any* observation gauge the full density is pointwise at most $C\max(B_+^{-4},B_-^{-4})$, where $B_i=\cosh D_i+(n_i\cdot Y)\sinh D_i$ and $D_i$ is the hyperbolic boost distance from that corrected single-pole zoom (rotations do not alter round volume). At the centered gauge the density is at least $c_0>0$ everywhere: on the far hemisphere it is $f_-\gamma^{-4}$ with $\gamma=(h^2+y^2)/(1+h^2y^2)\le1$ in the opposite chart.

Now $B_i\ge e^{D_i}(1+n_i\cdot Y)/2$. The $p_0$-moment of $H=\max_i(1+n_i\cdot Y)^{-4}$ is bounded independently of axes, because the single-coordinate round density is $3(1-t^2)/4$ and $4p_0<2$. Concavity or Hölder gives $\int H^p\le(\int H^{p_0})^{p/p_0}$. Hence all gauges satisfy $S_p\le\exp[p(C_1-4\min D_i)]$, whereas the centered trial has $S_p\ge c_0^p$. For $p=0$ differentiate these bounds from the right at fixed nondegenerate physical core. This gives coercivity, existence and $\min_iD_i\le C_2$ at every optimizer, including entropy, uniformly in $k,p$. Unlike an estimate by the *sum* of two unnormalized template moments, no factor independent of $p$ is lost here.

**Compensated chart.** In the nearer centered observation chart let $\rho$ be the entire physical density (both hemispheres), and let $T_p(v)=(v^p-1)/p$, $T_0(v)=\log v$. The objective after a residual boost is exactly
$$
 E_p(s)=\frac{U_{4p}(s)-1}{p}+\int T_p(\rho)(\cosh s+Y_0\sinh s)^{-m}d\nu
$$
on the axial line, and has the same formula in any direction. Here $U_a$ is the uniform round profile with exponent $a$; the Jacobian substitution for the inverse conformal map, then axis-reflection symmetry, gives $U_m=U_{4p}$. At $p=0$ the first term is $-4\int\log B\, d\nu$. Its unique strict maximum is at the origin: reflection makes $\int\log B=\tfrac12\int\log[1+(1-Y_0^2)\sinh^2s]>0$ if $s\ne0$. For $p>0$ strict Jensen for the round Jacobian gives $U_{4p}(s)<1$ off zero. The limiting profiles and their first three spatial derivatives depend continuously on the compact power interval, with Hessian at the origin $-4mI/5$ for the normalized objectives.

In the near hemisphere, $c\le f\le C$ gives $|T_p(f)|\le C|f-1|$, so its integral is $O(h^4(1+L'))$. In the far hemisphere, parametrized by the opposite $0\le y\le1$, the observed density is $f_-\gamma^{-4}$, observed radial volume $12h^4 y^3(1+h^2y^2)^{-4}dy$. One has $|T_p(f_-\gamma^{-4})|\le C(1+|\log y|)y^{-8p_0}$ by the mean value formula in $p$, $f_-$ bounded above and below, and $\gamma\ge y^2$. This is integrable with the radial $y^3$ weight. Hence $\|T_p(\rho)\|_1=O(h^4(1+L'))$ uniformly even at zero. The compensated objectives approach their single-template profiles uniformly in $C^3$ on the common bounded chart. By strict separation and then uniform strict negative curvature, the two maximizing gauges are locally unique and exactly axial (the four transverse reflections act on each chart). Existence on both sides follows from pole exchange and their diverging separation. This localization is for $E_0$, not for the identically constant $S_0$.

**Centered value and dipole.** The centered near integral of $T_p(f)$ equals the *exterior volume* minus the near integral of $f-1-T_p(f)$, since the near hemisphere carries exactly one unit of curvature mass. Exterior volume is $3h^4+o(h^4)$. On the near physical range $c\le f\le C$, $|f-1-T_p(f)|\le C(f-1)^2$ uniformly, including $p=0$. The XLVII estimate $|f-1|\le C(h^2+y^2)^2$ makes the near remainder after scaling dominated by $C y^3$; pointwise $f\to g(y,u)$. As $\langle g-1\rangle=y^8$, the resulting centered near coefficient is $12\int_0^1\langle T_p(g)\rangle y^{-5}dy$. In the far chart the preceding integrable envelope gives coefficient $12\int_0^1 \langle T_p(y^{-8}g)\rangle y^3dy$. Their sum is $a(p)$ by inversion $g(y)=y^8g(1/y)$. Dominated convergence along arbitrary converging sequences of $p$ gives uniform little-o errors, not an interchange based solely on fixed-power results.

With $Y_0=(R^2-1)/(R^2+1)$ in the centered chart, the near contribution to $\int(1-Y_0)T_p(\rho)$ is $-(8/5)h^4+o(h^4)$ uniformly. The LVII jet of $f$ at fixed $R$ has fourth-order angular mean $8Y_0$, and $T_p'(1)=1$ for all $p$ including zero. The integrable domination $C(1+R^2)$ after division by $k^4$ follows as in LVII, with the near hemisphere indicator kept instead of assigning density zero in the far region. The far contribution is $O(h^6)$ since its entire normalized contrast has absolute integral $O(h^4)$ and $1-Y_0\le2h^2$ there. Thus the axial dipole of $T_p(\rho)$ is $(a(p)+8/5)h^4+o(h^4)$. Multiply by $-m$ for the derivative at zero. The actual normalized axial curvature is $-4m/5+o(1)$ on the shrinking optimizer segment. Taylor's formula gives the stated displacement, gain, and value, uniformly. Replacing $h$ by $k$ in these fourth- and eighth-order terms does not affect the remainders.

**Finite endpoint constant.** Set $z=y^4$. Integrate $\log(1+2bz+z^2)/z^2$ over $z\in[\eta,\infty)$ by parts *before* averaging. The remaining derivative term splits as
$$
 2b/z-b(2z+2b)/(1+2bz+z^2)+ 2(1-b^2)/(1+2bz+z^2).
$$
The logarithmic divergence and boundary terms proportional to $b$ average to zero since $\langle b\rangle=0$; all other finite-endpoint errors are uniform as $\eta\downarrow0$. The final term integrates to $2\sqrt{1-b^2}\arccos b$ continuously also at $b=1$. Since $dy/y^5=dz/(4z^2)$, this gives the closed angular expectation in the statement. No claim of a higher-charge phase realization.

Independent endpoint audit. The bound on the compensated near remainder after changing from the chart radius to $y$ follows directly: its rescaled measure is bounded by $C y^3/(h^2+y^2)^4$ and its pointwise remainder by $C(h^2+y^2)^4$. The product is integrable uniformly, including the shrinking inner layer. The closed angular coefficient has integrand continuous at $b=1$ with limit zero; direct semicircle integration gives 8.94375529901.

Source: [Released charge-two optimizer and Hessian results](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.26). Computations are numerical diagnostics, not substitutes for the uniform analytic estimates.

## Finite core-scale tilt: optimal rapidity retuning and peak price

06V-LXI. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

For the balanced equal-scale charge-two family on round $S^4$ let $\lambda\downarrow0$, $p=1-\lambda^{2-\alpha}$, $0<\alpha<2$ fixed, $\epsilon=4(1-p)$ and $F=I_p/I_p(0)$. Let $D_*$ be the exact positive axial maximizing rapidity from 06V-LIV, and $F_{\max}=F(D_*,P)$ with $P$ a pole. For boost direction $n$, let $\theta=\arccos|n\cdot P|$, $a=\theta/\lambda$, $\delta=D-D_*$. Uniformly on bounded $(\delta,a)$, in every transverse direction,
$$
 \frac{F_{\max}-F(D,n)}{\epsilon^2D_*}
 =\frac{e^{2\delta}-1}{2}-\delta+\frac{a^2e^{2\delta}}4+o(1).
$$
The limiting loss at unretuned rapidity is $a^2/4$. Among bounded rapidity offsets, the optimal retuning is $\delta_a=-\tfrac12\log(1+a^2/2)$, giving limiting loss $\tfrac12\log(1+a^2/2)$. The peak relative to the maximizing gauge's peak tends to $(1+a^2/2)^{-2}$ at this retuning. For bounded $\delta$ but $\theta/\lambda\to\infty$, the normalized loss tends to infinity. This finite-displacement theorem does not itself localize gauges with unbounded rapidity displacement, and is not a charge-two phase-row construction. In particular, the last ratio concerns peak density, not the moment or a bound attained by phase data.

**Physical angular moment.** Write $d\mu_p$ for the probability proportional to the physical curvature density raised to power $p$ times round volume, $T=P\cdot y$, $r^2=1-T^2$, $x=n\cdot y$ and $R=1-x^2$. The two stereographic core charts give $\mathbb E_p r^2/\lambda^2\to2$ with uniform integrability (06V-LIX: the weight at large chart radius $s$ is bounded by $C s^{5-8p}$ for $p\ge 15/16$). Reflect the transverse coordinate $Y$ in the tilt direction using simultaneous reflection of all transverse coordinates; in particular $\mathbb E(TY)=0$. Exactly,
$$
 \mathbb E R=\mathbb E r^2+\sin^2\theta\,[\mathbb E T^2-\mathbb E Y^2],\qquad 0\le\mathbb E Y^2\le\mathbb E r^2.
$$
It follows uniformly for bounded $a$ that $\mathbb E R=\lambda^2(2+a^2+o(1))$. The pointwise projection bound $\sqrt R\le r+\sin\theta$ transfers uniform integrability to $R/\lambda^2$ in this window. This uses no full transverse rotational symmetry of the physical density.

**Reflected moments and normalization.** For $h=\sinh^2D$, $Z=\log(\cosh D+x\sinh D)$, the exact identity $B(x)B(-x)=1+hR$ and central symmetry give $\mathbb E Z=\tfrac12\mathbb E\log(1+hR)$. Since $\sinh(2s_c)=4\lambda^{-\alpha}s_c$ and $D_*=s_c+o(1)$, we have $\lambda^2e^{2D_*}\sim2\epsilon D_*$ and $\epsilon D_*^2\to0$. Uniform integrability and $h\lambda^2\to0$ yield
$$
 \mathbb E Z=\tfrac12 h\lambda^2(2+a^2+o(1)).
$$
Pointwise compare $Z(x)$ with $Z(\operatorname{sgn}x)=\pm D$: $|\partial_x Z|\le e^{2D}$, $1-|x|\le R$, and $|Z|\le D$. Therefore $|\mathbb E Z^2-D^2|\le2D e^{2D}\mathbb E R=o(D_*)$. At $x=0$ either sign works. In $F=\mathbb E e^{-\epsilon Z}$ the third-order error is $O(\epsilon^3 D^3)=o(\epsilon^2D_*)$. Subtract the two expansions at $(D_*,0)$ and $(D_*+\delta,a\lambda)$: the negative-mean difference in regret contributes $e^{2\delta}(2+a^2)/4-1/2$, the second-moment difference contributes $-\delta$, in units $\epsilon^2D_*$. This proves the formula. Differentiating the strictly convex limiting profile gives its stated unique minimizer and minimum; the convergence is uniform on any compact retuning interval containing it.

**Peak and larger tilt.** In the balanced gauge the curvature density has global peak $J$ at the two poles for small $\lambda$. Under inverse boost the supremum of the transformed density lies between $J(\cosh D+|\cos\theta|\sinh D)^4$ (evaluate at a pole) and $J e^{4D}$ (global bound). Thus, for $a$ bounded, its ratio to $J e^{4D_*}$ tends to $e^{4\delta}$ in the additive comparison sense, giving the claimed retuned ratio.

For $\theta/\lambda\to\infty$ we have $\sin\theta/\lambda\to\infty$. An event $r\le K\lambda$ has probability bounded below uniformly (Markov with the physical second moment and fixed large $K$ suffices). On it $\sqrt R\ge |T|\sin\theta-r\ge\sin\theta/2$ eventually. Thus $\mathbb E Z\ge c\log(1+h\sin^2\theta/4)\gg\epsilon D_*$ in the sense that the ratio tends to infinity: $h\lambda^2\asymp\epsilon D_*\to0$ for bounded $\delta$, but $h\sin^2\theta/(\epsilon D_*)\to\infty$. The uniform Taylor upper bound uses $Z^2\le D^2$; the subtracted second-moment term can save only $O(\epsilon^2D_*)$. The normalized loss diverges. No uniformity at $\alpha=0,2$ is claimed.

Source: [Released charge-two optimizer and Hessian results](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.26). Computations are numerical diagnostics, not substitutes for the uniform analytic estimates.
