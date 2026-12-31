# Charge-two fractional moments: optimizer displacement, uniform scalar reduction and Hessian conditioning

## Above the inverse-logarithmic layer the opposite core sets the rapidity shift

06V-LVI. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

In the balanced charge-two setup of 06V-LV let $L=\log(1/\lambda)$, $\epsilon=4(1-p)\downarrow0$, $t=\epsilon L\to\infty$, $h=e^{-2t}$. Let $F=I_p/I_p(0)$, and put
$$
 A_\epsilon=2^\epsilon(2-\epsilon)(3-\epsilon)/6.
$$
For sufficiently small cores, modulo isometry the globally maximizing boosts form exactly one axial pair. The positive rapidity satisfies
$$
 D_*=L+\log 2-\frac{5\,2^{-\epsilon}}{(4-\epsilon)A_\epsilon}h+O(h^2)
 =L+\log2-(5/4+o(1))e^{-2t}.
$$
Moreover
$$
 2e^{-t}F_{\max}=A_\epsilon+h 2^{-\epsilon}
   +\frac{5\epsilon\,2^{-2\epsilon}}{2(4-\epsilon)A_\epsilon}h^2+O(\epsilon h^3).
$$
In particular $(F_{\max}-\cosh t)/(\epsilon e^t/2)\to\log2-5/6$. The result treats genuine joint limits; it is not obtained by sending $t\to\infty$ after the compact-$t$ theorem. It gives no charge-two phase realization. 

**An $O(1)$ localization independent of $t$.** Write $B=\cosh D+(n\cdot y)\sinh D$ and $x=n\cdot y$. Central symmetry makes each hemisphere have half the physical mass. (The great boundary has zero mass.) On $x\ge0$, $B^{-1}\le2e^{-D}$; on $x<0$, $B^{-1}\le2e^{-D}/(1+x)$. The cap bound in 06V-L gives $\mathbb E[(1+x)^{-1}\mid x<0]\le C\lambda^{-2}$ uniformly in $n$. Jensen therefore yields
$$
 F\le \tfrac12 e^{-\epsilon(D-L)}
 [e^{-t} 2^\epsilon+e^t (2C)^\epsilon].
$$
The fixed axial trial $v=1/\lambda$ (Cartesian axial projection) gives $F\ge\cosh(t)(1-C'\epsilon)$ directly by the compact calculation below, independently of localization. Hence $D\le L+C''$; $F\le\cosh(\epsilon D)$ from central pairing gives $D\ge L-C''$ using $t\to\infty$. Existence follows from the displayed coercive bound for each fixed parameter. At an optimizer the quantity $K=\lambda^2\mathbb E[(1+x)^{-1}\mid x<0]$ must stay bounded below: comparing the same estimate with $C$ replaced by $K$ to the trial gives $(2K)^\epsilon\ge1-O(\epsilon)$ after retaining the $e^{-t}$ hemisphere term on both sides. In particular the argument does not presume $e^{-2t}=o(\epsilon)$.

Thus the boost axis is within $O(\lambda)$ of the pole axis. Otherwise, on a subsequence their unoriented angle divided by $\lambda$ would diverge. On the two physical cores of angular radius $M\lambda$, $\lambda^2/(1+x)\to0$ uniformly for each fixed $M$ on the negative boost hemisphere. The complementary mass is arbitrarily small as $M\to\infty$ by the physical core law. The rescaled reciprocal has uniformly bounded $3/2$ moment by the cap estimate $\mathbb P(1+x<z)\le C\lambda^{-4}z^2$. Thus $K\to0$ along that subsequence, a contradiction. In the positive polar choice write $b=vP+w$ and $u=\log(\lambda v)$; these estimates put $(u,w)$ in a fixed compact set.

**Core reduction, preserving very small errors.** Set $\kappa=e^u$. In stereographic scaled coordinates on either physical core let $R$ denote the radial variable of XLVIII: angular transverse radius $r=\lambda R/(1+\lambda^2R^2/4)$, $0\le R\le2/\lambda$. Let $U=R\omega$ have the model isotropic probability proportional to $(1+|U|^2)^{-4+\epsilon}dU$ on $\mathbb R^4$, and write $\mathbb E_\epsilon$ for this law. Define
$$
 S(u,w)=(2\kappa)^\epsilon\mathbb E_\epsilon(1+|w-\kappa U|^2)^{-\epsilon},
 \qquad P(u)=(2\kappa)^{-\epsilon}.
$$
Uniformly in $C^2$ on any fixed parameter compact,
$$
 2e^{-t}F=S(u,w)+hP(u)+O(\epsilon\lambda^{1/3}).
$$
Here and below the probability convention is conditional on a physical hemisphere; its normalization matters. To check the rate split at $R=\lambda^{-1/4}$. On the inner part the exact hemispherical density from XLVIII divided by its model, after ignoring a common normalizing scalar, is $1+O(\lambda^2(1+R^2))$: use the explicit stereographic Jacobian, $q-1=O(\lambda^2)$, the smooth positive $m_q$ near the pole and the formula for $r$. The omitted tail has measure $O(\lambda^{3/4})$ even in the original measure, since for $p\ge7/8$ both radial weights are bounded by $C R^{-4}$ for $R\ge1$. Normalization therefore differs by $O(\lambda^{3/4})$. On the inner part, $Z_+-L-\log(2\kappa)=O(\lambda^2(1+R^2))$, and $\log N-\log(1+|w-\kappa U|^2)=O(\lambda^2(1+R)^4)$, also with two parameter derivatives, with $N=B_+B_-$ as in LV. For the latter estimate expand $vr=\kappa R+O(\lambda^2R^3)$ and the polar coordinate $x=1+O(\lambda^2R^2)$ in the two exact sums of squares, using denominators at least 1 and the uniformly bounded first two logarithmic derivatives. These errors are $O(\lambda)$ even at the inner cutoff. The two scaled exponentials have uniformly bounded values; after subtracting their constant 1, they and their first two derivatives are bounded by $C\epsilon(1+\log(2+R))$ (the near-core exponential $N^{-\epsilon}$ is bounded above). Thus both tail and normalization contributions are $O(\epsilon\lambda^{1/3})$, using total mass one to remove the constants in each expectation. This proves the estimate, including the axis trial.

**Unique maximizing pair.** Subtract $1+h$ and divide the last estimate by $\epsilon$. In $C^2$ on compacts the result tends to $\log(2\kappa)-\mathbb E_0\log(1+|w-\kappa U|^2)$. As in LV the strictly decreasing radial density implies a strict unique transverse optimum $w=0$, with negative definite Hessian; the axial derivative vanishes only at $\kappa=1$ by inversion symmetry of the beta-prime $(2,2)$ law, and its second derivative is negative. Mixed derivatives vanish there. Compact localization and negative Hessian now give a unique global maximizer on the positive-pole side, exactly axial by reflection; its negative mirror is the only other one.

**Why the shift is exponentially small rather than order $\epsilon$.** At $w=0,u=0$, the factor $(1+R^2)^{-\epsilon}$ in the dominant pole cancels the full detuning of its input density. After tilting, $X=R^2/(1+R^2)$ has the *exact* beta $(2,2)$ law independently of $\epsilon$. In particular $\mathbb E(1-2X)=0$, $\mathbb E(1-2X)^2=\mathbb E[X(1-X)]=1/5$. Beta integration gives $S(0,0)=A_\epsilon$, $S_u(0,0)=0$ and
$$
 S_{uu}(0,0)=-\epsilon A_\epsilon(4-\epsilon)/5 .
$$
The derivatives up to order three of $S/\epsilon$ of positive order are bounded near the root, by differentiation under the model integral (all needed logarithmic derivatives are bounded). With $P'(0)=-\epsilon 2^{-\epsilon}$, the axial slope equation and uniform negative curvature first give $u=O(h+\lambda^{1/3})$, then $u=-5h2^{-\epsilon}/[(4-\epsilon)A_\epsilon]+O(h^2+\lambda^{1/3})$. Taylor expansion of the optimized value gives the displayed second-order benefit of shifting from $u=0$. For every fixed $j$, $\lambda^{1/3}=o(h^j)$ since $t=o(L)$. Finally $D=\operatorname{arsinh}(e^u/\lambda)=L+\log 2+u+O(\lambda^2)$ on the axis. These arguments justify the error hierarchy even when $t$ diverges slowly relative to $1/\epsilon$.

For clarity, the physical sector complement also obeys $|Z_+-L|\le C$ and $\log N\le C+2\log(2+R)$ uniformly on parameter compacts: in a physical hemisphere the axial coordinate is nonnegative and the transverse parameter stays bounded, so $B_+\asymp v$; the product quadratic form grows at most as $(1+R)^2$. This justifies the conditional-expectation tail subtraction.

Source: [Earlier charge-two fractional-moment companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.25). The checked computations below are supporting diagnostics; exact axiality and global uniqueness use the analytic proofs.

## Exact axiality and the displacement of each fixed-power optimizer

06V-LVII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

For the balanced equal-scale charge-two family set $k=\lambda/2$, $h=k e^{-k^2}$, $L'=\log(1/h)$ and $m=4(1-p)$. Keep $0<p<1$ **fixed** while $k\to0$. Modulo rotations there are exactly two global maximizing boosts, both exactly axial. Their signed rapidities are $\pm(L'+s_*)$, where the displacement from the nearer corrected zoom is
$$
 s_*=
 \begin{cases}
 -\dfrac{30}{(4-m)(2-m)(3-m)}k^{2m}+o(k^{2m}),& 1/2<p<1,\\[4pt]
 -30k^4\log(1/k)-(2+5A_*/2)k^4+o(k^4),& p=1/2,\\[3pt]
 -[2+5A(p)/(4p)] k^4+o(k^4),&0<p<1/2 .
 \end{cases}
$$
Here $A_*,A(p)>-\infty$ are precisely the finite critical constant and subcritical excess coefficient of 06V-XLVII, with $A(p)>0$. In all three regimes the core-centered zoom reduces its absolute rapidity. At fixed $p=3/4$ the positive rapidity is $\log(1/k)-4k^2+o(k^2)$, since the corrected center itself is $\log(1/k)+k^2$. These are locations and multiplicities of finite-scale optimizers, not only leading optimum values. None of these fixed-power error estimates is asserted to be uniform as $p$ moves to an endpoint or crosses $1/2$. 

**Residual chart and uniqueness.** Normalize the moment by $V3^p$ as in XLVII. In the positive-pole corrected chart $R=|Z|$ the near physical hemisphere has density $f$ relative to $3$ times round volume, extended by zero outside $R\le1/h$. Let $j$ denote the far hemisphere's corresponding density in this same chart. The normalized moment after a residual inverse boost $b$ is
$$
 S(b)=\int(f^p+j^p)(\sqrt{1+|b|^2}+b\cdot Y)^{-m}d\nu,
$$
where $Y$ is the round coordinate and $d\nu$ normalized volume. Choose its axial coordinate $Y_0=(R^2-1)/(R^2+1)$ so a positive additional signed rapidity is a further contraction of the zoom $Z\mapsto hZ$. Indeed the multiplier for contraction $e^{-s}$ is $(\cosh s+Y_0\sinh s)^{-m}$. XLIII localizes every maximizing gauge to $o(1)$ residual rapidity about one of the two corrected charts. In this chart $\int|f^p-1|d\nu=O(k^4(1+\log(1/k)))$ by XLIV and the inequality $|v^p-1|\le|v-1|$. The far mass tends to zero; directly XLIV gives $O_p(k^{2m})$ for $p>1/2$ (or bound by the total centered excess plus the same near error); XLVI–XLVII give $O_p(k^4(1+\log(1/k)))$ for $p\le1/2$. The inverse-boost multiplier and all its first three parameter derivatives are bounded on a fixed ball. Thus $S$ converges there in $C^3$ to the uniform single-core profile. Its Hessian at zero is $-m(4-m)I/5$, since $\int Y_iY_j d\nu=\delta_{ij}/5$. On one small ball strict concavity follows; all global maximizers are inside this ball or its symmetric partner. Existence and pole-exchange symmetry give one on each side. Each of the four transverse coordinate reflections fixes the actual objective, implying exact axiality of the unique maximizer in either ball.

**Dipole at the center.** Set $S_0=S(0)$, $D_1=\int Y_0(f^p+j^p-1)d\nu$. Then $S'(0)=-m D_1$ on the axial rapidity line. On the far hemisphere $1-Y_0\le2h^2$, so
$$
 D_1=S_0-1-\int (1-Y_0)(f^p-1)d\nu+O(h^2\textstyle\int j^p d\nu).
$$
For $p>1/2$ the error is $o(k^{2m})$; for the other two regimes it is $o(k^4)$. Unlike the full unsigned near variation, the weighted remaining integral is smaller than the critical logarithm, with its coefficient known:
$$
 \int (1-Y_0)(f^p-1)d\nu=-(8p/5)k^4+o_p(k^4).
$$
For detail let $x=R^2$ and $U=\omega_1^2$ in the transverse angular direction. The explicit density of XLIII at $R'=e^{-k^2}R$, multiplied by the Jacobian $e^{-4k^2}(1+x)^4/(1+e^{-2k^2}x)^4$, gives at fixed $R$
$$
 f=1+k^4 Q(x,U)+O_R(k^6),\quad
 Q=\frac{2(4Ux^3+20Ux^2+40Ux-x^3-5x^2+2x-12)}{3(1+x)} .
$$
The order-$k^2$ coefficient vanishes by the corrected dilation. The exact physical $m_q$ and $q=2\sqrt{1+4k^2}-1$ give this jet by ordinary series multiplication. The angular mean of $Q$ is $8(x-1)/(x+1)$. To exchange limit and integral, XLVII gives $|f-1|\le C(h^2+h^2R^2)^2$ in the near hemisphere; outside $R>1/h$, the same bound holds as the right-hand side is bounded below by a positive constant. Hence $(1-Y_0)|f^p-1|/k^4\le C(1+R^2)$ everywhere, integrable against round volume. Use $z=R^2/(1+R^2)$, of beta $(2,2)$ law under round measure. The angularly averaged integral of $(1-Y_0)Q$ is $\int_0^1 96z(1-z)^2(2z-1)dz=-8/5$.

**Converting the dipole into a location.** The centered values from XLIV and XLVII are $S_0-1\sim6k^{2m}/[(2-m)(3-m)]$ above half, $S_0-1=12k^4\log(1/k)+A_*k^4+o(k^4)$ at half, and $S_0-1=A(p)k^4+o(k^4)$ below. These same coefficients hold for the centered actual gauge (not merely after optimization), by the proofs in those notes. Since $A(p)>0$, the dipole has a definite leading sign in all cases. Uniform curvature gives $s_*=O_p(D_1)$. At zero the curvature differs from $-m(4-m)/5$ by at most $O_p(\int|f^p-1|+\int j^p)$; along the short segment it differs by an additional $O_p(|s_*|)$. Substitution in the slope equation proves $s_*=-5D_1/(4-m)+o_p(D_1)$, with error $o(k^4)$ at criticality because $k^8(1+\log(1/k))^2=o(k^4)$. The three stated expressions follow. In the same normalization the benefit of moving from the corrected center is $[5m/(2(4-m))+o_p(1)] D_1^2$, by Taylor's formula; it is a change against the actual centered gauge, not a same-order absolute expansion for the full moment.

Fresh signed-dipole calibrations check displacement and gain separately; the factor $m$ cancels only from the location, not from the gain.

Source: [Earlier charge-two fractional-moment companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.25). The checked computations below are supporting diagnostics; exact axiality and global uniqueness use the analytic proofs.

## One scalar problem determines the optimal gauge and value through fourth order

06V-LVIII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

For the balanced equal-scale charge-two family let $k=\lambda/2$, $h=k e^{-k^2}$, $L'=\log(1/h)$, $m=4(1-p)$ and $d=4p-2$. Use the physical normalization $S_{\max}=\sup_\phi\int|\phi^*F|^{2p}dv/(3^p V)$ and the XLIX functions
$$
 C(h,d)=\int_0^1\frac{y^3dy}{(h^2+y^2)^{2+d}},\quad
 B(p)=-3+12\int_0^1(G_p(y)-1)(y^{-5}+y^{3-8p})dy,
$$
where $G_p(y)$ is the angular mean of $[1+(8\omega_1^2-2)y^4/3+y^8]^p$ on $S^3$. Put
$$
 X=12h^4 C(h,d)+h^4[B(p)+8p/5],\qquad
 U(s)=\tfrac34\int_{-1}^1(1-Y^2)(\cosh s+Y\sinh s)^{-m}dY .
$$
For small $X$, let $s_p(X)$ be the unique critical point *near zero* of $U(s)+X e^{-ms}$ and $\Psi_p(X)=U(s_p(X))+X e^{-m s_p(X)}$. The exponential surrogate need not have a global maximum on the entire real line. Uniformly for $p$ in **every compact subinterval of $(0,1)$**, the only two global optimizing boosts are exactly axial with rapidities $\pm[L'+s_p(X)+o(k^4)]$, and
$$
 S_{\max}=\Psi_p(X)-(8p/5)h^4+o(k^4).
$$
This is additive accuracy in the moment *and the location*, even where several powers of the far-core signal exceed $k^4$. The upper cutoff $p<3/4$ from the previous uniform moment estimate is not necessary. The endpoints $p\to0,1$ are not covered by this fixed-compact statement.  There is no higher-charge phase construction.

**Centered contributions.** In the corrected core chart of XLVII and LVII use $f$ for near density and $j$ for far density, normalized by 3. Denote $M=\int j^p d\nu$, $S_0=\int(f^p+j^p)d\nu$ and $T=12h^4C(h,d)$. Then uniformly on each indicated compact $J$,
$$
 M=T+12h^4\int_0^1 y^{3-8p}(G_p(y)-1)dy+o(h^4),
 \qquad S_0=1+T+h^4 B(p)+o(h^4).
$$
For clarity the far integral before taking limits, divided by $12h^4$, is
$$
 \int_0^1 \frac{y^3\langle f_-^p\rangle\,dy}{(h^2+y^2)^{2+d}(1+h^2 y^2)^m}.
$$
The near chart of the opposite pole satisfies $|f_-^p-1|\le C(h^2+y^2)^2$ and $\langle f_-^p\rangle\to G_p(y)$ at each nonzero $y$. Thus after removing the constant its integrand is bounded by $C y^3(1+y^{-2d_+})$, $d_+=\max(0,\max_J d)<2$, which is integrable. Removing the final factor from the *constant* costs at most
$$
 C h^2\int_0^1 y^5(h^2+y^2)^{-2-d}dy=o(1)
$$
by splitting at $y=h$, uniformly since $d_+<2$: the bound is $O_J((1+L')[h^2+h^{4-2d_+}])$. The extra $y^2$ is essential; using only $O(h^2 C(h,d))$ loses the upper portion of this range. Uniformity of the near deficit is XLIX's Jensen-remainder argument, valid on every compact $p<1$. Retaining $h$, rather than replacing it by $k$, also matters. In particular $T=O_J((1+L')h^{4-2d_+})$ tends to zero at a power rate.

**Weighted far and near dipoles.** In the observation chart $Y_0=(R^2-1)/(R^2+1)$. On the far hemisphere $1-Y_0=2h^2 y^2/(1+h^2y^2)$ in its own radial variable $y$. The far integrand above has bounded $f_-^p$, so exactly the same improved integral gives $\int(1-Y_0)j^p d\nu=o_J(h^4)$. The corrected near-dipole jet of LVII gives $\int(1-Y_0)(f^p-1)d\nu=-(8p/5)h^4+o_J(h^4)$. Its proof is uniform here: $(1-Y_0)|f^p-1|/k^4$ is bounded by the integrable $C(1+R^2)$, and the pointwise differentiated power is linear in $p$ in its leading term. Hence the actual axial dipole $D_1=\int Y_0(f^p+j^p-1)d\nu$ satisfies $D_1=X+o_J(h^4)$.

**Why the scalar surrogate controls the optimizer, not just its value.** The all-gauge localization of XLIII is uniform on $J$: use its power-error bound and the uniform decay of the one-template profile on each such compact, as in XLIX. The proof in LVII then gives a unique, exactly axial maximum in each of two balls, uniformly, since $m(4-m)/5$ has a positive lower bound on $J$ and the full physical objective converges there in $C^3$ to the uniform-core profile. For the axial residual objective $S(s)$ put $E(s)=S(s)-U(s)-X e^{-ms}$. At zero
$$
 E(0)=-(8p/5)h^4+o_J(h^4),\qquad E'(0)=o_J(h^4).
$$
On a fixed small interval,
$$
 \sup |E''|=O_J(h^4(1+L')).
$$
Indeed the near error is bounded by the $L^1$ deviation $\int |f^p-1|=O(h^4(1+L'))$. The far kernel $(\cosh s+Y_0\sinh s)^{-m}$ and its first two rapidity derivatives are Lipschitz in $Y_0$ on this interval, allowing replacement of the far observation by its exact polar value $e^{-ms}$ with error $o(h^4)$. Finally $M-X=O_J(h^4)$ from the centered estimates.

Both actual and surrogate maxima have $|s|=O_J(|X|+h^4)$ by strict curvature and the derivative at zero. This is small enough that $L'|s|\to0$ uniformly. On the whole interval joining the two maxima and zero one therefore has $E'(s)=o_J(h^4)$ and $E(s)=-(8p/5)h^4+o_J(h^4)$. Uniformly negative curvature now yields the claimed additive rapidity error and optimal value. The local definitions of $s_p,\Psi_p$ are nondegenerate because $U''(0)=-m(4-m)/5$. For example $s_p'(0)=-5/(4-m)$ and $\Psi_p(X)=1+X+[5m/(2(4-m))]X^2+O_J(|X|^3)$.

**At the formerly excluded endpoint $p=3/4$.** Now $m=d=1$ and $T=3h^2-6h^4+o(h^4)$. The quadratic benefit of optimizing over the residual gauge is $15h^4/2+o(h^4)$ here, and cannot be dropped. Converting $h^2=k^2-2k^4+o(k^4)$ gives
$$
 S_{\max}=1+3k^2+[B(3/4)-9/2]k^4+o(k^4).
$$
For larger fixed $p$, the scalar optimization automatically retains every larger power of the distant core without presupposing that the optimal gain is smaller than $k^4$. At the half-power transition the same formulas apply even when $p$ moves on the inverse-logarithmic scale; no new independent moment theorem is claimed for the previously covered $p<3/4$ interval.

At $d=1$ the singular mass equals $3h^2/(1+h^2)^2$ exactly. Independent high-precision split integrals also cover the two removable logarithmic limits of the general antiderivative.

Source: [Earlier charge-two fractional-moment companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.25). The checked computations below are supporting diagnostics; exact axiality and global uniqueness use the analytic proofs.

## Conditioning of the escaping conformal optimizer

06V-LIX. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

06V-LIX. For the balanced equal-scale charge-two family use $p=1-\lambda^{2-\alpha}$, $0<\alpha<2$ fixed, $\epsilon=4(1-p)$, and $F=I_p/I_p(0)$. At each of the two maximizing boosts let $D$ be the unsigned rapidity. In radial and orthonormal *angular* coordinates the radial and four transverse second derivatives satisfy
$$
 F_{DD}=-(2+o(1))\epsilon^2D,\qquad
 F_{\theta\theta}=-(1+o(1))\epsilon\sinh^2D
 =-(1+o(1))\frac{\epsilon^2D}{2\lambda^2}.
$$
Thus a unit axis-angle displacement has curvature larger in magnitude than a unit rapidity displacement by $(1+o(1))/(4\lambda^2)$. In the intrinsic hyperbolic metric each *unit-length* transverse direction instead has curvature $-(1+o(1))\epsilon$. The mixed entries vanish in the coordinate-reflection basis. This is a Hessian at a critical point, not a quadratic error estimate on a fixed-width neighborhood, and concerns no phase-row construction.

**Moments in physical units.** In 06V-LIV the maximizing rapidity satisfies $D=s_c+o(1)$, where $c=\lambda^{-\alpha}$ and $\sinh(2s_c)=4cs_c$. Hence $e^{2D}\sim 2\epsilon D/\lambda^2$, whereas $\epsilon D\to0$. Write $T=P\cdot y$, $r^2=1-T^2$. On each hemisphere the stereographic variable $R$ obeys $r=\lambda R/(1+\lambda^2 R^2/4)$. The physical law of $R$ converges to density proportional to $R^3(1+R^2)^{-4}$. This convergence is valid also with weight $(r/\lambda)^2$: on $R\le2/\lambda$ one has $r/\lambda\in[R/2,R]$; the polynomial angular numerator of the physical density stays bounded, the remaining factors of the stereographic Jacobian are bounded, and the denominator factor $1-((q-1)^2/4)\omega_1^2$ stays bounded below. Thus for $p\ge15/16$ the normalized weighted tail is bounded by $C R^{5-8p}$ for $R\ge1$, integrable uniformly. Its limiting beta-prime second radial moment is $B(3,1)/B(2,2)=2$. In particular $\mathbb E_p r^2\sim2\lambda^2$ and these scaled moments are uniformly integrable; this is a property of the physical curvature measure.

**Radial derivative.** With $Z=\log(\cosh D+T\sinh D)$, $F=\mathbb E_p e^{-\epsilon Z}$ and $h=\sinh^2D$. Reflection in $T$ gives $\mathbb E_p Z=\tfrac12\mathbb E_p\log(1+h r^2)$. At the optimizer we may differentiate at fixed $p,\lambda$ before taking the limit:
$$
 \mathbb E_p Z_{DD}=\tfrac12 h''\mathbb E_p\frac{r^2}{1+h r^2}
 -\tfrac12(h')^2\mathbb E_p\frac{r^4}{(1+h r^2)^2}
 \sim \lambda^2 e^{2D}.
$$
Indeed $h\lambda^2\to0$, $h''=2\cosh(2D)\sim e^{2D}$ and $(h')^2=O(hh'')$. Weighted convergence above gives the first expectation asymptotic to $2\lambda^2$ and $\mathbb E_p[r^2(hr^2)/(1+hr^2)^2]=o(\lambda^2)$. Pointwise $Z_{DD}=1-Z_D^2\ge0$ and $|Z_D|\le1$, while $e^{-\epsilon Z}=1+o(1)$ uniformly. Consequently $F_{DD}=-(1+o(1))\epsilon\lambda^2 e^{2D}+O(\epsilon^2)$. This proves the radial formula; independently it follows by inserting $D=s_c+o(1)$ in the quantitative $C^2$ estimate in LIV.

**Intrinsic transverse derivative and trace check.** On the unit hyperboloid of boosts, $B=e^Z$ is restriction of a Lorentz-linear functional with null normal. On every unit geodesic $B''=B$, and $|d\log B|=1$ (the tangential projection of its null normal has squared length $B^2$). Thus in hyperbolic metric $g$,
$$
 \operatorname{Hess}F=\epsilon(1+\epsilon)\mathbb E_p[B^{-\epsilon}dZ\otimes dZ]-\epsilon Fg,\qquad
 \Delta F=\epsilon(\epsilon-4)F .
$$
The Laplacian uses trace of the Hessian; the boost space has dimension five. For any transverse unit vector $u$, $dZ(u)=(u\cdot y)/B$ at an axial point. As $B\ge e^{-D}$, its squared expectation is at most $e^{2D}\mathbb E_p r^2=o(1)$ uniformly in $u$. We have $F\to1$ and hence all four intrinsic transverse eigenvalues are $-(1+o(1))\epsilon$. The Hessian diagonalizes exactly in the four transverse reflection coordinates and the radial coordinate by reflection invariance; no equality among all finite-scale transverse eigenvalues is needed. The metric is $dD^2+\sinh^2D\,d\Omega^2$; since the point is critical there is no first-derivative coordinate term in the Hessian. This yields the raw angle formula and identifies its coordinate factor.

Source: [Earlier charge-two fractional-moment companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.25). The checked computations below are supporting diagnostics; exact axiality and global uniqueness use the analytic proofs.
