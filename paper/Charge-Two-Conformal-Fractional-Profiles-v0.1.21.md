# Charge-two instantons: conformal moment profiles, a sharp excess and the conserved-power crossover

Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research companion; not human peer reviewed.

For the balanced two-core instanton, we classify the conformal changes approaching the fixed-power optimum, compute the first positive correction for powers above one half, and recover both cores in the boundary layer at the conserved power. All statements refer to the specified charge-two curvature; no higher-charge phase realization or change to the charge-one theorem follows.

## A uniform fractional-moment profile on the entire conformal group

06V-XLIII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Building on 06V-XLII, this result specifies all sequences of gauges that attain it and quantifies their allowable displacement in conformal scale and center, modulo rotation.

Let $V=8\pi^2/3$, $0<p<1$ fixed, $s=4p$ and $\lambda^2=(q-1)(q+3)/4$. In one fixed stereographic coordinate $Z$ centered at the positive pole of the balanced charge-two family, define $H_+(Z)=kZ$ and $H_-(Z)=Z/k$, $k=\lambda/2$. For a round conformal diffeomorphism $A$, define its rapidity $d(A)=\log\sup_{S^4}|DA|$, where the norm is the conformal length factor. By the spherical rotation-dilation-rotation decomposition, $A$ is, up to isometries, a dilation by $e^{d(A)}$. In particular $d(A^{-1})=d(A)$ and $d(AB)\le d(A)+d(B)$. For a gauge $\phi$ put
$$
 D_\lambda(\phi)=\min_{\sigma=\pm}d(H_\sigma^{-1}\phi),\qquad
 U_p(d)=\frac34\int_{-1}^1\frac{1-t^2}{(\cosh d+t\sinh d)^{4p}}dt .
$$
Uniformly in every round conformal $\phi$,
$$
 \left|\frac{\int |\phi^*F_\lambda|^{2p}dv}{V3^p}-U_p(D_\lambda(\phi))\right|
 \le C_p\lambda^{2p}+U_p(\log(2/\lambda)).
$$
$U_p$ is strictly decreasing from 1 to 0. Therefore a sequence asymptotically maximizes the fractional moment **if and only if** $D_\lambda(\phi)\to0$. Zooming to a core but retaining a nonzero residual conformal displacement incurs a definite loss; every intermediate limiting fraction in $(0,1)$ is attainable. This classifies the conformal parameter, not merely the weak energy measure, and does not assert a finite-scale optimizer.

**Total-variation approximation before choosing any gauge.** Let $e_\lambda^\pm$ be the restriction of the balanced energy measure to its respective hemisphere (equator of zero mass). Then
$$
 \left\|H_\pm^* e_\lambda^\pm-3\,dv\right\|_{1}\le C\lambda^2
$$
in the total variation norm of measures (the $L^1$ norm for densities, not half of it). For the plus sign, use the exact density of 06V-XLII with $R=|Z|$, $a=k^2R^2$ and $\delta=(q-1)^2u^2/4$. On the retained region $a\le1$, its ratio to 3 after the zoom is exactly
$$
 \frac{(q+1)^2}{4}\,m_q\,
 \frac{(1+a)^4(1+R^2)^4}{[(1+a)^2+(1-\delta)R^2]^4}.
$$
Here $|m_q-1|\le C r^2\le C\lambda^2R^2$ by smoothness and normalization on the pole, $\delta=O(\lambda^4)$, and $(q+1)^2/4=1+O(\lambda^2)$. The last ratio differs from 1 by $O(a+\lambda^4)$ uniformly on $a\le1$: the denominator relative to $(1+R^2)^4$ is bounded away from zero and differs by $O(a+\lambda^4)$. Integrate the resulting $O(\lambda^2(1+R^2))$ error; the second stereographic moment of round four-volume is finite. The discarded region $R>1/k$ has round volume $O(k^4)$. Reflection is conjugation by an isometry interchanging poles, and relates $H_+$ to $H_-$, giving the other estimate. Pullback preserves the $L^1$ norm, so $E_\lambda dv$ differs by $O(\lambda^2)$ from the sum of the two measures $(H_\sigma^{-1})^*(3\,dv)$, in every gauge at once.

**Passage to the profile.** For nonnegative densities, $|x^p-y^p|\le|x-y|^p$; integrate using concavity to bound the moment error by $C_p\lambda^{2p}$. In a rotated frame the Jacobian of $H_\sigma^{-1}\phi$ is $(\cosh d+t\sinh d)^{-4}$, with $t$ the round axial coordinate of density $3(1-t^2)/4$. Thus each individual template has normalized moment $U_p(d)$. Pointwise the $p$th power of a sum lies between either summand's $p$th power and the sum of both $p$th powers. The larger of the two rapidities is at least $\log(2/\lambda)$, because $d(H_+^{-1}H_-)=2\log(2/\lambda)$ and $d$ is subadditive. Monotonicity below now gives the uniform claim. To attain any fixed $U_p(d_0)$ take $\phi=H_+A$ with $d(A)=d_0$ fixed; the other distance diverges.

**The profile and the drift scale.** Direct differentiation of the integral gives
$$
 U_p''+4\coth(d)U_p'+s(4-s)U_p=0,\qquad U_p(0)=1,\quad U_p'(0)=0 .
$$
Indeed with $B=\cosh d+t\sinh d$, applying the differential operator to $(1-t^2)B^{-s}$ equals $(s/\sinh d)\partial_t[(1-t^2)^2 B^{-s-1}]$. The boundary term vanishes. After multiplying by $\sinh^4 d$, positivity of $U_p$ gives strict negativity of $U_p'(d)$ for $d>0$. In particular
$$
 U_p(d)=1-\frac{s(4-s)}{10}d^2+O_p(d^4).
$$
If the observed normalized moment is at least $1-\epsilon$, the nearest residual rapidity is therefore $O_p((\epsilon+\lambda^{2p}+U_p(\log(2/\lambda)))^{1/2})$ whenever the quantity in parentheses tends to zero. This is a stability estimate, not a sharp finite-scale displacement rate.

The exact symmetry $U_p=U_{1-p}$ follows by change of variables through the dilation and equality of the inverse and forward rapidities. Write $m=\min(s,4-s)$. As $d\to\infty$ the profile is asymptotic to $6 e^{-md}/[(2-m)(3-m)]$ for $m<2$, by dominated convergence with $(1+t)^{-m}(1-t^2)$. At $s=2$ it is asymptotic to $12d e^{-2d}$: putting $x=1+t$ yields the integrand $3e^{-2d}x(2-x)/[x+(2-x)e^{-2d}]^2$, whose integral on $[0,2]$ is $3e^{-2d}(4d+O(1))$ by splitting at $e^{-2d}$ and 1. These formulas give an explicit uniform error order in the profile theorem. All claims are for the specified equal-scale family, physical energy normalization and fixed $p$.

Source: [balanced charge-two family, exact density, stereographic core scale and limiting fixed-power optimum](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.20).


## The first positive excess above the limiting conformal supremum

06V-XLIV. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Using the all-gauge fractional-moment profile in 06V-XLIII, we obtain a sharp finite-scale asymptotic. For every fixed $1/2<p<1$, put $m=4(1-p)\in(0,2)$ and $k=\lambda/2$ as in 06V-XLII. The normalized optimum of the balanced charge-two family has the expansion
$$
 \sup_{\phi}\frac{\int|\phi^*F_\lambda|^{2p}dv}{V3^p}
 =1+\frac{6}{(2-m)(3-m)} k^{2m}+o_p(k^{2m}).
$$
The positive first correction is the remaining fractional energy of the distant core. This is not a correction to total Yang–Mills energy and is not uniform at either endpoint in $p$. There is also a finite-scale localization bound for maximizers.

**A more accurate pair of templates.** Replace the two canonical stereographic dilations $k,1/k$ by $k'=k e^{-\lambda^2/4}$ and $1/k'$. Set $L'=\log(1/k')$, and $J_\sigma$ equal to the Jacobian densities of their inverses, each with mean one. The $L^1$ difference between $E_\lambda$ and $3(J_++J_-)$, relative to unit round volume, is
$$
 O(\lambda^4(1+\log(1/\lambda))).
$$
Here and after any gauge change the same total-variation bound holds. To see the gain, zoom the positive hemisphere with the original $k$. Let $R=|Z|$, $a=k^2R^2\le1$, and $t=(1-R^2)/(1+R^2)$. The normalized density on that hemisphere has the uniform expansion
$$
 \frac{H_+^*e_\lambda^+}{3\,dv}
 = 1+\lambda^2 t+O\big(\lambda^4(1+R^2)^2\big).
$$
For detail, the exact formula is the product in the preceding all-gauge profile proof. Its four factors expand as follows: $(q+1)^2/4=1+\lambda^2+O(\lambda^4)$; $m_q=1-\lambda^2 R^2+O(\lambda^4(1+R^2)^2)$ since $m_1=1-r^2+O(r^4)$ and $m_q-m_1=O(\lambda^2r^2)$; $(1+a)^4=1+\lambda^2R^2+O(a^2)$; finally the denominator correction is $1-2\lambda^2R^2/(1+R^2)+O(\lambda^4(1+R^2)^2)$. All bounded-denominator Taylor estimates hold uniformly for $0\le a\le1$. The order-$\lambda^2$ term is a pure dilation mode: the normalized Jacobian of $Z\mapsto e^{\lambda^2/4}Z$ is $1+\lambda^2 t+O(\lambda^4)$ uniformly on the sphere. The integral of $(1+R^2)^2$ grows only logarithmically up to $R=1/k$ against round volume; the other hemisphere in the zoom chart has volume $O(k^4)$. This proves the improved estimate after pullback by the corrected zoom. The negative hemisphere follows by reflection.

**Optimize without dropping the distant core.** By the first profile theorem, any asymptotically maximizing gauge has nearest corrected relative rapidity $d\to0$ (the correction itself has rapidity $\lambda^2/4$). The nearer template then has a normalized density at least $e^{-4d}$ everywhere, bounded away from zero. If $x\ge0$, $y\ge c>0$ and $0<p<1$, then $|x^p-y^p|\le c^{p-1}|x-y|$; this follows directly on $x\le y$ from $1-(x/y)^p\le1-x/y$, and by the derivative bound on $x\ge y$. Hence for these gauges replacing the density by the sum of templates costs only $O_p(\lambda^4(1+\log(1/\lambda)))$ in normalized moment, not a fractional power of this error. The farther rapidity differs from $2L'$ by at most $d$. Subadditivity of the $p$th power gives the upper bound $U_p(d)+U_p(2L'-d)$ plus that error.

At a centered corrected zoom, the two normalized templates are $1$ and $j=(\cosh D+t\sinh D)^{-4}$, $D=2L'$. Their interaction in the moment satisfies
$$
 0\le 1+\langle j^p\rangle-\langle(1+j)^p\rangle
 \le \langle\min(1,j^p)\rangle=O_p(e^{-2D}),
$$
where brackets denote normalized round integration. Indeed write $x=1+t$, with density $3x(2-x)/4$. On $0<x<e^{-D}$ bound by 1. On the rest use $j^p\le (2e^{-D}/x)^{4p}$ and integrate $C_pe^{-4pD}\int_{e^{-D}}^2 x^{1-4p}dx=O_p(e^{-2D})$, since $4p>2$. Thus the centered corrected zoom has moment $1+U_p(2L')+O_p(\lambda^4(1+\log(1/\lambda)))$. For any asymptotically maximizing sequence $d\to0$, $U_p(2L'-d)=(1+o(1))U_p(2L')$: the absolute logarithmic derivative of $U_p$ is at most $4p$ by the spherical integral. Apply the upper estimate specifically to a maximizing sequence at each scale (or errors $o(k^{2m})$). Finally $U_p(2L')\sim 6(k')^{2m}/[(2-m)(3-m)]$ by the one-template tail profile, and the $O(\lambda^4\log(1/\lambda))$ error is $o(k^{2m})$. This proves the expansion.

At each positive scale there is an optimizer: modulo compact rotations the radial parameter is proper, and for the fixed bounded smooth density the moment is at most $\|E_\lambda\|_\infty^p V U_p(d(\phi))$, tending to zero at infinity. For any optimizer compare the centered lower bound with the two-template upper bound. Using $1-U_p(d)\ge c_p d^2$ near zero and $U_p(2L'-d)-U_p(2L')\le C_p d\,U_p(2L')$, obtain
$$
 d=O_p\big(k^{2m}+\lambda^2\sqrt{1+\log(1/\lambda)}\big).
$$
This is distance to the nearer **corrected** zoom modulo isometries. It is an upper bound rather than an asserted sharp displacement coefficient. The argument leaves the critical and subcritical first corrections unresolved.

Source: [balanced charge-two family, exact density, stereographic core scale and limiting fixed-power optimum](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.20).


## The logarithmic boundary layer at the conformally invariant power

06V-XLV. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Fix the balanced, equal-scale charge-two family on the unit round four-sphere. Its energy density is $E_\lambda=|F_\lambda|^2$, with total mass $16\pi^2$, and $V=8\pi^2/3$. Take $L=\log(1/\lambda)$ and $p=1-\tau/L$. Uniformly for $0\le\tau\le T$ for each fixed finite $T$, as $\lambda\to0$,
$$
 \sup_{\phi\in\mathrm{Conf}(S^4)}\int |\phi^*F_\lambda|^{2p}dv
     =8\pi^2(1+e^{-8\tau})+o_T(1).
$$
In the balanced representative the limit profile is instead $16\pi^2e^{-4\tau}$. The profiles agree at $\tau=0$ by exact energy conservation. The limiting advantage of zooming in on one core at $\tau>0$ is $8\pi^2(1-e^{-4\tau})^2$. These are limiting statements, not finite-scale optimizing parameters or a claim of uniformity for unbounded $\tau$.

### The opposite-cap inequality

For opposite round caps of common radius $0<\rho<1/4$, let $v_\pm$ be their relative volumes after pullback by an arbitrary round conformal map. Uniformly in both the map and $\rho$,
$$
 v_+v_-\le C\rho^8.
$$
Write the dipole defining the inverse conformal length as $(a+b\cdot y)^{-1}$, $a^2-|b|^2=1$, $a\ge1$. With $P$ a pole, set $u=|b\cdot P|$. The inverse-image caps have angular radii $h_\pm$ (up to exchange) given by
$$
 \cot h_\pm=\frac{a\cos\rho\pm u}{\sin\rho}.
$$
Indeed represent the source sphere by future null rays $(1,y)$ in Minkowski space. The affine cap inequality $P\cdot y\ge\cos\rho$ has spacelike normal $(\cos\rho,P)$ of squared norm $\sin^2\rho$. Its transformed time component is $a\cos\rho\pm u$, and the spatial norm is the square root of this component squared plus $\sin^2\rho$. The sign of the numerator retains caps larger than hemispheres.

If $a\cos\rho-u\ge 1/(4a)$, both numerators are positive and their product is at least $\cos\rho/4$. The relative volume of a cap with positive cotangent $z$ is at most $Cz^{-4}$ by the spherical volume integral. Multiplication proves the bound. Otherwise $a-u\ge 1/(2a)$ implies $a(1-\cos\rho)>1/(4a)$ and hence $a\gtrsim1/\rho$. The larger numerator is at least $a\cos\rho$, so this cap alone has volume fraction $O(\rho^8)$ and the other fraction is at most one. This also covers nearly complete-sphere images.

### Uniform upper bound

Fix $R$ and take $\rho=R\lambda$. Reflection and the total mass give each cap energy at most $M=8\pi^2$. The exterior energy has limsup tending to zero as $R\to\infty$ by the two-core concentration of the exact balanced density. Pullback preserves these masses. By concavity, a piece of energy $m$ and volume $vV$ contributes at most $m^p(vV)^{1-p}$. With $\eta=\tau/L$, the inequality $x+y\le1+xy$ for $x,y\in[0,1]$ yields
$$
 v_+^\eta+v_-^\eta\le1+(C R^8\lambda^8)^\eta=1+e^{-8\tau}+o_{R,T}(1).
$$
The prefactor $M^p V^{1-p}$ tends uniformly to $M$. The exterior moment is bounded by its energy to power $p$ times $V^{1-p}$, uniformly negligible in the iterated limit since eventually $p\ge1/2$. At $\eta=0$ use total mass directly.

### Sharpness: two different density scales in one gauge

Use the stereographic coordinate $y$ centered at the first pole, and the corrected coordinate normalization $y=kZ$ with $k=\lambda/2$. In the opposite pole's chart use inversion $w=y/|y|^2$. For fixed $0<c<C$, restrict each core to the annulus $c\le |y|/k\le C$ or $c\le|w|/k\le C$. Each has balanced density between positive multiples of $\lambda^{-4}$ by the exact core formula; their energies approach $M$ each after $c\downarrow0,C\uparrow\infty$. In the first annulus the length factor $k(1+|Z|^2)/(1+|y|^2)$ is comparable to $\lambda$. In the second, $|y|\asymp\lambda^{-1}$ and $|Z|\asymp\lambda^{-2}$, so this factor is comparable to $\lambda^{-1}$. The pulled-back energy densities are thus of order $1$ and $\lambda^{-8}$, respectively. With $E^p\,dv=E^{-\eta}(E\,dv)$, their weights converge uniformly to $1$ and $e^{-8\tau}$. Exhaust the annuli and use nonnegativity for the lower bound. In balanced coordinates both weights converge uniformly to $e^{-4\tau}$, and concavity controls the complementary contribution as above. No charge-two phase realization is implied.

Source: [balanced charge-two family, exact density, stereographic core scale and limiting fixed-power optimum](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.20).
