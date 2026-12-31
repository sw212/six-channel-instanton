# Charge-two curvature: merger angles and the conformal fractional-moment supremum

Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research companion; not human peer reviewed.

For the balanced charge-two instanton family, we locate all possible merged curvature peaks and separately determine the limiting conformal maximum of every fixed fractional moment. The variable in the first result is peak position, not boost direction. The second result concerns a conformal optimization, not a charge-two phase realization. Neither changes the charge-one six-channel theorem.

## Exact angular aperture of the charge-two merger locus

06V-XLI. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Continue the balanced charge-two family in 06V-XXXIX. A question left by the pointwise mixed-boost test is whether there may be disconnected islands of allowed merger orientations. There are none. The aperture here refers to the *position of the merged peak* on the symmetry meridian, not the polar angle of the boost velocity.

Let $q\in(\sqrt6,3)$ and let $n=(\cos\phi,\sin\phi)$, $0\le\phi\le\pi/2$, in latitude and aligned-imaginary coordinates. At zero real component of the velocity a finite boost realizes a merger at $n$ **if and only if** $0\le\phi<\phi_*(q)$. The endpoint is excluded. The squared tangent $x_* = \tan^2\phi_*$ is the unique positive root of the following quintic, whose coefficients in increasing order are
$$
\begin{aligned}
 c_0&=9216q^5(q^2-6),\\
 c_1&=1280q^4(18q^3-9q^2-108q-53),\\
 c_2&=64q^3(261q^4-360q^3-2218q^2-2120q-571),\\
 c_3&=-48q^2(q+1)^2(3q^4-48q^3+462q^2+680q+231),\\
 c_4&=-16q(q+1)^4(9q^3+28q^2+221q+118),\\
 c_5&=-4(q+1)^6(q^2+14q+37).
\end{aligned}
$$
In particular $\phi_*$ grows from zero on the square-root scale
$$
 \phi_*(q)=\sqrt{432/535}\,(q-\sqrt6)^{1/2}+O((q-\sqrt6)^{3/2}).
$$
The aperture is strictly increasing and real analytic throughout the interval. As $q$ rises to $3$ its squared tangent approaches a limit strictly between $0.4191$ and $0.4192$.

**Proof.** In the disk of latitude and aligned-imaginary coordinates $y=(w,z)$, set $X=1-w^2-z^2$, $Y=w^2$ and $G=D/M^{1/4}$. The earlier convex reduction (06V-XXXIX) characterizes finite-boost attainability by the unique maximizer of $(1+b\cdot y)/G(y)$. For $g=\nabla\log G(n)$ let $h=n\cdot g$, and $h_\perp=\partial_\phi\log G(n)$. The finite-boost condition $h+|g|<1$ is equivalent to $F=1-2h-h_\perp^2>0$: the latter implies $h<1/2$, so squaring costs nothing. Put $t=\sin^2\phi$ and use the radius-squared variable $S$ in $X=1-S$, $Y=S(1-t)$. Write $d=D|_{S=1}$, $m=M|_{S=1}$, where
$$
 D=(q+1)^2-(q-1)^2Y-4X.
$$

$$
 M=(q-1)^2Y^2+(-2q^2+16q-22)XY+(10q^2-2)Y+4X^2+(2q^2+16q+22)X+(q+1)^2 .
$$
The radial derivative is $h=2D_S/d-M_S/(2m)$ at $S=1$, and $h_\perp=2\sqrt{t(1-t)}\,[d'/d-m'/(4m)]$. Thus
$$
 4d^2m^2 F=4d^2m^2-4dm(4mD_S-dM_S)-t(1-t)(4md'-dm')^2 .
$$
All denominators have fixed positive sign. Substitute $t=x/(1+x)$ and multiply by $(1+x)^5$: direct expansion gives exactly the displayed quintic. The sign of $c_1$ is immaterial. We have $c_0>0$ and $c_2,c_3,c_4,c_5<0$: for $c_2$ use $261q^2-360q-2218<0$ for $2\le q\le3$; for $c_3$ observe $462q^2-48q^3>0$. There is one sign change, and by continuity and Descartes' rule there is precisely one positive root including multiplicity. Consequently the root is simple and the function is positive exactly below it. At $\phi=\pi/2$ the negative leading coefficient rules out attainability. At $q=\sqrt6$ the simple root at zero satisfies $x_*'(\sqrt6)=-c_0'/c_1=432/535$; analytic continuation by the implicit function theorem and $\arctan\sqrt{x}=\sqrt{x}+O(x^{3/2})$ give the aperture law. Equality would require light-speed boost, which is not allowed. For $q\le\sqrt6$ the merger locus is empty by 06V-XXXIX; the exactly degenerate $q=3$ family is not part of this classification.

**Strict monotonicity and the limiting cap.** Normalize every polynomial coefficient by $q^7$. All six normalized coefficients have strictly positive derivative on $\sqrt6<q<3$. For $c_0,c_1,c_2$ this is immediate from their expansions in $1/q$. After removing positive factors, the derivatives of $c_3/q^7,c_4/q^7,c_5/q^7$ have respectively the signs of
$$
\begin{aligned}
 &-3q^5+3q^4+366q^3+2746q^2+3413q+1155,\\
 &-3q^4+9q^3+111q^2+447q+236,\\
 &-q^2+12q+37 .
\end{aligned}
$$
Each is positive since $0<q\le3$. The normalized polynomial thus increases at **every** $x\ge0$ as $q$ increases. Its derivative in $x$ at the unique positive root is strictly negative, since that root is simple and its sign changes from positive to negative. Implicit differentiation proves strict increase of the root and hence of the angle. At $q=3$ the limiting root is the unique positive zero of
$$
1408x^5+15312x^4+36288x^3+26109x^2-2835x-6561.
$$
Substitution of $4191/10000$ and $4192/10000$ brackets this zero. This is a one-sided limit of merger positions for $q<3$, not a classification of the degenerate $q=3$ orbit.

Source: [charge-two critical moments and general conformal boosts, including the exact density and mixed-boost criterion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.19).


## A single-core zoom maximizes the limiting fractional curvature moment

06V-XLII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Fix the equal-scale, charge-two family on the unit round four-sphere, in the balanced chart with antipodal centers. Write $E_\lambda=|F_\lambda|^2$ in the normalization $\int E_\lambda\,dv=16\pi^2$; $V=8\pi^2/3$ is the round volume. The dimensionless scale $\lambda^2=(q-1)(q+3)/4$ tends to zero.

**Theorem.** For every fixed $0<p<1$,
$$
 \lim_{\lambda\to0}\sup_{\phi\in\mathrm{Conf}(S^4)}
 \int_{S^4}|\phi^*F_\lambda|^{2p}dv=V\,3^p .
$$
The balanced moment tends to zero. The sharp limit lies strictly below $V\,6^p$, the Jensen bound for total charge two. Along any sequence attaining this limiting supremum, every subsequential weak limit of the pulled-back energy measures has the form $3\,dv+8\pi^2\delta_y$, with $y$ a point of the sphere. The assertion concerns the curvature density, not full connection convergence or a formula for a maximizing map at finite scale. The limit is for fixed $p$, not uniform up to $p=1$.

### The core scale and its normalization

In balanced coordinates $r=\sin\theta$, with $\theta$ the round distance to the positive center and $u$ a coordinate of the angular $S^3$, write $X=1-r^2$, $Y=r^2u^2$. From the exact round density in the preceding companion,
$$
 E_\lambda=12(q+1)^2\lambda^4\frac{m_q(X,Y)}{(\lambda^2+r^2-(q-1)^2Y/4)^4},
 \qquad m_q=\frac{M(X,Y)}{3(q+3)^2},
$$
where $M$ is the balanced density polynomial
$$
 M=(q-1)^2Y^2+(-2q^2+16q-22)XY+(10q^2-2)Y+4X^2+(2q^2+16q+22)X+(q+1)^2 .
$$
 In particular $m_q(1,0)=1$ and $q\to1$. Reflection across the equator interchanges the two halves of the energy. In stereographic coordinates measured from the positive center, set $y=(\lambda/2)Z$. Writing $R=|Z|$, the target radius is $r=\lambda R/(1+\lambda^2 R^2/4)$. The round metric is $(2/(1+|y|^2))^2dy^2$, so the density of the pulled-back energy per unit source round volume is
$$
 E_\lambda(y)\left[\frac{(\lambda/2)(1+R^2)}{1+\lambda^2R^2/4}\right]^4 .
$$
This converges uniformly on every compact $Z$ set to $48/16=3$: the $(1+R^2)^4$ cancels the denominator in the unit-scale BPST profile. Fatou's lemma therefore gives the required lower bound. It also identifies each core's limiting mass: any fixed $|Z|\le R$ contributes its limiting round volume times 3 and $3V=8\pi^2$ as $R\to\infty$. Each target hemisphere has exactly this mass at all scales. Consequently the energy outside the two caps of round radius $R\lambda$ tends to zero in the iterated limit $\lambda\to0$, $R\to\infty$; the difference between stereographic and round radii for fixed $R$ is $o(\lambda)$.

### A cap uniform over all conformal maps

Write the inverse conformal length factor on the target sphere as $(a+b\cdot y)^{-1}$ with $a^2-|b|^2=1$, $a>0$. This is the spherical dilation formula after round rotations. For one of the two centers $P$ we have $b\cdot P\ge0$. Throughout its cap of radius $h<1/2$, $a+b\cdot y\ge a-|b|h\ge a(1-h)$. The cap preimage therefore has volume $O(h^4)$ and diameter $O(h)$ uniformly over all maps: for the latter bound use radial paths from the center. Energy measures in dimension four are transported exactly under these maps. For any nonnegative density $e$ on a measurable set $U$,
$$
 \int_U e^p\,dv\le |U|^{1-p}\left(\int_U e\,dv\right)^p .
$$
Choose $h=R\lambda$, $R$ fixed. The shrinking preimage has vanishing $p$-moment by this bound and finite total energy. The other cap contributes at most $V^{1-p}(8\pi^2)^p$ because it lies in a single target hemisphere. The complement of both preimages contributes at most $V^{1-p}$ times its energy to the power $p$; the iterated cap limit just established makes this zero. This proves the uniform upper bound. With the identity map both cap volumes vanish, giving the balanced limit.

### What equality forces

Take $R=R(\lambda)\to\infty$ slowly enough that $h=R\lambda\to0$ and the energy of each cap tends to $8\pi^2$. The complement has vanishing mass. If the $p$-moment approaches $V3^p$, extend the density on the other cap preimage by zero to obtain $f_\lambda$. Its mass tends to $3V$ and its $p$-moment to $V3^p$. Integrate the nonnegative tangent-line deficit
$$
 D_p(x)=p3^{p-1}x+(1-p)3^p-x^p.
$$
The integral tends to zero. This forces $\|f_\lambda-3\|_1\to0$: the deficit grows linearly at infinity and is strictly positive away from 3 on any bounded closed set. Splitting into a small neighborhood of 3, a bounded set away from 3, and the large tail proves the assertion. The remaining cap carries mass tending to $8\pi^2$ on sets of vanishing diameter, hence gives a single atom after any subsequence on which its center converges. This proves the weak-limit classification.

At fixed scale the infimum of the same fractional moment under conformal maps is zero and is not attained: push the smooth positive energy measure towards one point by dilations. Off any fixed small cap the energy tends to zero, while inside the cap its $p$-moment is bounded by the cap volume to the power $1-p$ times the total energy to the power $p$. This uses concentration of the measure, not small total energy. There is no change to either topological charge or the charge-one six-channel construction.

Source: [charge-two critical moments and general conformal boosts, including the exact density and mixed-boost criterion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.19).
