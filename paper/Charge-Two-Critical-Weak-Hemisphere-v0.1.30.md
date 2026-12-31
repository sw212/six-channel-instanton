# Critical boost: the weaker charge-two curvature peak can move to the equator

## 06V-LXX. Limiting envelope and exact axial crossing

Consider the balanced charge-two density of the v0.1.29 companion in the convention that the observed density pulled back to balanced coordinates is \(E B^4\). The weak hemisphere here means the **closed image of the original negative hemisphere**, not the entire sphere. Write \(T=-t\), \(t=\sqrt{1-|z|^2}\), \(r=|z|\), \(w=z\cdot e\), \(e\) the distinguished transverse axis. The boost direction is \((\cos\theta,\sin\theta\,u)\) with \(|u|=1\). Set \(q=2\sqrt{1+\lambda^2}-1,\ \beta=\lambda^2e^{2D}\); \(J\) denotes the balanced polar height. The exact physical objective, in fourth-root units relative to \(Je^{-4D}\), is
\[
 F(z)=m_q^{1/4}\,
 \frac{\lambda^2+\tfrac12(\beta-\lambda^2)(1-t\cos\theta+\sin\theta\, u\cdot z)}
 {\lambda^2+r^2-(q-1)^2w^2/4},\qquad m_q=\frac{M_q(t^2,w^2)}{3(q+3)^2},
\]
where the released polynomial is
\[
 M_q(X,Y)=(q-1)^2Y^2+(-2q^2+16q-22)XY+(10q^2-2)Y
 +4X^2+(2q^2+16q+22)X+(q+1)^2.
\]
In particular \(m_q=1\) at either pole and \(m_1=t^2+r^4/12+w^2r^2/6\). Take \(\lambda\downarrow0,\ \beta\to4b\), \(0<b<\infty\), \(\theta/\lambda\to a\ge0\), fixing \(u\) (rotating \(u\) along a convergent subsequence gives the corresponding localization).

**Theorem.** The weak maximum in these units tends to \(\max(H,\sqrt2 b)\), where \(H\) is the top eigenvalue of the real symmetric matrix
\[
 \begin{pmatrix} b&ba\\ba&1+ba^2\end{pmatrix}.
\]
If \(H>\sqrt2 b\), every maximizer has \(z/\lambda\to ba\,u/(H-b)\). If \(H<\sqrt2 b\), its distance to \(\{e,-e\}\) tends to zero. At a tie these are the only two possible types of subsequential localization. For \(a^2<\sqrt2-1\), the equator wins when \(b>1/[\sqrt2-(2+\sqrt2)a^2]\) and the core wins below this value. For \(a^2\ge\sqrt2-1\) the core always wins at finite \(b\).

**Proof.** On each bounded \(v=z/\lambda\) ball the objective converges in two derivatives to \((1+b|v+a u|^2)/(1+|v|^2)\). Homogenization gives the stated matrix block and eigenvalue \(b\) on directions perpendicular to \(u\). Whenever this branch wins or ties, \(H\ge\sqrt2 b>b\); its unique maximum is the stated point, with strictly negative Hessian \(2(b-H)I/(1+|v|^2)\). On any intermediate sequence \(r\to0,\ r/\lambda\to\infty\), the angular numerator divided by \(r^2\) tends to \(1/2\), while \(m_q\to1\) and the normalized denominator tends to one; the objective tends to \(b\). On each fixed outer region \(r\ge\epsilon>0\) the limiting objective is \(2b m_1^{1/4}/(1+t)\). At fixed \(t\), \(w^2\le r^2\) gives \(m_1\le(1+t^2)^2/4\), so the value is at most \(\sqrt2 b\,\sqrt{1+t^2}/(1+t)\). Equality with \(\sqrt2 b\) requires \(t=0,\ |w|=1\). The pole-scale test point and either equatorial endpoint give the two matching lower bounds; subsequential compactness and the three exhaustive scales give the upper bound. The secular polynomial evaluated at \(h=\sqrt2 b\) is \((h-b)(h-1)-bh a^2\); since \(h>b\) is above the smaller eigenvalue, its sign gives the threshold.

For \(\theta=0\) and \(\beta\) in a fixed sufficiently small neighborhood of the axial crossing \(2\sqrt2\), all maximizers lie at the weak pole or at the two old equatorial poles for all small \(\lambda\). To see this uniformly, first use the trichotomy for any subsequential limit of \(\beta\) in a compact neighborhood of that crossing, where \(b<1\). The inner stationary point is the exact pole by reflection and has strictly negative Hessian in scaled coordinates. Near each equatorial pole use \(t\) and transverse angular coordinates on the latitude sphere; the limiting derivative in \(t\) is strictly negative, and the equatorial angular Hessian is negative definite. Both strict inequalities persist smoothly. At \(t=0\) the strictly increasing dependence of the axial density on \(w^2\) makes \(\pm e\) the exact competitors. The normalized fourth-root values are 1 at the pole and
\[
 F(e)=\frac{\beta+\lambda^2}{\sqrt{2q(q+3)}}
\]
at the equator, since \(M_q(0,1)=12q^2\) and \(\lambda^2+1-(q-1)^2/4=q\). The exact crossing is therefore \(\beta=\sqrt{2q(q+3)}-\lambda^2\). This argument identifies true maxima and not merely equal trial values.

## 06V-LXXI. Selection on the critical curve

Now impose the exact scalings \(\beta=4b,\ \theta=a\lambda,\ 0<a^2<\sqrt2-1,\ b=[\sqrt2-(2+\sqrt2)a^2]^{-1}\); the limiting heights tie at \(H=\sqrt2 b\). Let \(\eta=u\cdot e\). If \(\eta\ne0\) is fixed, the equator wins for small \(\lambda\): either pole has a negative-definite tangential Hessian and remains a local maximizer after a smooth tangential shift, with \(t=0\) by its strict inward derivative. Its first-order correction is \(\pm H a\eta\lambda\). The core height has no linear correction: in \(v=z/\lambda\) the entire objective is smooth in \(s=\lambda^2\). Since its unique optimizer has negative-definite Hessian, the optimized height is smooth in \(s\) as well. The scale trichotomy excludes any other competitors.

If \(\eta=0\), put \(k=1+\sqrt2,\ x_0=ka,\ y_0=3a\). The equator-minus-core height to order \(s\) is \(\Delta_2s\) in normalized fourth-root units, with the following explicit coefficients. By transverse reflection and local uniqueness the core has \(v=xu\). For \(d=x^2\), define
\[
 A=(d+a^2)/2+ax,\; B=d^2/8-da^2/4-a^4/24-a^3x/6,\quad
 C=d^3/16-a^2d^2/16+a^4d/48+a^6/720+a^5x/120 .
\]
Write \(n=1+2bA,\ n_1=2bB-A/2,\ n_2=2bC-B/2,\ m=-d/4\).
The constrained core objective has series \(C_0+s C_1+s^2 C_2+O(s^3)\), where
\[
 C_0=\frac n{1+d},\quad C_1=\frac{n_1+mn}{1+d},\quad
 C_2=\frac{n_2+mn_1+(d/48-7d^2/96)n}{1+d}.
\]
These follow by expanding the exact cosine and square root through order \(s^3\) in the boost numerator, and the quarter power of \(m_q\) through \(s^2\); no anisotropy is discarded because \(w=0\) on this unique perpendicular inner branch. In particular \(C_0''(x_0)=2(b-H)/(1+x_0^2)<0\). The optimized coefficients are \(C_1(x_0)\) and \([C_2-(C_1')^2/(2C_0'')](x_0)\).

On the equator the perpendicular reflection fixes the optimizer in the \(e,u\) plane. Parameterize the old pole neighborhood by \(z\cdot u=\lambda y\), \((z\cdot e)^2=1-sy^2\). Its two local maxima are equal by reflection, and \(y\) is bounded because the unscaled optimizer moves smoothly by \(O(\lambda)\). In this chart the objective is \(H+sL_1+s^2L_2+O(s^3)\) on bounded \(y\) sets, with
\[
 L_1/H=(4b)^{-1}-5/8+ay-y^2/6,
\]
\[
 L_2/H=79/128+y^2/48-y^4/24-a^3y/6-ay/(4b)
       +(-5/8-y^2/6)((4b)^{-1}+ay).
\]
For example the polar prefactor \(\sqrt{2q/(q+3)}/q\), divided by its value at \(q=1\), is \(1-5s/8+79s^2/128+O(s^3)\), and the angular numerator ratio contributes \(1-sy^2/6+s^2(-y^2/12-y^4/24)+O(s^3)\). The maximum of \(L_1\) is at \(y_0=3a\), and the optimized series uses \(L_1(y_0),L_2(y_0)\); its \(O(s)\) change of \(y_0\) first affects the height at order \(s^3\).

Now \(\Delta_2=L_1(y_0)-C_1(x_0)\). Its sign on the admissible range is the sign of
\[
 p(a^2)=142a^4+(489-165\sqrt2)a^2-279+183\sqrt2.
\]
This can be checked by rationalizing the preceding expressions; the accompanying exact algebraic verification checks the identity up to an explicitly positive factor. The quadratic in \(a^2\) is strictly increasing there and changes sign once. At the unique zero \(a_0\simeq0.2753468656\), use the next coefficient
\[
 \Delta_4=L_2(y_0)-C_2(x_0)+(C_1'(x_0))^2/(2 C_0''(x_0)).
\]
Exact real-algebraic comparison in the verification script puts \(-0.029<\Delta_4<-0.028\). Thus the polar core wins at the exact perpendicular double tie by order \(\lambda^4\); dropping the core optimizer correction is not permissible. Below \(a_0\) the core wins to order \(\lambda^2\), and above \(a_0\) the equator wins to that order. None of these statements selects finite-scale winners from leading scalings \(\beta\to4b,\ \theta/\lambda\to a\) alone.

**Source.** The exact balanced density and boost in [v0.1.29](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.29) are the inputs. These are statements about the weaker hemisphere of the given charge-two family, not the global curvature peak, a phase realization, an arbitrary instanton, or a revision of the charge-one theorem. The verification uses exact algebra and finite numerical diagnostics separately. AI-assisted research draft; not human peer reviewed.
