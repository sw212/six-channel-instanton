# Phase-only five-column minimax attainment and nonattainment

Stefan Welsh · 30 December 2026 · AI-assisted research companion, human review pending. The original charge-one existence proof remains unchanged.

# 06V-XXII. Charge insertion with slack and phase-only nonattainment at equality

For a continuous matrix field write $\sigma_1\ge\dots\ge\sigma_5\ge0$ for the square roots of the eigenvalues of its domain Gram matrix (include zeros). For a continuous complex two-plane subbundle $K\subset S^4\times\mathbb C^5$, its charge is $q(K)=\langle c_2(K),[S^4]\rangle$ and its cost is $\max_y\|C(y)|_{K_y}\|_{\rm op}$. The minimax at charge $n$ is the infimum of this cost over $q(K)=n$. In the setting of 06V-XX, let $C:S^4\to M_{M,5}(\mathbb C)$ have continuous orthogonal two-plane extremal bundles $B$ (bottom) and $L$ (top), and put $m=\max\sigma_4$, $t=\min\sigma_2$, $n_0=\langle c_2(B),[S^4]\rangle$. The charged minimax for $n\ne n_0$ is $\max(m,t)$. This note proves when the infimum is a minimum and shows that entrywise phases alone cannot always ensure attainment.

## A minimum, not only an infimum, whenever the thresholds differ

Every prescribed charge attains its infimum if $m\ne t$. More generally this holds if $m>t$, or if some minimizer $p$ of $\sigma_2$ has $\sigma_4(p)<t$. In particular strict gaps $\sigma_2>\sigma_3>\sigma_4$ everywhere guarantee attainment for every charge even if $m=t$. No differentiability is needed.

At charge $n_0$, $B$ always attains $m$. For $m>t$, the localized insertion of 06V-XX has cost at most $t+\eta$ on the modified ball, with $0<\eta<m-t$, and at most $m$ outside. For the second case, work in a ball $r\le R$ about $p$ so that $\|C(y)|_{B_y}\|\le d<t$ throughout. Use the polar trivialization $U(y):B_p\to B_y$ from XX, as an ambient unitary: if $P_y$ is the projection onto $B_y$, take the unitary polar factor of $P_y P_p+(I-P_y)(I-P_p)$ on a sufficiently small ball. Inside $B_p^\perp$ fix a two-plane $D$ from the two lower of the remaining three singular directions. Then $\|C(p)|_D\|=t$. The spaces $U(y)D$ and $U(y)B_p$ have orthogonal images under $C(y)$ because $B_y$ is invariant under $C(y)^*C(y)$. Write $a(r)=\max_{|y|\le r}\|C(y)U(y)|_D\|$. This radial maximum is continuous (uniform continuity on the compact ball and radial contraction), with $a(0)=t$.

Choose a based unitary map $Q:S^3\to U(2)$, identifying fixed orthonormal bases of $D,B_p$. In the interior $0<r<R$ put
$$
 K_y=U(y)\{v+\beta(r)Q(\theta)v:v\in D\},\qquad
 \beta(r)=\sqrt{\frac{a(r)^2-t^2}{t^2-d^2}}+\frac{r}{R-r}.
$$
At $r=0$ set $K_p=D$, and at $r\ge R$ set $K=B$. The square root is real since $a(r)\ge a(0)$; $\beta\to0$ and $\beta\to\infty$ at the respective ends, giving continuity regardless of $Q(\theta)$. Orthogonality of the two output summands yields
$$
 \|C|_{K_y}\|^2\le\frac{a(r)^2+\beta(r)^2d^2}{1+\beta(r)^2}\le t^2.
$$
The exterior cost is $\le m$. In the $U$-trivialization the inner frame is the graph over $D$ and the exterior frame is the same graph over $B_p$, normalized respectively by $\sqrt{1+\beta^2}$ and $\sqrt{1+\beta^{-2}}$. On a separating sphere the transition is exactly $Q$ or its inverse, depending on the choice of frame order. Since $\pi_3(U(2))=\mathbb Z$ and the second Chern number of a generator has magnitude one, choosing the class of $Q$ gives any desired signed charge difference. Equivalently one glues the modified ball to the opposite original (constant in these coordinates) ball. This gives the optimum without taking a limit of minimizers. The argument asserts existence in the continuous class, not regularity of the exact minimizer.

## Exact smooth phase synthesis of a five-column equality counterexample

There exists a smooth, entrywise unit-modulus $160\times5$ field with a continuous extremal flag, $m=t>0$, and nonattainment of the infimum at **every nonzero charge**. It does not address smaller row budgets or a square phase matrix, or impose an ASD connection on the reference bundle.

Here is an exact Gram synthesis used in the example. Fix one unordered pair of columns $a<b$. Form a $4\times5$ block by assigning the same constant character of $\mathbb Z/4$ to columns $a,b$, and the other three characters bijectively to the remaining three columns; rows are indexed by the four group elements. Multiply column $b$ by a free phase $v$. Character orthogonality shows that this block contributes 4 to each Gram diagonal, and off-diagonal entries zero except $4v$ at $(a,b)$ and its conjugate. Given any desired complex entry $z$ with $|\Re z|,|\Im z|<8$, stack four such blocks, using
$$
 v=e^{\pm i\arccos(\Re z/8)},\qquad
 v=i e^{\pm i\arccos(\Im z/8)} .
$$
Their off-diagonal sum equals $z$ exactly. Stack these 16 rows for each of the ten column pairs. The $160\times5$ phase field has exactly the prescribed Gram off-diagonals and diagonal 160. Every expression is smooth for smooth targets in the indicated open intervals, including at $z=0$; no polar argument is chosen. This local synthesis is not asserted to minimize the number of rows.

Let $F$ be the constant unitary five-point Fourier matrix and $f:S^4\to[0,1]$ be smooth, zero at $p$ and positive elsewhere; for instance $f(q)=(1-q_5)/2$ on the unit sphere. The target Gram is
$$
 G=160I+F\operatorname{diag}(4-3f/2,-1+f,-1+f/2,-1,-1)F^* .
$$
The five perturbations sum to zero and all Fourier entries have squared modulus $1/5$, so the diagonal is precisely 160. The norm of the perturbation is at most four, hence every off-diagonal real and imaginary part lies strictly between $-8$ and 8. The block construction therefore gives a smooth phase family with exactly this Gram. The sorted eigenvalues are $164-3f/2$, $159+f$, $159+f/2$, $159$, $159$. Fixed Fourier coordinate planes provide the flag, and $m=t=\sqrt{159}$ with $n_0=0$. For $y\ne p$, $G(y)-159I$ is positive semidefinite with nullspace exactly the fixed bottom plane. Requiring norm at most $\sqrt{159}$ forces $K_y$ to equal that plane at every such $y$, hence also at $p$ by continuity. Nonzero charge cannot attain the infimum although XX supplies the approximating fields. This counterexample is within the phase-only class; it does not invalidate the strict-slack existence theorem.

**Next question.** At $m=t$, characterize equality for small row counts or when only one bottom singular direction has strict slack at every contact. The two-direction graph estimate above and the 160-row obstruction do not classify these cases.

## Verification and scope

An independent AI-assisted analytic audit checked the clutching on an overlap and the cost bound for an arbitrary moving complementary plane, not only a singular coordinate plane. The accompanying finite script independently tests all four-character Gram blocks symbolically over the Gaussian integers and replays the phase synthesis with off-diagonal values near the edges of the allowed box. These are algebraic checks; the topological result follows from the argument above. Not human peer reviewed.


## Reproduce

```sh
python3 verification/phase_attainment.py
```

Compare with the reference log.
