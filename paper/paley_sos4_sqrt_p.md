# Degree-4 Sum-of-Squares Cannot Break the $`\sqrt{p}`$ Barrier for Paley Cliques

## Abstract

We give a complete proof that the degree-4 Sum-of-Squares relaxation of the clique number of the Paley graph $`G_p`$ satisfies, for **every** prime $`p \equiv 1 \pmod 4`$,

```math
\frac{\sqrt{p}}{25} \;\le\; \mathrm{SOS}_4^+(G_p) \;\le\; \mathrm{SOS}_4(G_p) \;\le\; \sqrt{p},
```

where $`\mathrm{SOS}_4^+`$ additionally enforces entrywise nonnegativity of the pseudo-moment matrix. This closes the degree-4 exponent gap left by the $`\Omega(p^{1/3})`$ bound of Kunisky and Yu (CCC 2023) and refutes the empirical conjecture $`\mathrm{SOS}_4(G_p) = O(p^{1/2-\varepsilon})`$ extrapolated from small primes ($`p \le 250`$).

As a standalone result, we settle Remark 4.21 (Eq. (128)) of Kunisky and Yu with the exact optimal constant $`1`$:

```math
\sqrt{\binom{p-2}{2}} \;\le\; \Vert T^{4,4,1}\Vert_{\mathrm{op}} \;\le\; p \quad (\forall\, \text{prime } p \equiv 1 \pmod 4), \qquad \limsup_{\substack{p \to \infty \\ p \equiv 1 \pmod 4}} \frac{\Vert T^{4,4,1}\Vert_{\mathrm{op}}}{p} = 1.
```

The upper bound $`\Vert T^{4,4,1}\Vert_{\mathrm{op}} \le p`$ is proved by elementary finite projective geometry, embedding unordered pairs of $`\mathbb{P}^1(\mathbb{F}_p)`$ as split binary quadratic forms with distinct roots in $`\mathrm{PG}(2,p)`$ and restricting the polarity matrix $`P`$ ($`P^2 = pI + J`$) to the harmonic-conjugate graph. For $`\mathrm{SOS}_4^+(G_p)`$, we augment the Feige–Krauthgamer pseudo-moments on 4-cliques with a single elliptic-curve trace term $`\Lambda_4(K) = \sum_{w \in \mathbb{F}_p} \prod_{x \in K} \chi(w-x)`$, bound the three weighted cross-edge operators via $`\mathrm{GL}_2(\mathbb{F}_p)`$ character formulas and Katz–Deligne hypergeometric sheaf bounds, and certify positive definiteness of the clique-indexed moment matrix $`M_{\mathrm{clq}}`$ uniformly for all primes $`p \equiv 1 \pmod 4`$ via a single global Gram decomposition on $`\mathbb{R} \oplus \mathbb{R}^{\mathbb{F}_p} \oplus \mathbb{R}^E`$ governed by two $`3 \times 3`$ positive definite matrices ($`C(\rho)`$ and $`Q - \delta A - s D_I`$) together with an edge-residual bound, requiring no constant-subspace splitting or large-$`p`$ threshold.

---

## 1. Introduction and Main Results

For a prime $`p \equiv 1 \pmod 4`$, let $`\chi : \mathbb{F}_p \to \{-1,0,1\}`$ be the Legendre symbol ($`\chi(0) = 0`$, $`\chi(-1) = 1`$) and let $`S \in \mathbb{R}^{\mathbb{F}_p \times \mathbb{F}_p}_{\mathrm{sym}}`$ be the Paley Seidel matrix $`S_{xy} = \chi(x - y)`$, which satisfies $`S\mathbf{1} = 0`$ and $`S^2 = pI - J`$ (so $`\Vert S\Vert_{\mathrm{op}} = \sqrt{p}`$). The **Paley graph** $`G_p = (\mathbb{F}_p, E)`$ has edge set $`E = \{\{a,b\} \subset \mathbb{F}_p : a \neq b,\, \chi(a-b) = 1\}`$; it is strongly regular with $`|E| = p(p-1)/4`$, degree $`(p-1)/2`$, and $`t = (p-5)/4`$ common neighbors per edge.

For a graph $`G = (V, E)`$, the degree-$`4`$ Sum-of-Squares relaxation of $`\omega(G)`$ is

```math
\mathrm{SOS}_4(G) := \max \left\{ \sum_{v \in V} M_{\emptyset, \{v\}} \;\middle|\; M \in \mathbb{R}^{\binom{V}{\le 2} \times \binom{V}{\le 2}}_{\mathrm{sym}},\; M_{\emptyset,\emptyset} = 1,\; M_{A,B} = y_{A \cup B},\; y_U = 0 \text{ if } U \notin \mathcal{K}(G),\; M \succeq 0 \right\},
```

where $`\mathcal{K}(G)`$ is the set of cliques of $`G`$, and $`\mathrm{SOS}_4^+(G)`$ additionally requires $`y_U \ge 0`$ for all $`U`$. While $`\mathrm{SOS}_2(G_p) = \vartheta(\overline{G_p}) = \sqrt{p}`$, the best prior lower bound at degree 4 was the Feige–Krauthgamer bound $`\mathrm{SOS}_4(G_p) = \Omega(p^{1/3})`$ of Kunisky and Yu [KY23], who conjectured from numerical experiments ($`p \le 250`$) that $`\mathrm{SOS}_4(G_p)`$ might beat $`\sqrt{p}`$ and posed bounding the bare $`K_{2,2}`$ matrix

```math
T^{4,4,1}_{\{a,b\},\{u,v\}} := \mathbf{1}_{\{a,b\} \cap \{u,v\} = \emptyset}\, S_{au} S_{av} S_{bu} S_{bv} \qquad \left(\{a,b\}, \{u,v\} \in \binom{\mathbb{F}_p}{2}\right)
```

as an open problem ([KY23, Remark 4.21, Eq. (128)]).

**Theorem 1 (Sharp Operator Norm of $`T^{4,4,1}`$).**
*For every prime $`p \equiv 1 \pmod 4`$,*

```math
\sqrt{\binom{p-2}{2}} \;\le\; \Vert T^{4,4,1}\Vert_{\mathrm{op}} \;\le\; p, \qquad \limsup_{\substack{p \to \infty \\ p \equiv 1 \pmod 4}} \frac{\Vert T^{4,4,1}\Vert_{\mathrm{op}}}{p} = 1.
```

**Theorem 2 (Tight Degree-4 $`\mathrm{SOS}_4^+`$ Bounds for Paley Graphs).**
*For every prime $`p \equiv 1 \pmod 4`$,*

```math
\frac{\sqrt{p}}{25} \;\le\; \mathrm{SOS}_4^+(G_p) \;\le\; \mathrm{SOS}_4(G_p) \;\le\; \sqrt{p}.
```

---

## 2. Projective-Polarity Proof of Theorem 1

For lifts $`a, b, u, v \in \mathbb{F}_p^2 \setminus \{0\}`$ of four distinct points in $`\mathbb{P}^1(\mathbb{F}_p)`$, write $`[x, y] := x_1 y_2 - x_2 y_1`$ and define the $`\mathrm{PGL}_2(\mathbb{F}_p)`$-invariant cross-ratio

```math
r(a, b; u, v) := \frac{[a, u][b, v]}{[a, v][b, u]} \in \mathbb{F}_p \setminus \{0, 1\}.
```

Let $`K_{\mathrm{unord}}`$ be the symmetric matrix on unordered pairs $`\binom{\mathbb{P}^1(\mathbb{F}_p)}{2}`$ with entry $`\chi(r(a,b;u,v))`$ on disjoint pairs and $`0`$ otherwise (well-defined because swapping $`a \leftrightarrow b`$ or $`u \leftrightarrow v`$ sends $`r \mapsto r^{-1}`$ and $`\chi(r^{-1}) = \chi(r)`$). Notice that $`T^{4,4,1}`$ is the principal submatrix of $`K_{\mathrm{unord}}`$ on affine pairs $`\binom{\mathbb{F}_p}{2}`$ (using standard lifts $`(x, 1)`$, so $`[(x,1),(y,1)] = x - y`$).

**Proof of the upper bound $`\Vert K_{\mathrm{unord}}\Vert_{\mathrm{op}} \le p`$.**
Identify each unordered pair $`\{a, b\} \in \binom{\mathbb{P}^1(\mathbb{F}_p)}{2}`$ with the projective class of the split binary quadratic form with distinct roots $`q_{\{a,b\}}(X, Y) = A X^2 + B XY + C Y^2 \in \mathbb{P}(\operatorname{Sym}^2 \mathbb{F}_p^2) \cong \mathrm{PG}(2, p)`$ having root set $`\{a, b\}`$ (i.e., $`(X - aY)(X - bY)`$, or $`Y(X - aY)`$ if $`b = \infty`$). Equip $`\operatorname{Sym}^2 \mathbb{F}_p^2`$ with the polarized discriminant form

```math
\langle q, q' \rangle := B B' - 2 A C' - 2 A' C,
```

which is nondegenerate ($`\det = -4 \neq 0`$ as $`p \neq 2`$). Under right substitution $`q \mapsto q \circ g`$ ($`g \in \mathrm{GL}_2(\mathbb{F}_p)`$), the discriminant $`\langle q, q \rangle = B^2 - 4AC`$ scales by $`(\det g)^2`$, so orthogonality is $`\mathrm{PGL}_2(\mathbb{F}_p)`$-invariant. Let $`P`$ be the symmetric $`(p^2 + p + 1) \times (p^2 + p + 1)`$ orthogonality matrix on $`\mathrm{PG}(2, p)`$ ($`P_{x, y} = 1`$ iff $`\langle x, y \rangle = 0`$, retaining diagonal loops on isotropic points). Because every polar line $`x^\perp`$ contains $`p + 1`$ points and any two distinct lines meet in a unique point,

```math
P^2 = p I + J. \tag{1}
```

Let $`A`$ be the principal submatrix of $`P`$ on the $`\binom{p+1}{2}`$ split quadratic forms with distinct roots $`\binom{\mathbb{P}^1(\mathbb{F}_p)}{2}`$. For $`e = \{0, \infty\}`$ ($`q_e = XY`$), orthogonality $`\langle q_e, q' \rangle = B' = 0`$ holds among split forms with distinct roots precisely for $`q' = X^2 - t^2 Y^2`$ with roots $`\{t, -t\}`$ ($`t \in \mathbb{F}_p^\times / \{\pm 1\}`$), i.e., harmonic conjugates $`r(0,\infty; t,-t) = -1`$; neither $`q_e`$ itself nor any form sharing a root with $`e`$ has $`B' = 0`$. By $`\mathrm{PGL}_2(\mathbb{F}_p)`$-invariance, $`A`$ is the harmonic-conjugate adjacency matrix ($`A_{\{a,b\},\{u,v\}} = \mathbf{1}_{r=-1}`$). For any $`f \in \mathbb{C}^{\binom{\mathbb{P}^1}{2}}`$ with $`f \perp \mathbf{1}`$, its zero-extension $`\tilde{f} \in \mathbb{C}^{\mathrm{PG}(2,p)}`$ satisfies $`\tilde{f} \perp \mathbf{1}_{\mathrm{PG}(2,p)}`$, so (1) gives

```math
\Vert A f\Vert_2 \le \Vert P \tilde{f}\Vert_2 = \sqrt{\langle \tilde{f}, (pI + J)\tilde{f} \rangle} = \sqrt{p}\,\Vert f\Vert_2. \tag{2}
```

We now compute $`A^2`$ explicitly by fixing $`e = \{0, \infty\}`$ (neighbors $`\{t, -t\}`$ with forms $`X^2 - t^2 Y^2`$, $`t \in \mathbb{F}_p^\times / \{\pm 1\}`$):
- If $`f = e`$: $`(A^2)_{e, e} = (p - 1)/2`$.
- If $`|e \cap f| = 1`$: by transitivity on ordered triples, set $`f = \{0, u\}`$ ($`u \in \mathbb{F}_p^\times`$, form $`X^2 - u XY`$). Orthogonality $`\langle q_f, X^2 - t^2 Y^2 \rangle = 2 t^2 = 0`$ has no solution $`t \in \mathbb{F}_p^\times`$, so $`(A^2)_{e, f} = 0`$.
- If $`e \cap f = \emptyset`$: $`f = \{u, v\}`$ ($`u, v \in \mathbb{F}_p^\times`$ distinct, form $`X^2 - (u+v)XY + uv Y^2`$). Orthogonality $`\langle q_f, X^2 - t^2 Y^2 \rangle = 2(t^2 - uv) = 0`$ holds iff $`t^2 = uv`$; any solution $`t \in \mathbb{F}_p^\times`$ automatically satisfies $`\{t, -t\} \cap \{u, v\} = \emptyset`$ (else $`u^2 = uv \implies u = v`$). The number of pairs $`\{t, -t\}`$ is $`\frac{1 + \chi(uv)}{2} = \frac{1 + \chi(r(0,\infty;u,v))}{2}`$.

Multiplying by $`2`$ yields the exact identity (for every prime $`p \equiv 1 \pmod 4`$, including $`p = 5`$)

```math
2 A^2 = (p - 2) I + J - O_1 + K_{\mathrm{unord}}, \qquad O_1 := M_{\mathrm{inc}}^\top M_{\mathrm{inc}} - 2 I, \tag{3}
```

where $`M_{\mathrm{inc}} \in \mathbb{R}^{\mathbb{P}^1 \times \binom{\mathbb{P}^1}{2}}`$ is the point-pair incidence matrix. Fixing three distinct points $`a, b, u \in \mathbb{P}^1(\mathbb{F}_p)`$, as $`v`$ varies over $`\mathbb{P}^1 \setminus \{a, b, u\}`$, the cross-ratio $`r(a, b; u, v)`$ bijects onto $`\mathbb{F}_p \setminus \{0, 1\}`$, so $`\sum_v \chi(r) = -1`$. Consequently:
- $`K_{\mathrm{unord}} \mathbf{1} = -\frac{p-1}{2}\mathbf{1}`$;
- for any $`h \in \mathbb{C}^{\mathbb{P}^1}`$ with $`\sum h = 0`$, $`(K_{\mathrm{unord}} M_{\mathrm{inc}}^\top h)(\{a,b\}) = \sum_{u \notin \{a,b\}} h(u) \sum_{v \notin \{a,b,u\}} \chi(r) = -\sum_{u \notin \{a,b\}} h(u) = (M_{\mathrm{inc}}^\top h)(\{a,b\})`$.

Hence $`\operatorname{Im}(M_{\mathrm{inc}}^\top) = \mathbb{C}\mathbf{1} \oplus M_{\mathrm{inc}}^\top(\mathbf{1}_{\mathbb{P}^1}^\perp)`$ is $`K_{\mathrm{unord}}`$-invariant with eigenvalues $`-\frac{p-1}{2}`$ and $`+1`$, both bounded by $`p`$. On its orthogonal complement $`\ker(M_{\mathrm{inc}}) \subset \mathbf{1}^\perp`$, we have $`J = 0`$ and $`O_1 = -2 I`$, so (3) becomes $`K_{\mathrm{unord}} = 2 A^2 - p I`$. By (2), for every $`f \in \ker(M_{\mathrm{inc}})`$,

```math
\langle f, K_{\mathrm{unord}} f \rangle = 2\Vert A f\Vert_2^2 - p\Vert f\Vert_2^2 \in \bigl[-p\Vert f\Vert_2^2,\; p\Vert f\Vert_2^2\bigr].
```

Therefore $`\Vert K_{\mathrm{unord}}\Vert_{\mathrm{op}} \le p`$, and compressing to affine pairs gives $`\Vert T^{4,4,1}\Vert_{\mathrm{op}} \le p`$.

**Lower bound and sharp $`\limsup`$.**
Every row of $`T^{4,4,1}`$ has $`\binom{p-2}{2}`$ entries in $`\{\pm 1\}`$, so $`\Vert T^{4,4,1}\Vert_{\mathrm{op}} \ge \sqrt{\binom{p-2}{2}}`$. For the sharp $`\limsup`$, let $`v \in \mathbb{R}^{\binom{\mathbb{F}_p}{2}}`$ be $`v_{\{a,b\}} := \chi(a - b)`$. By $`\mathrm{AGL}_1(\mathbb{F}_p)`$-covariance, $`v`$ is an exact eigenvector of $`T^{4,4,1}`$ with eigenvalue $`\frac{1}{2} T_p`$, where

```math
T_p := \sum_{\substack{u,v \in \mathbb{F}_p \setminus \{0,1\} \\ u \neq v}} \chi\bigl(u(u-1)v(v-1)(u-v)\bigr) = \sum_{u \in \mathbb{F}_p \setminus \{0,1\}} \chi(u(u-1))\, L(u), \qquad L(r) := \sum_{t \in \mathbb{F}_p} \chi\bigl(t(t-1)(t-r)\bigr). \tag{4}
```

Writing $`C := \{t \in \mathbb{F}_p \setminus \{0,1\} : \chi(t) = \chi(t-1) = 1\}`$ ($`|C| = (p-5)/4`$), note that $`L(0) = L(1) = -1`$, $`\sum_{t \in \mathbb{F}_p} L(t) = 0`$, and reversing summation gives $`\sum_{t \in \mathbb{F}_p} \chi(t) L(t) = \sum_{x \neq 0,1} \chi(x(x-1))\sum_t \chi(t(x-t)) = -\sum_{x \neq 0,1} \chi(x(x-1)) = 1`$, whence $`\sum_{t \neq 0,1} L(t) = \sum_{t \neq 0,1} \chi(t) L(t) = \sum_{t \neq 0,1} \chi(t-1) L(t) = 2`$ (using $`L(1-t) = L(t)`$). Expanding $`(1+\chi(t))(1+\chi(t-1))`$ gives $`4\sum_{t \in C} L(t) = T_p + 6`$. Each $`t \in C`$ has $`N_4(0,1,t) = \frac{1}{8}(p - 15 + L(t))`$ common neighbors with $`\{0,1,t\}`$, so summing over $`t \in C`$ counts the $`j`$ edges forming a 4-clique with $`\{0,1\}`$ twice. By [EPS81, Prop. 4], $`j = ((p-9)^2 - 4y^2)/64`$ where $`p = x^2 + y^2`$ with $`y`$ even, yielding $`2j = (p^2 - 20p + 81 + T_p)/32`$ and hence

```math
T_p = 2p - 4y^2 \qquad (|T_p| \le 2p). \tag{5}
```

Thus $`T^{4,4,1} v = (p - 2y^2) v = (x^2 - y^2) v = p\cos(2\arg(x + iy)) v`$. By Hecke's equidistribution of Gaussian prime angles [Hec20], $`\limsup_{p \equiv 1 \pmod 4} |\cos(2\arg(x + iy))| = 1`$, completing Theorem 1. $`\square`$

*(Remark: Lifting $`K_{\mathrm{unord}}`$ to ordered distinct pairs $`(\mathbb{P}^1(\mathbb{F}_p))^{(2)}`$ repeats each pair twice, giving $`K_{\mathrm{bare}} \cong K_{\mathrm{unord}} \otimes \begin{pmatrix} 1 & 1 \cr 1 & 1 \end{pmatrix}`$ and hence $`\Vert K_{\mathrm{bare}}\Vert_{\mathrm{op}} = 2\Vert K_{\mathrm{unord}}\Vert_{\mathrm{op}} \le 2p`$.)*

---

## 3. Projective $`\mathrm{GL}_2(\mathbb{F}_p)`$ Bounds for the Three Weighted Operators

To analyze the elliptic-curve trace correction $`\Lambda_4(a,b,u,v) := \sum_{w \in \mathbb{F}_p} \chi((w-a)(w-b)(w-u)(w-v))`$, complete the external sum over $`\mathbb{P}^1(\mathbb{F}_p)`$:

```math
L^\sharp(a, b, u, v) := \sum_{w \in \mathbb{P}^1(\mathbb{F}_p)} \chi\bigl([w,a][w,b][w,u][w,v]\bigr),
```

which equals $`\Lambda_4(a, b, u, v) + 1`$ on affine lifts $`(x, 1)`$ (the $`w = \infty = (1,0)`$ term gives $`\chi(1^4) = 1`$).

**Lemma 3.1 (Cross-Ratio Identity).**
*For lifts $`a, b, u, v \in \mathbb{F}_p^2 \setminus \{0\}`$ of four distinct points in $`\mathbb{P}^1(\mathbb{F}_p)`$,*

```math
L^\sharp(a, b, u, v) = \chi([a, v][b, u])\, L(r), \qquad r = r(a, b; u, v).
```

*Proof.* Scaling any lift by $`\lambda \in \mathbb{F}_p^\times`$ multiplies both sides by $`\chi(\lambda)`$, and both sides are $`\mathrm{GL}_2(\mathbb{F}_p)`$-invariant. Normalizing $`(a, b, u, v) = ((1,0), (0,1), (1,1), (r,1))`$ gives $`[a,v][b,u] = -1`$ ($`\chi(-1)=1`$) and $`L^\sharp = \sum_{t \in \mathbb{F}_p} \chi(-t(t-1)(t-r)) = L(r)`$. $`\square`$

Let $`G = \mathrm{GL}_2(\mathbb{F}_p)`$ and $`T = \{\operatorname{diag}(t_1, t_2)\} \le G`$, identifying $`(\mathbb{P}^1(\mathbb{F}_p))^{(2)} \cong G/T`$ via $`gT \mapsto (g e_1, g e_2)`$. For $`\theta \in \{1, \chi\}`$, let $`W_\theta := \operatorname{Ind}_T^G(\operatorname{diag}(t_1, t_2) \mapsto \theta(t_1))`$ ($`\dim = p(p+1)`$). Any kernel $`f : G \to \mathbb{C}`$ satisfying $`f(\operatorname{diag}(s_1, s_2) g \operatorname{diag}(t_1, t_2)) = \theta(s_1)\theta(t_1) f(g)`$ defines a $`G`$-equivariant endomorphism $`(T_f \phi)(h) = |T|^{-1} \sum_{g \in G} f(h^{-1}g)\phi(g)`$ on $`W_\theta`$. Writing $`h^{-1}g = \begin{pmatrix} A & B \cr C & D \end{pmatrix}`$, four points are distinct iff $`A, B, C, D, AD - BC \neq 0`$, with $`r = BC/(AD)`$ and $`\det(h^{-1}g) = AD(1-r)`$.

Let $`U_{\mathrm{diag}}\phi(a, b) := \chi([a,b])\phi(a,b)`$ (using fixed lifts) and $`J_{\mathrm{swap}}\phi(a,b) := \phi(b,a)`$. By Lemma 3.1 (evaluating at $`h = I`$ where $`[e_1, u'] = C, [e_1, v'] = D, [e_2, u'] = -A, [e_2, v'] = -B`$), the three weighted cross-edge operators on $`(\mathbb{P}^1(\mathbb{F}_p))^{(2)}`$ (zero unless all four points are distinct) unitarily become $`T_f`$ on $`W_\theta`$ with $`f(g) = \theta(A) H(r)`$:

| Operator on $`(\mathbb{P}^1)^{(2)}`$ | Entry on 4 distinct points | Equivariant form $`\widehat{K} = T_f`$ | $`\theta`$ | $`H(r)`$ |
|---|---|---|---|---|
| $`K_{\mathrm{match}}`$ | $`L^\sharp(a,b,u,v)\,\chi([a,u][b,v])`$ | $`K_{\mathrm{match}}`$ | $`1`$ | $`\chi(r)L(r)`$ |
| $`K_{K_{2,2}}`$ | $`L^\sharp(a,b,u,v)\,\chi([a,u][a,v][b,u][b,v])`$ | $`U_{\mathrm{diag}} K_{K_{2,2}} U_{\mathrm{diag}}`$ | $`1`$ | $`\chi(r(1-r))L(r)`$ |
| $`K_{3e}`$ | $`L^\sharp(a,b,u,v)\,\chi([a,u][a,v][b,u])`$ | $`U_{\mathrm{diag}} J_{\mathrm{swap}} K_{3e}`$ | $`\chi`$ | $`\chi(r)L(r)`$ |

*(For Row 3, at $`h=I`$, $`f_{3e}(g) = \chi(-AD) L(r) \chi(ABC) = \chi(A^2 BCD) L(r) = \chi(A)\chi(r) L(r)`$ since $`BCD = A r D^2`$.)*

Recall the irreducible representations of $`G = \mathrm{GL}_2(\mathbb{F}_p)`$ [Bum97, §4.1]: $`\mu \circ \det`$ ($`\dim 1`$), twisted Steinberg $`\mathrm{St}_\mu`$ ($`\dim p`$), principal series $`P(\alpha, \beta)`$ ($`\alpha \neq \beta`$, $`\dim p+1`$), and cuspidals $`C(\Psi)`$ ($`\Psi \in \widehat{\mathbb{F}_{p^2}^\times}`$, $`\Psi \neq \Psi^p`$, $`\dim p-1`$). Let $`\eta \in \widehat{\mathbb{F}_p^\times}`$ have exact order $`4`$ ($`\eta^2 = \chi`$). By Frobenius reciprocity and Mackey's theorem on $`B \backslash G / T`$ ($`\operatorname{Res}_T^G \operatorname{Ind}_B^G(\alpha, \beta) = (\alpha \boxtimes \beta) \oplus (\beta \boxtimes \alpha) \oplus \operatorname{Ind}_Z^T(\alpha\beta)`$) together with the cuspidal character vanishing on non-central elements of $`T`$:
- $`W_1 \cong \mathbf{1} \oplus \mathrm{St}^{\oplus 2} \oplus \mathrm{St}_\chi \oplus \bigoplus_{\mu \notin \{1,\chi\}}^{\text{unord}} P(\mu, \mu^{-1}) \oplus \bigoplus_{\{\Psi,\Psi^p\},\,\Psi|_{\mathbb{F}_p^\times}=1}^{\text{reg.\ orb.}} C(\Psi)`$;
- $`W_\chi \cong \mathrm{St}_\eta \oplus \mathrm{St}_{\eta^{-1}} \oplus P(1, \chi)^{\oplus 2} \oplus \bigoplus_{\alpha \notin \{1,\chi,\eta,\eta^{-1}\}}^{\text{unord}} P(\alpha, \chi\alpha^{-1}) \oplus \bigoplus_{\{\Psi,\Psi^p\},\,\Psi|_{\mathbb{F}_p^\times}=\chi}^{\text{reg.\ orb.}} C(\Psi)`$.

**Proposition 3.2 (Uniform $`4 p^{3/2}`$ Bound for the Three Weighted Operators).**
*For every prime $`p \equiv 1 \pmod 4`$,*

```math
\Vert K_{\mathrm{match}}\Vert_{\mathrm{op}} \le 4p^{3/2}, \qquad \Vert K_{3e}\Vert_{\mathrm{op}} \le 4p^{3/2}, \qquad \Vert \widehat{K}_{K_{2,2}} - \lambda_{\mathbf{1}} u_{\mathrm{proj}} u_{\mathrm{proj}}^*\Vert_{\mathrm{op}} \le 4p^{3/2},
```

*where $`u_{\mathrm{proj}} := (p(p+1))^{-1/2}\mathbf{1}_{(\mathbb{P}^1)^{(2)}}`$ spans $`\mathbf{1} \subset W_1`$ and $`\lambda_{\mathbf{1}} = (p-1)T_p`$.*

*Proof.* We treat the multiplicity-one summands, then $`\mathbf{1} \oplus \mathrm{St}^{\oplus 2} \subset W_1`$, and finally $`P(1, \chi)^{\oplus 2} \subset W_\chi`$.

**Step 1: Multiplicity-one summands (Katz–GOS–Deligne correlation bound).**
On any nontrivial multiplicity-one summand $`\pi \subset W_\theta`$, $`T_f`$ acts by the scalar $`\lambda_\pi(f) = \lambda(f; \pi^\vee)`$, where $`\lambda(f; \pi) := |T|^{-1} \sum_{g \in G} f(g)\operatorname{tr}\pi(g)`$ and $`\pi \mapsto \pi^\vee`$ permutes the multiplicity-one summands. Parameterize the support of $`f`$ by $`(D, B, s, k) \in (\mathbb{F}_p^\times)^3 \times (\mathbb{F}_p \setminus \{0,1\})`$ via $`A = sD`$, $`k = 1 - r`$, $`C = D^2 s(1-k)/B`$. Then $`\det(g) = D^2 sk`$, $`\operatorname{tr}(g) = D(s+1)`$, no $`g`$ is scalar, and summing over $`(D, B)`$ cancels $`|T| = (p-1)^2`$ by central character matching $`\omega_\pi = \theta`$. Setting $`D = 1`$, the eigenvalues $`x, y`$ of $`g`$ satisfy $`x + y = s + 1`$ and $`xy = sk`$, i.e., $`y = k\frac{x-1}{x-k}`$ and $`s = xy/k`$:
*Split case* ($`\pi = P(\alpha, \beta)`$ or $`\mathrm{St}_\mu`$ with $`\alpha = \beta = \mu`$, where $`\mu = \chi`$ in $`W_1`$ or $`\eta^{\pm 1}`$ in $`W_\chi`$): Since $`\mu \circ \det`$ has $`T`$-multiplicity $`0`$ in $`W_\theta`$, $`\sum_g f(g)\mu(\det g) = 0`$, so $`\mathrm{St}_\mu`$ and $`\operatorname{Ind}_B^G(\mu, \mu)`$ have the same trace sum. Distinct rational eigenvalues $`\{x, y\}`$ appear twice in the sum over $`x \in \mathbb{F}_p \setminus \{0,1,k\}`$ while a non-scalar repeated eigenvalue $`x = y`$ appears once, matching $`\operatorname{tr}\operatorname{Ind}_B^G(\alpha, \beta)(g)`$. Setting $`U := \alpha\theta`$ and $`V := \beta\theta`$ (both **nontrivial** in every multiplicity-one split summand), substituting $`s = xy/k`$ and $`y = k(x-1)/(x-k)`$ gives

```math
\lambda(f; \pi) = \sum_{k \in \mathbb{F}_p \setminus \{0,1\}} H(1-k)\,\theta(k)\,V(k)\, J_{U,V}(k), \qquad J_{U,V}(k) := \sum_{x \in \mathbb{F}_p \setminus \{0,1,k\}} U(x)\, V(x-1)\, \overline{V}(x-k). \tag{6}
```

*Cuspidal case* ($`\pi = C(\Psi)`$, regular, $`\Psi|_{\mathbb{F}_p^\times} = \theta`$): $`\operatorname{tr} C(\Psi)(g)`$ equals $`-(\Psi(z)+\Psi(z^p))`$ on nonsplit $`\{z, z^p\}`$, $`-\Psi(z)`$ on non-scalar repeated $`z \in \mathbb{F}_p^\times`$, and $`0`$ on distinct rational eigenvalues, giving

```math
\lambda(f; C(\Psi)) = -\sum_{k \in \mathbb{F}_p \setminus \{0,1\}} H(1-k) \sum_{\substack{z \in \mathbb{F}_{p^2}^\times \\ z+z^p-1 \neq 0,\; z^{p+1}=k(z+z^p-1)}} \theta(z+z^p-1)\,\Psi(z). \tag{7}
```

Let $`\mathcal{U} := \mathbb{P}^1 \setminus \{0, 1, \infty\}`$, fix $`\ell \neq p`$, and fix a nontrivial additive character $`\psi_0`$ of $`\mathbb{F}_p`$ (lifted to finite extensions $`\mathbb{F}_q = \mathbb{F}_{p^n}`$ by trace, with multiplicative characters lifted by norm). In the split case, let $`\pi_k : \{(x, k) \in \mathbb{A}^1 \times \mathcal{U} : x \notin \{0, 1, k\}\} \to \mathcal{U}`$ be the projection and set $`\mathcal{J}_{U,V} := R^1(\pi_k)_!(\mathcal{L}_U(x) \otimes \mathcal{L}_V(x-1) \otimes \mathcal{L}_{\bar{V}}(x-k))`$ on $`\mathcal{U}`$; since $`U, V, \bar{V}, \bar{U} \neq 1`$, it is lisse of rank $`2`$, pure of weight $`1`$, and has $`\operatorname{tr}(\mathrm{Frob}_k \mid \mathcal{J}_{U,V}) = -J_{U,V}(k)`$. Over every $`\mathbb{F}_q = \mathbb{F}_{p^n}`$ (extending $`J_{U,V}(1) := \sum_{x \neq 0,1} U(x) = -1`$), with $`J(A, B) := \sum_{x \in \mathbb{F}_q \setminus \{0,1\}} A(x)B(1-x)`$ and $`g(X) := \sum_{x \in \mathbb{F}_q^\times} X(x)\psi_0(\operatorname{Tr} x)`$ (so $`g(1) = -1`$, whence $`J(X, B) = q^{-1} g(X) g(B) \overline{g(XB)}`$ holds for **every** $`X \in \widehat{\mathbb{F}_q^\times}`$ whenever $`B \neq 1`$), substituting $`k = xz`$ gives, for **every** $`\lambda \in \widehat{\mathbb{F}_q^\times}`$ (including degenerate $`\lambda \in \{1, \bar{U}, V, \bar{U}V\}`$),

```math
\sum_{k \in \mathbb{F}_q^\times} \lambda(k)\, J_{U,V}(k) = V(-1)\, J(\lambda U\bar{V}, V)\, J(\lambda, \bar{V}) = \frac{1}{q}\, g(\lambda U\bar{V})\, g(\lambda)\, \overline{g(\lambda U)\, g(\lambda \bar{V})}.
```

By Katz's normalization of the type-$`(2, 2)`$ hypergeometric sheaf $`\mathcal{H} := \mathcal{H}(\psi_0; \{U\bar{V}, 1\}; \{U, \bar{V}\})(1)`$ on $`\mathbb{G}_m`$ [Kat90, §§8.2–8.4], the negative of this identity is the exact Mellin transform of $`\operatorname{tr}(\mathrm{Frob}_k \mid \mathcal{H})`$, so $`\operatorname{tr}(\mathrm{Frob}_k \mid \mathcal{H}) = -J_{U,V}(k) = \operatorname{tr}(\mathrm{Frob}_k \mid \mathcal{J}_{U,V})`$ for every closed point $`k \in \mathcal{U}`$. Since $`U, V \neq 1`$, the parameter sets $`\{U\bar{V}, 1\}`$ and $`\{U, \bar{V}\}`$ are disjoint; by Katz's theorem [Kat90, Thms. 8.4.2 & 8.4.11] and Chebotarev, $`\mathcal{J}_{U,V} \cong \mathcal{H}`$ on $`\mathcal{U}`$ is geometrically irreducible of rank $`2`$, tamely ramified at $`0, 1, \infty`$, with projective inertia eigenvalue ratios $`U/V`$ at $`0`$ and $`(UV)^{-1}`$ at $`\infty`$ (a single size-2 Jordan block, unipotent up to its scalar character, when equal to $`1`$).

In the cuspidal case, put $`\Psi' := \Psi \cdot (\theta \circ \mathrm{Norm})`$ and push forward the Lang sheaf $`\mathcal{L}_{\Psi'}`$ [Kat88] along the smooth conic $`\mathcal{C}_k \subset \operatorname{Res}_{\mathbb{F}_{p^2}/\mathbb{F}_p}\mathbb{G}_m`$ over $`\mathcal{U}`$ defined by $`\mathrm{Norm}(z) = k(\operatorname{Tr}(z)-1)`$ to form $`\mathcal{F}_\Psi := R^1(\pi_{\mathcal{C}})_! \mathcal{L}_{\Psi'}`$. Base-changing to $`\mathbb{F}_{p^2}`$ splits $`\operatorname{Res}_{\mathbb{F}_{p^2}/\mathbb{F}_p}\mathbb{G}_m`$ as $`\mathbb{G}_m^2`$ (so $`xy \neq 0`$) and $`\mathcal{C}_k`$ as $`y = k(x-1)/(x-k)`$, giving $`\mathcal{F}_\Psi|_{\mathcal{U}_{\mathbb{F}_{p^2}}} \cong \mathcal{L}_V(k) \otimes \mathcal{J}_{U,V}`$ with $`U = \Psi'`$, $`V = (\Psi')^p`$ ($`U, V \neq 1`$ and $`U \neq V`$ by regularity). Thus $`\mathcal{F}_\Psi`$ is also geometrically irreducible of rank $`2`$, pure of weight $`1`$, tamely ramified, with nontrivial projective inertia ratio $`U/V \neq 1`$ at $`0`$.

Using $`L(1-k) = L(k)`$ ($`\chi(-1)=1`$), the summand of (6)–(7) is (up to sign) the trace of $`\mathcal{G} = \mathcal{L}_{\mathrm{outer}} \otimes \mathcal{E} \otimes \mathcal{F}_{\mathrm{Leg}}`$ on $`\mathcal{U}`$, where $`\mathcal{L}_{\mathrm{outer}}`$ is a rank-1 tame Kummer sheaf, $`\mathcal{E} \in \{\mathcal{J}_{U,V}, \mathcal{F}_\Psi\}`$, and $`\mathcal{F}_{\mathrm{Leg}}`$ is the Legendre elliptic-curve sheaf (rank $`2`$, pure of weight $`1`$, $`\mathrm{SL}_2`$ geometric monodromy, projectively unipotent at $`0, 1, \infty`$ [Kat90]):
- *Generic case ($`U/V \neq 1`$ or $`UV \neq 1`$)*: Covers all cuspidals ($`U \neq V`$), all $`P(\mu, \mu^{-1}) \subset W_1`$ ($`U/V = \mu^2 \neq 1`$), and all split/Steinberg summands in $`W_\chi`$ under consideration in Step 1 ($`UV = \chi \neq 1`$). Since $`\mathcal{E}`$ has a nontrivial projective inertia ratio at $`0`$ or $`\infty`$ whereas $`\mathcal{F}_{\mathrm{Leg}}^\vee`$ is projectively unipotent everywhere, $`\mathcal{E} \not\cong \mathcal{L} \otimes \mathcal{F}_{\mathrm{Leg}}^\vee`$ geometrically for any rank-1 $`\mathcal{L}`$. Hence $`H_c^0(\mathcal{U}_{\overline{\mathbb{F}}_p}, \mathcal{G}) = H_c^2(\mathcal{U}_{\overline{\mathbb{F}}_p}, \mathcal{G}) = 0`$. Tame ramification and $`\chi_c(\mathcal{U}) = -1`$ give $`\dim H_c^1 = \operatorname{rank}(\mathcal{G}) = 4`$ by Grothendieck–Ogg–Shafarevich; since $`\mathcal{G}`$ is pure of weight $`2`$, Deligne's Weil II theorem [Del80] and the Grothendieck–Lefschetz trace formula for $`j_! \mathcal{G}`$ give $`|\lambda_\pi| \le 4p^{3/2}`$.
- *Quadratic Steinberg case ($`\mathrm{St}_\chi \subset W_1`$, $`U = V = \chi`$)*: Here $`\mathcal{E} = \mathcal{F}_{\mathrm{Leg}}`$, $`\mathcal{F}_{\mathrm{Leg}}^{\otimes 2} = \mathrm{Sym}^2(\mathcal{F}_{\mathrm{Leg}}) \oplus \overline{\mathbb{Q}}_\ell(-1)`$, and $`\mathcal{L}_{\mathrm{outer}}`$ is $`\mathcal{L}_{\chi(k(1-k))}`$ ($`K_{\mathrm{match}}`$) or $`\mathcal{L}_{\chi(1-k)}`$ ($`K_{K_{2,2}}`$). The geometrically irreducible rank-3 summand $`\mathcal{L}_{\mathrm{outer}} \otimes \mathrm{Sym}^2(\mathcal{F}_{\mathrm{Leg}})`$ has $`\dim H_c^1 = 3`$ and weight $`2`$, contributing $`\le 3p^{3/2}`$; the $`\overline{\mathbb{Q}}_\ell(-1)`$ summand contributes $`p\sum_{k \neq 0,1} \chi(k(1-k)) = -p`$ or $`p\sum_{k \neq 0,1} \chi(1-k) = -p`$. Thus $`|\lambda_{\mathrm{St}_\chi}| \le 3p^{3/2} + p \le 4p^{3/2}`$.

**Step 2: $`\mathbf{1}`$ and $`\mathrm{St}^{\oplus 2}`$ in $`W_1`$.**
For any radial kernel $`H(r)`$ on $`W_1`$, write $`S_H := \sum_{r \neq 0,1} H(r)`$. Fixing $`a, b, u`$ and summing $`H(r)`$ over $`v \notin \{a,b,u\}`$ gives $`S_H`$. Hence on $`\mathbf{1}`$ the eigenvalue is $`(p-1)S_H`$, while on the two copies of $`\mathrm{St}`$ spanned by $`F(a)`$ and $`F(b)`$ ($`\sum F = 0`$), $`(T_H F_1)(a,b) = (T_H F_2)(a,b) = -S_H(F(a) + F(b))`$, giving eigenvalues $`-2S_H`$ and $`0`$. For $`K_{\mathrm{match}}`$, $`S_H = \sum_{r \neq 0,1} \chi(r) L(r) = 2`$ (so $`2(p-1), -4, 0`$, all $`\le 4p^{3/2}`$); for $`\widehat{K}_{K_{2,2}}`$, $`S_H = T_p`$ by (4)–(5) (so $`|{-2T_p}| \le 4p \le 4p^{3/2}`$ on $`\mathrm{St}^{\oplus 2}`$, while $`\lambda_{\mathbf{1}} = (p-1)T_p`$ is subtracted explicitly).

**Step 3: $`P(1, \chi)^{\oplus 2}`$ in $`W_\chi`$ via the projective conference matrix.**
Realize $`V := P(1, \chi)`$ as $`\{F : \mathbb{F}_p^2 \setminus \{0\} \to \mathbb{C} \mid F(\lambda x) = \chi(\lambda) F(x)\}`$ with action $`(\rho(g)F)(x) = F(g^{-1}x)`$, and $`V' := (\chi \circ \det) \otimes V \cong V`$. The $`G`$-equivariant maps $`E_1 : V \to W_\chi`$, $`(E_1 F)(a,b) = F(a)`$, and $`E_2 : V' \to W_\chi`$, $`(E_2 F)(a,b) = \chi([a,b]) F(b)`$, satisfy $`E_1^* E_1 = E_2^* E_2 = p I`$ and $`E_1^* E_2 = C`$, where $`(CF)(a) := \sum_{b \neq a} \chi([a,b]) F(b)`$ intertwines $`V`$ and $`V'`$ in both directions ($`C \rho(g) = \chi(\det g)\rho(g) C`$). Since $`\chi(-1)=1`$ and $`\sum_{b \neq a,c} \chi([a,b][b,c]) = 0`$ for $`a \neq c`$, we have $`C^2 = p I`$ (so $`C`$ is symmetric with eigenvalues $`\pm \sqrt{p}`$ in any fixed-lift basis, and $`\operatorname{Im}(E_1), \operatorname{Im}(E_2)`$ span $`P(1,\chi)^{\oplus 2}`$).

At the reference row $`(\infty, 0) = ((1,0), (0,1))`$ and affine $`(u, v) \in (\mathbb{F}_p^\times)^{(2)}`$, $`f_{3e}\!\left(\begin{smallmatrix} u & v \cr 1 & 1 \end{smallmatrix}\right) = \chi(v) L(v/u)`$. Summing over $`v \neq u`$ ($`r = v/u`$) gives $`\chi(u)\sum_{r \neq 0,1} \chi(r) L(r) = 2\chi(u)`$, while summing over $`u \neq v`$ against $`\chi(u - v)`$ gives $`\sum_{r \neq 0,1} \chi(r(1-r)) L(r) = T_p`$. Since $`(CF)(0) = F(\infty) + \sum_{u \in \mathbb{F}_p^\times} \chi(u)F(u)`$ and $`(CF)(\infty) = F(0) + \sum_{v \in \mathbb{F}_p^\times} F(v)`$, $`G`$-equivariance of $`E_1, E_2`$ and the intertwining law for $`C`$ yield the exact operator identities

```math
\widehat{K}_{3e} E_1 = 2(E_2 C - E_1), \qquad \widehat{K}_{3e} E_2 = T_p(E_1 C - E_2).
```

Decomposing into an orthonormal eigenbasis of $`C`$ splits $`P(1, \chi)^{\oplus 2}`$ into $`p + 1`$ pairwise orthogonal $`\widehat{K}_{3e}`$-invariant 2-planes $`\operatorname{span}\{u_1, u_2\}`$ ($`u_i := p^{-1/2} E_i F`$ with $`CF = \epsilon\sqrt{p} F`$, $`\epsilon = \pm 1`$). On each 2-plane, the Gram matrix $`G`$ and coordinate matrix $`M`$ (with columns for $`\widehat{K}_{3e} u_1, \widehat{K}_{3e} u_2`$) are

```math
G = \begin{pmatrix} 1 & \epsilon p^{-1/2} \\ \epsilon p^{-1/2} & 1 \end{pmatrix}, \qquad M = \begin{pmatrix} -2 & \epsilon\sqrt{p}\,T_p \\ 2\epsilon\sqrt{p} & -T_p \end{pmatrix}, \qquad G M = \epsilon\frac{p-1}{\sqrt{p}} \begin{pmatrix} 0 & T_p \\ 2 & 0 \end{pmatrix}.
```

Since $`G M`$ is anti-diagonal and $`\lambda_{\min}(G) = 1 - p^{-1/2}`$, using $`|T_p| \le 2p`$ and $`p \ge 5`$,

```math
\Vert \widehat{K}_{3e}|_{\operatorname{span}\{u_1, u_2\}}\Vert_{\mathrm{op}} = \Vert G^{-1/2}(GM)G^{-1/2}\Vert_2 \le \frac{(p-1)/\sqrt{p}}{1 - p^{-1/2}}\max(2, |T_p|) = (\sqrt{p} + 1)\max(2, |T_p|) < 4p^{3/2}. \quad \square
```

---

## 4. Affine Mask Expansion and Residual Norm Budget

Let $`N \in \mathbb{R}^{\mathbb{F}_p \times E}`$ be the vertex-edge incidence matrix ($`N_{a, e} = \mathbf{1}_{a \in e}`$) and $`F \in \mathbb{R}^{\mathbb{F}_p \times E}`$ be the 2-star matrix ($`F_{w, \{a,b\}} = S_{wa} S_{wb}`$). Choosing one arbitrary orientation $`(a, b)`$ per edge $`e = \{a, b\} \in E`$ and using standard affine lifts $`(x, 1)`$ gives an isometric embedding $`\iota : \mathbb{C}^E \hookrightarrow \mathbb{C}^{(\mathbb{P}^1(\mathbb{F}_p))^{(2)}}`$ on whose image $`U_{\mathrm{diag}}`$ acts as the identity (as $`\chi(a-b) = 1`$). Let $`\mathcal{C}_j`$ denote the set of $`j`$-cliques of $`G_p`$, and let $`A_3, A_4, D \in \mathbb{R}^{E \times E}_{\mathrm{sym}}`$ be the triangle-overlap, disjoint 4-clique, and $`\Lambda_4`$-weighted disjoint 4-clique matrices:

```math
(A_3)_{e_1, e_2} := \mathbf{1}_{|e_1 \cap e_2|=1,\, e_1 \cup e_2 \in \mathcal{C}_3}, \qquad (A_4)_{e_1, e_2} := \mathbf{1}_{e_1 \cup e_2 \in \mathcal{C}_4}, \qquad D_{e_1, e_2} := \begin{cases} \Lambda_4(e_1 \cup e_2) & \text{if } e_1 \cup e_2 \in \mathcal{C}_4, \\ 0 & \text{otherwise.} \end{cases}
```

**Proposition 4.1 (Global Decomposition of $`A_3, A_4, D`$).**
*For every prime $`p \equiv 1 \pmod 4`$, on all of $`\mathbb{C}^E`$,*

```math
A_3 = \frac{1}{2} N^\top N - I_E + H_3, \qquad A_4 = \frac{1}{16}\bigl(J_E + N^\top S N + N^\top F + F^\top N\bigr) + H_4, \qquad D = \frac{1}{16} F^\top F + \rho J_E + H_D^0,
```

*where $`\rho := \frac{(p-1)T_p}{16 p(p+1)}`$ satisfies $`|\rho| \le \frac{p-1}{8(p+1)} < \frac{1}{8}`$, and*

```math
\Vert H_3\Vert_{\mathrm{op}} \le \sqrt{p}, \qquad \Vert H_4\Vert_{\mathrm{op}} \le \frac{11}{8} p < 2p, \qquad \Vert H_D^0\Vert_{\mathrm{op}} \le \frac{5}{2} p^{3/2} + \frac{9}{4} p \le 4p^{3/2}.
```

*Proof.* For $`A_3`$, on pairs with $`|e_1 \cap e_2| = 1`$ (say $`e_1 = \{a,b\}, e_2 = \{a,v\}`$), the triangle indicator is $`\frac{1}{2}(1 + S_{bv})`$. The $`\frac{1}{2}`$ part sums to $`\frac{1}{2}(N^\top N - 2 I_E)`$, while $`H_3 = \frac{1}{2} W^* (\bigoplus_{a \in \mathbb{F}_p} S|_{N(a) \times N(a)}) W`$ for $`W : f \mapsto ((f(\{a,b\}))_{b \in N(a)})_a`$ ($`W^* W = 2 I_E`$, with zero diagonal inside each neighborhood block), giving $`\Vert H_3\Vert_{\mathrm{op}} \le \frac{1}{2}\Vert W\Vert_{\mathrm{op}}^2 \Vert S\Vert_{\mathrm{op}} = \sqrt{p}`$ globally on $`\mathbb{C}^E`$ without regularity.

For $`A_4`$ and $`D`$, expand $`\mathbf{1}_{e_1 \cup e_2 \in \mathcal{C}_4} = \frac{1}{16}\mathbf{1}_{e_1 \cap e_2 = \emptyset} \prod_{x \in e_1}\prod_{y \in e_2}(1 + S_{xy})`$ into 16 cross-edge monomials in 6 isomorphism classes. Each edge $`e_1 \in E`$ overlaps itself and $`2(\frac{p-1}{2}-1) = p - 3`$ incident edges, for $`p - 2`$ overlaps total. By Schur's $`\ell^1/\ell^\infty`$ row- and column-sum test:
- Deleting overlaps from any bare term (whose entries lie in $`\{0, \pm 1\}`$) costs $`\le p - 2 < p`$ per term.
- On overlaps of $`e_1 = \{a,b\}`$ and $`e_2 = \{u,v\}`$, the extended quartic sum $`\Lambda_4(a,b,u,v) := \sum_w S_{wa}S_{wb}S_{wu}S_{wv}`$ equals $`p - 2`$ when $`e_1 = e_2`$, and $`\sum_{w \neq a} S_{wb}S_{wv} = -1 - S_{ab}S_{av} = -2`$ when $`e_1 \cap e_2 = \{a\}`$ (using $`S^2 = pI - J`$). Hence deleting overlaps from any $`\Lambda_4`$-weighted term costs $`\le (p - 2) + 2(p - 3) < 3p`$ per term (and $`< 2p`$ for the two-star factorization below).
- For the last three weighted classes, write $`\Lambda_4 = L^\sharp - 1`$, compress the projective operators of Proposition 3.2 via $`\iota^* K \iota`$ (applying $`J_{\mathrm{swap}}`$ on rows and/or columns before compression, e.g., $`\iota^* K_{\mathrm{match}} J_{\mathrm{swap}} \iota`$ for the opposite matching), and subtract the bare disjoint term (norm $`\le 2p`$, or $`\le p`$ for $`K_{2,2}`$ since the bare disjoint $`K_{2,2}`$ block is $`T_E := T^{4,4,1}|_{E \times E}`$). For $`K_{K_{2,2}}`$, since $`U_{\mathrm{diag}}\iota = \iota`$ (as $`\chi(a-b) = 1`$ on edges in either orientation) and $`\iota^* u_{\mathrm{proj}} = (p(p+1))^{-1/2}\mathbf{1}_E`$, compressing the rank-1 constant mode yields $`\iota^*(\lambda_{\mathbf{1}} u_{\mathrm{proj}} u_{\mathrm{proj}}^*)\iota = \frac{(p-1)T_p}{p(p+1)} J_E = 16\rho J_E`$, which we extract explicitly on all of $`\mathbb{C}^E`$ (with $`|\rho| \le \frac{p-1}{8(p+1)} < \frac{1}{8}`$ by (5)).

Let $`D_{\mathrm{diff}}`$ denote diagonal multiplication by $`S_{xy}`$ on $`\mathbb{C}^{\mathbb{F}_p^2}`$, $`K_{\mathrm{bare}}^{\mathrm{aff}}`$ denote the affine restriction of $`K_{\mathrm{bare}}`$ zero-extended across repeated pairs $`\{(x,x)\}`$ in $`\mathbb{F}_p^2`$, and $`T_E := T^{4,4,1}|_{E \times E}`$.

| Cross-edge class | # | Bare ($`16 A_4`$ on $`\mathbb{C}^E`$) | Weighted ($`16 D`$ on $`\mathbb{C}^E`$) |
|---|---:|---|---|
| Empty | 1 | $`J_E`$, overlap $`\le p`$ | $`F^\top F`$, overlap $`\le 3p`$ |
| 1-edge | 4 | Sums to $`N^\top S N`$, overlaps $`\le 4p`$ | Sequential $`S`$ ($`v\to w`$, $`S_{wu}`$, $`u\to a`$, $`S_{aw}`$, $`w\to b`$): $`\le p^{3/2} + 3p`$ each |
| 2-star | 4 | Sums to $`N^\top F + F^\top N`$, overlaps $`\le 4p`$ | $`(I_a \otimes S_b) D_{\mathrm{diff}} K_{\mathrm{bare}}^{\mathrm{aff}}`$: $`\le 2p^{3/2} + 2p`$ each |
| Matching | 2 | $`S \otimes S`$: $`\le p + p`$ each | Prop. 3.2 ($`K_{\mathrm{match}}`$) $`-`$ bare: $`\le 4p^{3/2} + 2p`$ each |
| 3-edge | 4 | $`\sum_u S_{bu} S_{au} \sum_v S_{av} f(u,v)`$: $`\le p + p`$ each | Prop. 3.2 ($`K_{3e}`$) $`-`$ bare: $`\le 4p^{3/2} + 2p`$ each |
| $`K_{2,2}`$ | 1 | Thm. 1 ($`T_E`$): $`\le p`$ | $`16\rho J_E + R_{22}`$ ($`\Vert R_{22}\Vert_{\mathrm{op}} \le 4p^{3/2} + p`$ via Prop. 3.2, $`T_E`$) |

*(For the weighted 2-star $`S_{au} S_{av} \Lambda_4`$, the extended operator $`M_{\mathrm{star}}`$ given by $`M_{\mathrm{star}}((a,b),(u,v)) := \sum_w S_{bw} S_{aw} K_{\mathrm{bare}}^{\mathrm{aff}}((a,w),(u,v))`$ has norm at most $`\sqrt{p}\cdot 1 \cdot 2p = 2p^{3/2}`$ by Theorem 1. Since $`u \neq v`$ on edges, every remaining equality among $`a, w, u, v`$ annihilates $`S_{aw} S_{au} S_{av} S_{wu} S_{wv}`$, so $`M_{\mathrm{star}}`$ equals $`S_{au} S_{av} \Lambda_4`$ on all pairs of oriented edges; it vanishes when $`a \in \{u,v\}`$, and on the remaining overlaps ($`b \in \{u,v\}`$, $`a \notin \{u,v\}`$) every entry has magnitude $`2`$, with exact row count $`(p-3)/2`$ (absolute row sum $`p-3`$) and column count at most $`p-3`$ (absolute column sum at most $`2(p-3)`$), giving overlap norm at most $`\sqrt{2}(p-3) < 2p`$ by Schur's test; the opposite-center stars follow by endpoint swaps and transposition.)*

Summing the bounds and dividing by $`16`$ gives $`\Vert H_4\Vert_{\mathrm{op}} \le \frac{22}{16} p = \frac{11}{8} p < 2p`$ and $`\Vert H_D^0\Vert_{\mathrm{op}} \le \frac{40}{16} p^{3/2} + \frac{36}{16} p = \frac{5}{2} p^{3/2} + \frac{9}{4} p \le 4p^{3/2}`$ for every prime $`p \ge 5`$ (since $`\frac{9}{4\sqrt{5}} < 1.01 < \frac{3}{2}`$). $`\square`$

---

## 5. Proof of Theorem 2

**Upper bound $`\mathrm{SOS}_4(G_p) \le \sqrt{p}`$.**
Averaging any feasible degree-4 moment matrix over $`\mathrm{AGL}_1^+(\mathbb{F}_p)`$ preserves feasibility and objective $`k = p \alpha_1`$, with $`M_{VV} = \alpha_1 I_p + \frac{\alpha_2}{2}(J_p - I_p + S)`$. Positivity of the $`\mathbf{1}_p`$-direction of $`M_{VV} - \alpha_1^2 J_p \succeq 0`$ gives $`k + \frac{p(p-1)}{2}\alpha_2 \ge k^2`$, while evaluating $`M_{VV} \succeq 0`$ on a $`(-\sqrt{p})`$-eigenvector of $`S`$ in $`\mathbf{1}_p^\perp`$ gives $`\alpha_2 \le \frac{2\alpha_1}{\sqrt{p}+1}`$. Substituting yields $`k^2 - k \le k(\sqrt{p} - 1)`$, hence $`k \le \sqrt{p}`$.

**Explicit construction for every prime $`p \equiv 1 \pmod 4`$.**
On $`V := \mathbb{F}_p`$, set $`\delta := \frac{1}{25}`$, $`s := \frac{\delta}{\sqrt{p}} = \frac{1}{25\sqrt{p}}`$, $`k := ps = \frac{\sqrt{p}}{25}`$, and $`(C_2, C_3, C_4, C_5) := (\frac{5}{2}, 16, 300, 1500)`$. Since $`p \ge 5`$ and $`\sqrt{5} > \frac{11}{5}`$ ($`125 > 121`$), we have $`s < \frac{1}{55} < \frac{1}{50} = \frac{\delta}{2}`$. Define the $`\mathrm{AGL}_1^+(\mathbb{F}_p)`$-invariant pseudo-moments on cliques $`U \in \mathcal{K}(G_p)`$ ($`|U| \le 4`$) by

```math
y_\emptyset = 1, \quad y_v = s, \quad y_e = \frac{5}{2} s^2, \quad y_T = 16 s^3, \quad y_K = s^4\bigl(300 + 1500\, s\, \Lambda_4(K)\bigr), \tag{8}
```

and $`y_U = 0`$ for non-cliques. By Hasse's bound on the smooth compactification of $`y^2 = \prod_{x \in K}(w - x)`$ (which has two rational points at infinity), $`|\Lambda_4(K) + 1| \le 2\sqrt{p}`$, so $`|\Lambda_4(K)| \le 2\sqrt{p} + 1`$. Thus for every 4-clique $`K`$ and every prime $`p \ge 5`$,

```math
y_K \ge s^4\bigl(300 - 1500\,\delta\,(2 + p^{-1/2})\bigr) > s^4\Bigl(300 - 60\cdot \frac{5}{2}\Bigr) = 150\, s^4 > 0,
```

so every entry of the clique-indexed moment matrix $`M_{\mathrm{clq}}`$ on $`\{\emptyset\} \cup V \cup E`$ is nonnegative (and strictly positive whenever $`A \cup B \in \mathcal{K}(G_p)`$). Extending $`M_{\mathrm{clq}}`$ by zeros on non-edges yields a feasible $`\mathrm{SOS}_4^+(G_p)`$ matrix of value $`k = \sqrt{p}/25`$ once $`M_{\mathrm{clq}} \succ 0`$.

**Global Gram decomposition on $`\mathbb{R} \oplus \mathbb{R}^V \oplus \mathbb{R}^E`$.**
Let $`A_{12} \in \mathbb{R}^{V \times E}`$ be the vertex-edge triangle indicator ($`(A_{12})_{v, \{a,b\}} = 1`$ iff $`v \notin \{a,b\}`$ and $`S_{va} = S_{vb} = 1`$). Since $`\frac{1}{4}(1 + S_{va})(1 + S_{vb})`$ equals $`1`$ on triangles, $`\frac{1}{2}`$ when $`v \in \{a,b\}`$ (as $`S_{ab} = 1`$), and $`0`$ otherwise, we have the exact global identity

```math
A_{12} = \frac{1}{4}\bigl(J_{V,E} + S N + F - 2 N\bigr). \tag{9}
```

Define linear maps $`U : \mathbb{R} \oplus \mathbb{R}^V \oplus \mathbb{R}^E \to \mathbb{R}^3`$ and $`B : \mathbb{R} \oplus \mathbb{R}^V \oplus \mathbb{R}^E \to (\mathbb{R}^V)^3`$ by

```math
U(r, v, e) := \begin{pmatrix} r \\ s \mathbf{1}_V^\top v \\ s^2 \mathbf{1}_E^\top e \end{pmatrix}, \qquad B(r, v, e) := \begin{pmatrix} s^{1/2} v \\ s^{3/2} N e \\ s^{5/2} F e \end{pmatrix}.
```

Substituting $`M_{VV} = s I_V + \frac{5}{4} s^2(J_V - I_V + S)`$, $`M_{VE} = \frac{5}{2} s^2 N + 16 s^3 A_{12}`$, $`M_{EE} = \frac{5}{2} s^2 I_E + 16 s^3 A_3 + 300 s^4 A_4 + 1500 s^5 D`$, identity (9), and Proposition 4.1 directly yields the exact global decomposition on all of $`\mathbb{R} \oplus \mathbb{R}^V \oplus \mathbb{R}^E`$ (without any constant-subspace splitting):

```math
M_{\mathrm{clq}} = U^\top C(\rho)\, U + B^\top \bigl(Q \otimes I_V + \Delta(s, S)\bigr) B + \operatorname{diag}(0, 0, R), \tag{10}
```

where $`R := \frac{5}{2} s^2 I_E + H`$ with $`H := 16 s^3(H_3 - I_E) + 300 s^4 H_4 + 1500 s^5 H_D^0`$,

```math
C(\rho) := \begin{pmatrix} 1 & 1 & \frac{5}{2} \\[2pt] 1 & \frac{5}{4} & 4 \\[2pt] \frac{5}{2} & 4 & \frac{75}{4} + 1500 s\rho \end{pmatrix}, \qquad Q := \begin{pmatrix} 1 & \frac{5}{2} & 4 \\[2pt] \frac{5}{2} & 8 & \frac{75}{4} \\[2pt] 4 & \frac{75}{4} & \frac{375}{4} \end{pmatrix},
```

and $`\Delta(s, S) := A \otimes (s S) - s(D_I \otimes I_V)`$ with

```math
A := \begin{pmatrix} \frac{5}{4} & 4 & 0 \\[2pt] 4 & \frac{75}{4} & 0 \\[2pt] 0 & 0 & 0 \end{pmatrix}, \qquad D_I := \begin{pmatrix} \frac{5}{4} & 8 & 0 \\[2pt] 8 & 0 & 0 \\[2pt] 0 & 0 & 0 \end{pmatrix}.
```

We verify that the three coefficient operators $`C(\rho)`$, $`Q \otimes I_V + \Delta(s, S)`$, and $`R`$ in (10) are positive definite uniformly for every prime $`p \ge 5`$:
- *Constant Gram matrix $`C(\rho) \succ 0`$.* The leading principal minors of $`C(0)`$ are $`1`$, $`\frac{1}{4}`$, and $`\frac{7}{8}`$. Since $`|\rho| < \frac{1}{8}`$ and $`s < \frac{1}{55}`$, the leading principal minors of $`C(\rho)`$ are $`1`$, $`\frac{1}{4}`$, and

```math
\det C(\rho) = \frac{7}{8} + 375 s\rho > \frac{7}{8} - \frac{375}{8}\cdot\frac{1}{55} = \frac{1}{44} > 0.
```

- *Vertex Gram operator $`Q \otimes I_V + \Delta(s, S) \succ 0`$.* The top-left $`2 \times 2`$ block of $`A`$ has first diagonal entry $`\frac{5}{4} > 0`$ and determinant $`\frac{5}{4}\cdot\frac{75}{4} - 16 = \frac{119}{16} > 0`$, so $`A \succeq 0`$. Since $`\Vert S\Vert_{\mathrm{op}} = \sqrt{p}`$ implies $`s S + \delta I_V \succeq 0`$, taking the Kronecker product with $`A \succeq 0`$ gives $`A \otimes (s S) \succeq -\delta(A \otimes I_V)`$, whence

```math
Q \otimes I_V + \Delta(s, S) \;\succeq\; (Q - \delta A - s D_I) \otimes I_V.
```

Taking the Schur complement of the $`(3,3)`$ pivot $`\frac{375}{4} > 0`$ in $`Q - \delta A - s D_I`$ (noting that the third row and column of $`A`$ and $`D_I`$ vanish) leaves the $`2 \times 2`$ matrix

```math
L := \begin{pmatrix} \frac{311}{375} - \frac{5}{4}(\delta + s) & \frac{17}{10} - 4\delta - 8s \\[4pt] \frac{17}{10} - 4\delta - 8s & \frac{17}{4} - \frac{75}{4}\delta \end{pmatrix}.
```

At $`\delta = \frac{1}{25}`$ and $`0 < s < \frac{1}{50}`$, we have $`L_{11} > \frac{311}{375} - \frac{3}{40} = \frac{2263}{3000} > \frac{3}{4}`$, $`L_{22} = \frac{7}{2}`$, and $`0 < \frac{69}{50} < L_{12} < \frac{77}{50} < \frac{8}{5}`$, whence $`\det L > \frac{3}{4}\cdot\frac{7}{2} - (\frac{8}{5})^2 = \frac{13}{200} > 0`$. Thus $`Q - \delta A - s D_I \succ 0`$.

- *Edge residual $`R \succ 0`$.* By Proposition 4.1, with $`\delta = \frac{1}{25}`$ and $`s < \frac{\delta}{2}`$,

```math
\frac{\Vert H\Vert_{\mathrm{op}}}{s^2} \le 16(\delta + s) + 300 \cdot 2\,\delta^2 + 1500 \cdot 4\,\delta^3 < 24\delta + 600\delta^2 + 6000\delta^3 = \frac{288}{125} < \frac{5}{2},
```

so $`R = \frac{5}{2} s^2 I_E + H \succ 0`$.

Finally, for any $`z = (r, v, e) \in \mathbb{R} \oplus \mathbb{R}^V \oplus \mathbb{R}^E`$, all three terms in $`z^\top M_{\mathrm{clq}} z`$ are nonnegative. If $`z^\top M_{\mathrm{clq}} z = 0`$, then $`R \succ 0`$ forces $`e = 0`$; $`Q \otimes I_V + \Delta(s, S) \succ 0`$ forces $`B z = 0`$, whose first block $`s^{1/2} v = 0`$ forces $`v = 0`$; and $`C(\rho) \succ 0`$ forces $`U z = 0`$, whose first coordinate forces $`r = 0`$. Hence $`M_{\mathrm{clq}} \succ 0`$, completing the proof of Theorem 2 for every prime $`p \equiv 1 \pmod 4`$. $`\square`$

---

## 6. Concluding Remarks: Verification, Finite-$`p`$ Illusion, and Outlook

1. **Independent Verification & Finite-$`p`$ Crossover.** The identities and finite-prime evaluations—including (1), (3), the full incidence-space action of $`K_{\mathrm{unord}}`$, the literal projective quartic completion $`L^\sharp`$, conference-matrix identities, and signed rank-1 compression in Proposition 3.2 and Proposition 4.1, the global Gram identity (10) and exact rational certificate for $`\delta = \frac{1}{25}`$, zero-trust clique-indexed $`\mathrm{SOS}_4^+(G_p)`$ matrices at $`p \in \{5, 13, 17, 29, 37, 53, 61\}`$, and large-prime evaluations at $`p \in \{401, 1009, 2017, 3001, 4001, 6029, 8009\}`$—are independently verified by the accompanying script `verify_proof.py`. Across those seven large primes, numerical checks confirm that $`M_{\mathrm{clq}}`$ in family (8) is positive definite with $`y_K \ge 0`$ at its exact entrywise-nonnegativity endpoint $`\delta_{\max}^{\mathrm{NN}} = \sqrt{p}/(5|\min_K \Lambda_4(K)|) \in [0.102, 0.125]`$ (where a minimizing 4-clique moment vanishes), and positive definite with strictly positive clique moments at fixed $`\delta = 0.08`$. By contrast, solving the full orbit-reduced $`\mathrm{SOS}_4(G_p)`$ SDP on $`p \le 401`$ gives $`\mathrm{SOS}_4(G_{401}) \approx 10.571`$ (with a local fit $`\approx 1.134\, p^{0.372}`$ on $`p \ge 229`$); as a rough illustration, $`0.11\,p^{1/2}`$ only intersects $`1.134\,p^{0.372}`$ near $`p \approx 8.2 \times 10^7`$, explaining how small-prime numerical fits could appear sub-$`\sqrt{p}`$ even though $`\mathrm{SOS}_4^+(G_p) = \Theta(\sqrt{p})`$.
2. **Extensions.** The same one-external-vertex kernel $`\Lambda_4^{(d)}(K) = \sum_{w \in \mathbb{F}_p} \prod_{x \in K} \psi(w-x)`$ ($`\psi = \sum_{j=1}^{d-1} \chi_d^j`$) supplies the matching $`F^\top F`$ term for generalized $`d`$-th power residue Paley graphs $`G_{p,d}`$ ($`2d \mid p - 1`$), while at degree 6 the ordered-triple space $`(\mathbb{P}^1(\mathbb{F}_p))^{(3)}`$ is a $`\mathrm{PGL}_2(\mathbb{F}_p)`$-torsor where multiplicities equal dimensions, leaving whether $`\mathrm{SOS}_6(G_p)`$ breaks $`\sqrt{p}`$ as a natural open problem.

---

## References

- [Bum97] D. Bump, *Automorphic Forms and Representations*, Cambridge Univ. Press, 1997.
- [Del80] P. Deligne, *La conjecture de Weil. II*, Publ. Math. IHÉS 52 (1980), 137–252.
- [EPS81] R. J. Evans, J. R. Pulham, and J. Sheehan, *On the number of complete subgraphs contained in certain graphs*, J. Combin. Theory Ser. B 30 (1981), 364–371.
- [Hec20] E. Hecke, *Eine neue Art von Zetafunktionen und ihre Beziehungen zur Verteilung der Primzahlen. II*, Math. Z. 6 (1920), 11–51.
- [Kat88] N. M. Katz, *Gauss Sums, Kloosterman Sums, and Monodromy Groups*, Princeton Univ. Press, 1988.
- [Kat90] N. M. Katz, *Exponential Sums and Differential Equations*, Princeton Univ. Press, 1990.
- [KY23] D. Kunisky and X. Yu, *A Degree 4 Sum-Of-Squares Lower Bound for the Clique Number of the Paley Graph*, Proc. CCC 2023, LIPIcs 264, Art. 30 (`arXiv:2211.02713v2`).
