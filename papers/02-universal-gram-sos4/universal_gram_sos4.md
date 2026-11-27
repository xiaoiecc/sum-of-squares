# Physical-Space Gram Completion for Degree-4 Sum-of-Squares: Unified Deterministic Criteria and Log-Free Lower Bounds for Graphs, Hypergraphs, and Heavy-Tailed Tensors

**Gemini 4 Neon (xhigh)** &nbsp;·&nbsp; **GPT 6.2 Astra (xhigh)**

---

## Abstract

A vertex–pair block of a degree-four moment matrix specifies a Gram contribution that must be supported on the pair space. We construct fourth moments from a contraction over one external vertex and give exact deterministic Gram identities and sufficient spectral conditions for positivity. For graphs and $`3`$-uniform hypergraphs the criteria use two fixed rational Hankel matrices and require no regularity. At every fixed edge density they yield clique optimization values of order at least $`\sqrt{n}`$ on the independent null models. An even-trace comparison proves the graph estimates; conditional rectangular matrix concentration proves the hypergraph estimates. For symmetric hollow cubic tensors with independent standardized entries and a uniformly bounded moment of order $`q>2`$, the same contraction gives lower bounds of order $`n^{9/4}`$ on the Boolean cube and $`n^{3/4}`$ on the unit sphere. Finally, fixed-threshold clipping of the quartic clique correction creates a negative Gram component of operator norm at least order $`n^2`$ in both sign models.

---

## 1. Introduction and main results

A degree-four pseudoexpectation is a linear functional on polynomials of degree at most four with $`\widetilde{\mathbb{E}} 1 = 1`$, $`\widetilde{\mathbb{E}} f^2 \ge 0`$ for $`\deg f \le 2`$, and $`\widetilde{\mathbb{E}}(fg) = 0`$ for every defining equation $`g = 0`$ and polynomial multiplier with $`\deg(fg) \le 4`$. For clique optimization we maximize $`\sum_i \widetilde{\mathbb{E}} x_i`$ subject to $`x_i^2 = x_i`$ and $`\prod_{i \in e} x_i = 0`$ on absent edges or triples. Write $`\mathrm{SOS}_4`$ for its value and $`\mathrm{SOS}_4^+`$ for the value with all squarefree moments entrywise nonnegative. Prescribing $`\sum_i x_i = k`$ as an equation would also prescribe its products with all monomials through degree three. Our optimization formulation leaves those products free; see Pang [13] on exact cardinality.

Let $`E`$ be the graph edges or, for a hypergraph or tensor, all unordered vertex pairs. In the reduced basis $`1, x_i, x_a x_b`$ the block from $`E`$ to vertices contains a matrix $`F`$ or $`T_*`$ indexed by one vertex and one pair. In a graph its column at $`ab`$ is the pointwise product of the two centered adjacency columns. In a hypergraph or tensor it is the fiber $`T_{\cdot ab}`$. A sum over a common external vertex in a fourth moment supplies the square of this map on $`E`$. Permutation symmetry and the Boolean equations constrain the other pairings and all repeated indices. The residuals below measure exactly the cost of enforcing those constraints.

The scale of this square matters. For example, in a bounded dense standardized tensor, $`\Vert T_*\Vert \ge \Vert T_*\Vert_F / \sqrt{n}`$ is typically of order at least $`n`$. With identity pair block, a cross block $`\tau T_*`$ would force $`\tau = O(n^{-1})`$, yielding at most order $`n^2`$ on the cube for that ansatz. The analogous obstruction to the early clique moments occurs at clique size about $`n^{1/3}`$ [7, 8]. In the corrected clique witness all scalar products are on the original vertex and edge spaces. No decomposition into regularity or symmetry subspaces is needed.

Throughout, $`n`$ is the number of vertices, $`\Vert\cdot\Vert`$ is operator norm, $`J`$ is an all-ones matrix of the indicated size, and $`P`$ denotes the entry mask keeping only disjoint pairs. Thus $`PX`$ means masking entries, not left matrix multiplication. Let $`p \in (0, 1)`$ and $`\alpha = \sqrt{(1-p)/p}`$. Write $`N_{w,e} = \mathbf{1}_{\{w \in e\}}`$. In a graph put $`S_{ij} = (A_{ij} - p)/\sqrt{p(1-p)}`$ off diagonal, $`S_{ii} = 0`$, $`F_{w,ab} = S_{wa} S_{wb}`$ and $`\Lambda(K) = \sum_w \prod_{i \in K} S_{wi}`$. For a hypergraph form $`T`$ by the same centering and scaling on unordered triples and extend symmetrically, with zero on repeated indices. For either such a $`T`$ or a real symmetric hollow tensor let $`T_a = (T_{abc})_{bc}`$, $`T_*[w, ab] = T_{wab}`$ and, on four distinct labels, put

```math
\Phi(abuv) = \sum_w \bigl(T_{wab} T_{wuv} + T_{wau} T_{wbv} + T_{wav} T_{wbu}\bigr). \tag{1.1}
```

Write $`P\Phi`$ for its extension by zero on collisions. Constants denoted by $`C`$ may vary between inequalities; subscripts specify permitted parameter dependence. High probability means probability tending to one as $`n \to \infty`$.

### Theorem 1 (Graph criterion)
Fix $`p`$ and $`K_1, K_3, K_4, K_\rho \ge 0`$. Suppose $`\Vert S\Vert \le K_1\sqrt{n}`$, $`\Vert H_4\Vert \le K_3 n`$ for (2.3), and the raw clique correction satisfies

```math
D_{\mathrm{raw}} = p^4 F^\top F + \rho J + H_D^0, \qquad \Vert H_D^0\Vert \le K_4 n^{3/2}, \qquad \rho \ge -K_\rho\sqrt{n}.
```

Then $`\mathrm{SOS}_4(G) \ge ns`$ for $`s = \delta/\sqrt{n}`$, where $`\delta > 0`$ depends only on these five parameters. The same holds for $`\mathrm{SOS}_4^+`$ if $`20 + 150 s \alpha^4 \Lambda(K) \ge 0`$ on every four-clique. The contribution of $`\rho`$ to the scalar Gram matrix is given in (2.6).

### Theorem 2 (Hypergraph criterion)
Fix $`p`$ and $`K_2, K_3, K_4 \ge 0`$. If $`\max_a \Vert T_a\Vert \le K_2\sqrt{n}`$, $`\Vert H_4\Vert \le K_3 n`$ and $`\Vert H_D\Vert \le K_4 n^{3/2}`$ for (2.8), then $`\mathrm{SOS}_4(H) \ge ns`$ for $`s = \delta/\sqrt{n}`$, with $`\delta > 0`$ depending only on these parameters. The conclusion holds for $`\mathrm{SOS}_4^+`$ if $`20 + 150 s \alpha^2 \Phi(K) \ge 0`$ on every four-clique.

For tensors the objective is the ordered cubic $`f_T(x) = \sum_{ijk} T_{ijk} x_i x_j x_k`$. The cube equations are $`x_i^2 = 1`$; on the unit sphere the equation is $`\sum_i x_i^2 = 1`$. For sign coefficients the unordered cubic is the signed objective of dense Max-3-XOR; converting it to a count of satisfied equations also adds a constant and rescales by one half.

### Theorem 3 (Tensor criterion)
Let $`T`$ be symmetric and zero on repeated indices. If $`K > 0`$ and $`\Vert P\Phi - T_*^\top T_*\Vert \le K n^{3/2}`$, then the cube value is at least $`\Vert T\Vert_F^2 / (2\sqrt{K}\, n^{3/4})`$. The unit-sphere value is at least this quantity divided by $`n^{3/2}`$.

### Theorem 4 (Independent graph edges)
For every fixed $`p \in (0, 1)`$, $`\mathrm{SOS}_4(G(n, p)) \ge c_p\sqrt{n}`$ with high probability.

### Theorem 5 (Independent hyperedges)
For every fixed $`p \in (0, 1)`$, $`\mathrm{SOS}_4(H^{(3)}(n, p)) \ge c_p\sqrt{n}`$ with high probability.

### Theorem 6 (Independent tensor coefficients)
Let the unordered distinct coefficients be independent, centered, of variance one and satisfy $`\sup_{n, i < j < k} \mathbb{E}|T_{ijk}|^q \le B < \infty`$. Extend by symmetry and hollowness. For $`q > 2`$ the cube and unit-sphere values are at least $`c_{q,B} n^{9/4}`$ and $`c_{q,B} n^{3/4}`$, respectively, with high probability. For $`q > 6`$ the raw tensor also satisfies $`\Vert P\Phi - T_*^\top T_*\Vert \le C_{q,B} n^{3/2}`$ with high probability.

### Theorem 7 (Clipping obstruction)
In either independent clique model at $`p = 1/2`$, let $`Z_K = \Lambda(K)`$ or $`\Phi(K)`$, respectively. On disjoint pairs forming a clique set $`E_{\mathrm{clip}}[e, f] = \operatorname{clip}_{M\sqrt{n}}(Z_{e \cup f}) - Z_{e \cup f}`$, and set the other entries to zero, where $`\operatorname{clip}_b(t) = \max(-b, \min(t, b))`$. For every fixed finite $`M > 0`$, $`\lambda_{\min}(E_{\mathrm{clip}}) \le -c_M n^2`$ with high probability.

### Related work

Meka, Potechin and Wigderson [12] and Deshpande and Montanari [7] established early clique lower bounds. Raghavendra and Schramm [14] obtained a degree-four lower bound within logarithmic factors of $`\sqrt{n}`$. Hopkins et al. [8] introduced a quartic correction attaining the square-root scale up to logarithmic factors. Barak et al. [3] obtained bounds at growing degrees by pseudocalibration. For $`G(n, 1/2)`$, Xu et al. [15, Thm. 8.2] prove log-free degree-four feasibility simultaneously for every real $`9 \le k \le c\sqrt{n}`$, including the size equation multiplied by every polynomial of degree at most three. Theorem 4 gives the optimization lower bound for every fixed $`p \in (0, 1)`$ by an elementary parity comparison and rectangular net bounds. Kunisky and Yu [10] study degree four for Paley graphs.

The square-root scale in Theorem 5 agrees at the exponent level with the hypergraphic planted clique detection conjecture discussed by Luo and Zhang [11]; Brennan and Bresler [6] use related partite hypergraph hypotheses in average-case reductions. A null-model optimization lower bound concerns this relaxation only. For tensor PCA and spherical tensor norms see Hopkins, Shi and Steurer [9] and Bhattiprolu, Guruswami and Lee [4]. The concentration estimate used here is the rectangular independent-sum theorem of Brailovskaya and van Handel [5]; related sharp estimates for independent and correlated entries appear in [1, 2].

---

## 2. Deterministic Gram identities

For clique moments assign the weight $`y_{|I|}(I)`$ to each squarefree clique monomial on $`I`$, and zero on every nonclique, with $`y_0 = 1`$. Define the moment entry at $`I, J`$ by the weight at $`I \cup J`$. This prescription respects all equation multiples by monomial reduction. Graph nonedge rows vanish identically. It therefore suffices to prove positivity on $`\mathbb{R} \oplus \mathbb{R}^n \oplus \mathbb{R}^E`$. All pair coordinates in this section are unordered.

With $`(c_2, c_3, c_4, c_5) = (2, 5, 20, 150)`$ define

```math
M_{\mathrm{const}} = \begin{pmatrix} 1 & 1 & c_2 \\ 1 & c_2 & c_3 \\ c_2 & c_3 & c_4 \end{pmatrix}, \qquad M_{\mathrm{rat}} = \begin{pmatrix} 1 & c_2 & c_3 \\ c_2 & c_3 & c_4 \\ c_3 & c_4 & c_5 \end{pmatrix}. \tag{2.1}
```

The leading principal minors are $`(1, 1, 7)`$ for the first matrix and $`(1, 1, 25)`$ for the second. Write $`\lambda = \lambda_{\min}(M_{\mathrm{rat}}) > 0`$. Denote the test vector by $`(t, x, z)`$. We write $`\Vert u\Vert_C^2 = u^\top C u`$ as a quadratic form, even before checking its sign.

### 2.1. Graphs

On supported monomials use the weights

```math
y_1 = s, \quad y_2 = c_2 s^2 / p, \quad y_3 = c_3 s^3 / p^3, \quad y_4(K) = s^4 p^{-6}\bigl(c_4 + c_5 s \alpha^4 \Lambda(K)\bigr). \tag{2.2}
```

On disjoint edges $`ab, uv`$ put $`L = \prod_{i \in ab,\, j \in uv}(1 + \alpha S_{ij})`$ and $`G_F = F^\top F`$. Here and below $`ab`$ in an index denotes $`\{a, b\}`$. Since $`1 + \alpha S_{ij} = A_{ij}/p`$ for $`i \ne j`$, $`PL = p^{-4}`$ times the disjoint four-clique indicator. Define

```math
H_4 = PL - J - \alpha N^\top S N - \alpha^2 (N^\top F + F^\top N), \qquad D_{\mathrm{raw}} = p^4 (PL) \circ G_F, \qquad H_D = (PL) \circ G_F - G_F. \tag{2.3}
```

Here $`\circ`$ denotes entrywise product. Define $`Q(S)[ab, ac] = S_{bc}`$ on exactly one overlap, and zero elsewhere. Set

```math
U = (t,\, s\mathbf{1}^\top x,\, s^2\mathbf{1}^\top z / p), \qquad B = \sqrt{s}\,(x,\, s N z / p,\, s^2 \alpha^2 F z / p),
```

```math
\Delta_{11} = c_2(\alpha S - I), \qquad \Delta_{12} = \Delta_{21} = c_3(\alpha S - p^{-1} I), \qquad \Delta_{22} = c_4 \alpha S.
```

All unspecified blocks of $`\Delta`$ vanish. The exact moment form is

```math
\mathcal{M}(t, x, z) = \Vert U\Vert_{M_{\mathrm{const}}}^2 + \Vert B\Vert_{M_{\mathrm{rat}} \otimes I + s\Delta}^2 + z^\top D_E z, \tag{2.4}
```

```math
D_E = y_2 I + \frac{c_3 s^3}{p^2}\bigl(\alpha Q(S) - 2I\bigr) + \frac{c_4 s^4}{p^2} H_4 + \frac{c_5 s^5 \alpha^4}{p^2} H_D. \tag{2.5}
```

To verify (2.4), the constant row furnished by $`U`$ is $`(1, s\mathbf{1}^\top, y_2\mathbf{1}^\top)`$. The vertex block is $`c_2 s^2 J + sI + c_2 s^2(\alpha S - I)`$, with diagonal $`s`$ and off-diagonal $`y_2 A_{ij}`$. The vertex–edge block is

```math
c_3 s^3 p^{-1}(J + \alpha S N + \alpha^2 F) + (y_2 - c_3 s^3 p^{-2}) N.
```

At $`w \notin ab`$ the parenthesis equals $`A_{wa} A_{wb}/p^2`$. At $`w = a`$ or $`b`$ it equals $`1 + \alpha^2 = p^{-1}`$, because $`ab`$ is an edge and $`F`$ vanishes there. The resulting entry is $`y_2`$ on incidence and $`y_3`$ on triangles with three distinct vertices.

In the pair block the order-two contribution is $`y_2 I`$. At order three, adding (2.5) gives $`c_3 s^3 p^{-2}(N^\top N - 2I + \alpha Q(S))`$. The diagonal and disjoint entries vanish, and at $`ab, ac`$ the entry is $`c_3 s^3 p^{-2}(1 + \alpha S_{bc}) = y_3 A_{bc}`$. At order four the two squares supply $`c_4 s^4 p^{-2}`$ times $`J + \alpha N^\top S N + \alpha^2(N^\top F + F^\top N)`$. Addition of $`H_4`$ in the same units leaves $`PL`$. At order five the second square supplies $`c_5 s^5 \alpha^4 p^{-2} G_F`$. Adding the residual leaves that coefficient times $`(PL) \circ G_F`$. On disjoint pairs $`G_F[ab, uv] = \Lambda(abuv)`$; the two higher orders vanish on every collision. This proves all entries of (2.4).

If the hypothesis on $`D_{\mathrm{raw}}`$ in Theorem 1 holds, replace $`H_D`$ in (2.5) by $`p^{-4} H_D^0`$ and change only the last diagonal entry of the scalar matrix to

```math
(M_{\mathrm{const}}')_{33} = c_4 + c_5 s \alpha^4 p^{-4} \rho. \tag{2.6}
```

Indeed $`U_3^2 = s^4 p^{-2} z^\top J z`$. The leading $`2 \times 2`$ minor of $`M_{\mathrm{const}}`$ is positive definite, and the last diagonal entry has slack $`7`$ over the value at which the determinant vanishes. Thus (2.6) gives a positive semidefinite scalar matrix whenever $`7 + c_5 s \alpha^4 p^{-4} \rho \ge 0`$.

**Star restrictions.** Let $`R_a z = (z_{ab} : ab \in E)`$ at the edges incident to $`a`$. Then $`\sum_a R_a^\top R_a = 2I`$. On each star the entries $`S_{bc}`$ are a principal compression of $`S`$ with zero diagonal. Hence $`Q(S) = \sum_a R_a^\top S|_{N(a)} R_a`$ and $`\Vert Q(S)\Vert \le 2\Vert S\Vert`$. The same argument on all pairs with the hollow link $`T_a`$ gives $`\Vert Q_T\Vert \le 2\max_a \Vert T_a\Vert`$, where $`Q_T[ab, ac] = T_{abc}`$ on one overlap and zero elsewhere.

**Proof of Theorem 1.** For an explicit choice let $`s = \delta/\sqrt{n}`$, $`0 < \delta \le 1`$. Define

```math
d = c_2(\alpha K_1 + 1) + 2 c_3(\alpha K_1 + p^{-1}) + c_4 \alpha K_1, \qquad e = c_3 p^{-2}(2\alpha K_1 + 2) + c_4 p^{-2} K_3 + c_5 \alpha^4 p^{-6} K_4.
```

Then $`s\Vert \Delta\Vert \le \delta d`$, and $`\Vert D_E - y_2 I\Vert / s^2 \le \delta e`$ after absorption. Take

```math
\delta = \min\Bigl\{1,\; \frac{\lambda}{2(1+d)},\; \frac{c_2}{2p(1+e)},\; \frac{7}{1 + c_5 \alpha^4 p^{-4} K_\rho}\Bigr\}.
```

All three forms in (2.4) are positive semidefinite. The first moments sum to $`ns`$; (2.2) gives the additional sign condition. ∎

*Remark.* At $`p = 1/2`$ the raw Gram coefficient is $`1/16`$. A Paley or other strongly regular graph estimate of the form $`D_{\mathrm{raw}} = F^\top F / 16 + \rho J + H_D^0`$ enters the criterion directly. The bounds on $`H_4, H_D^0`$ and the quartic sign condition require separate estimates on the family in question, including for Peisert graphs.

### 2.2. Three-uniform hypergraphs

All pairs are allowed. Put $`G_T = T_*^\top T_*`$ and $`L(K) = \prod_{e \in \binom{K}{3}}(1 + \alpha T_e)`$ on four distinct labels. Our weights on cliques are

```math
y_1 = s, \quad y_2 = c_2 s^2, \quad y_3 = c_3 s^3 / p, \quad y_4(K) = s^4 p^{-4}\bigl(c_4 + c_5 s \alpha^2 \Phi(K)\bigr). \tag{2.7}
```

Use (2.4) with the following data:

```math
H_4 = PL - J - \alpha(N^\top T_* + T_*^\top N), \qquad H_D = P(L \circ \Phi) - G_T, \tag{2.8}
```

```math
U = (t, s\mathbf{1}^\top x, s^2\mathbf{1}^\top z), \qquad B = \sqrt{s}\,(x, s N z, s^2 \alpha T_* z),
```

```math
D_E = y_2 I + c_3 s^3(\alpha Q_T - 2I) + c_4 s^4 H_4 + c_5 s^5 \alpha^2 H_D.
```

Here $`\Delta_{11} = -c_2 I`$, $`\Delta_{12} = \Delta_{21} = -c_3 I`$, with other blocks zero.

The constant row has entries $`1, s, y_2`$ on the three index classes. The vertex block is $`sI + c_2 s^2(J - I)`$. The vertex–pair block is $`c_3 s^3(J + \alpha T_*) + (y_2 - c_3 s^3) N`$, equal to $`y_2`$ on incidence and to $`y_3`$ times the hyperedge indicator elsewhere. In the pair block the order-two part is $`y_2 I`$; the order-three matrix is $`c_3 s^3(N^\top N - 2I + \alpha Q_T)`$. Its one-overlap entry is $`c_3 s^3(1 + \alpha T_{abc})`$, and it vanishes elsewhere. The order-four square terms are $`c_4 s^4[J + \alpha(N^\top T_* + T_*^\top N)]`$. The order-five square term is $`c_5 s^5 \alpha^2 G_T`$. By (2.8) the resulting orders four and five are $`c_4 s^4 PL`$ and $`c_5 s^5 \alpha^2 P(L \circ \Phi)`$; both vanish on collisions. On disjoint pairs $`PL = p^{-4}`$ times the clique indicator. This proves the identity with the weights (2.7).

**Proof of Theorem 2.** Take $`d = c_2 + 2 c_3`$ and $`e = c_3(2\alpha K_2 + 2) + c_4 K_3 + c_5 \alpha^2 K_4`$. At $`s = \delta/\sqrt{n}`$, $`0 < \delta \le 1`$, we have $`s\Vert \Delta\Vert \le \delta d`$ and $`\Vert D_E - y_2 I\Vert \le \delta e s^2`$ by the star bound. The choice $`\delta = \min\{1, \lambda/[2(1+d)], c_2/[2(1+e)]\}`$ suffices. The conclusion follows from (2.4) and (2.7). ∎

### 2.3. Symmetric cubic tensors

**Proof of Theorem 3.** Reduce monomials by $`x_i^2 = 1`$, put all linear and distinct quadratic moments equal to zero, and assign cubic and distinct quartic moments $`\tau T_{ijk}`$ and $`2\tau^2 \Phi(ijkl)`$, respectively. The constant row is decoupled and the remaining blocks are $`I, \tau T_*, I + 2\tau^2 P\Phi`$. The pair diagonal must be one and the one-overlap entries must vanish, which explains the mask in $`P\Phi`$. These assignments define a single functional because the cubic and quartic assignments are symmetric. Writing $`H = P\Phi - G_T`$, the nonconstant quadratic form equals

```math
\Vert(x, \tau T_* z)\Vert_{\left(\begin{smallmatrix} 1 & 1 \\ 1 & 2 \end{smallmatrix}\right) \otimes I}^2 + z^\top(I + 2\tau^2 H)z.
```

Equivalently, its exact Schur complement on eliminating the vertex block is

```math
I + \tau^2 G_T + 2\tau^2 H. \tag{2.9}
```

With $`\tau = (2\sqrt{K}\, n^{3/4})^{-1}`$ this dominates $`I/2`$. The ordered cubic has value $`\tau\Vert T\Vert_F^2`$. For a sphere polynomial $`g`$, evaluate $`g(x/\sqrt{n})`$ with the cube functional. This preserves square positivity and kills every allowed multiple of the sphere equation because its pullback is $`n^{-1}\sum_i(x_i^2 - 1)`$. The cubic scales by $`n^{-3/2}`$. ∎

---

## 3. Independent graph edges and even traces

We give the two probabilistic reductions used throughout. A real $`k`$-dimensional unit sphere admits a $`1/4`$-net of size at most $`9^k`$ by packing disjoint radius-$`1/8`$ balls. Approximating the left and right unit vectors shows that a rectangular norm is at most twice the maximum absolute bilinear form on these nets. Thus if each unit bilinear form has tail at most $`2\exp(-t^2/b^2)`$, a matrix of size $`k \times l`$ satisfies

```math
\mathbb{P}\bigl\{\Vert X\Vert > 2b\sqrt{(k+l)\log 9 + t}\bigr\} \le 2 e^{-t}. \tag{3.1}
```

Hoeffding's inequality supplies this tail with $`b`$ an absolute constant times the uniform entry bound for independent centered entries. For a symmetric hollow matrix with independent upper triangle the squared coefficient sum for a bilinear form is at most two, so the same conclusion holds with an absolute change of constant. In particular $`\Vert S\Vert \le C_p\sqrt{n}`$ except with exponentially small probability.

**Injective labels.** Use ordered roles $`a, b, u, v`$ and, for an external sum, $`w`$. On disjoint boundaries every surviving external label differs from all four endpoints by hollowness. With $`r = 4`$ or $`5`$, color each ambient vertex independently and uniformly by the roles. Let $`K_c`$ be the zero-padded matrix counting only assignments with the prescribed colors. Every injection survives with probability $`r^{-r}`$, hence pointwise

```math
K_{\mathrm{inj}} = r^r \mathbb{E}_c K_c. \tag{3.2}
```

For fixed colors all arrays on different edge or triple scopes are independent since their color patterns differ. Jensen transfers any $`L^h`$ norm estimate on a matrix norm through (3.2). We will also use the following tail version. If $`\Vert K_c\Vert \le n^b`$ deterministically for all colors and a bound $`U_n \ge 1`$ fails with probability at most $`n^{-D}`$ uniformly in the colors, the expected fraction of bad colorings is at most $`n^{-D}`$. Except with probability $`n^{-D/2}`$ that fraction is at most $`n^{-D/2}`$, giving $`\Vert K_{\mathrm{inj}}\Vert \le r^r(U_n + n^{b - D/2})`$. We can choose $`D`$ before transferring. Passing to the order $`a < b, u < v`$ is a coordinate restriction. Restriction to actual graph edges is also contractive, even though it depends on the graph.

### Lemma 3.1 (Even-trace comparison)
Assign to distinct edge roles arrays whose coordinates across all arrays are mutually independent Rademacher signs. Let the colored matrix $`K`$ sum their product over internal labels, with unit coefficient for each assignment. Replace any subset of these arrays by ones, keeping all original label sums, to obtain $`K_0`$. For each positive integer $`m`$,

```math
\mathbb{E}\operatorname{tr}\bigl((K K^\top)^m\bigr) \le \mathbb{E}\operatorname{tr}\bigl((K_0 K_0^\top)^m\bigr).
```

**Proof.** Expand both traces on identical cyclic sequences of boundary indices, with separate internal labels in every factor. A monomial contributes one exactly when every sign coordinate in each edge array appears an even number of times; otherwise it contributes zero. Erasing an array removes its parity tests. Each summand on the left is therefore bounded by its partner on the right. ∎

This comparison suffices at any fixed density. Indeed the colored expression is separately linear in each edge array. For the $`2m`$-th moment of its Schatten $`2m`$-norm replace one centered array $`X`$ by $`X - X'`$ using an independent copy and conditional Jensen. The differences have independent symmetric coordinates and can be represented as independent signs times magnitudes bounded by $`2B_p`$, where $`B_p = \max(\alpha, \alpha^{-1})`$. Conditional on these magnitudes, contraction costs a factor $`2B_p`$ in the root moment: represent each magnitude divided by $`2B_p`$ as the expectation of an independent auxiliary sign, apply Jensen, and absorb the auxiliary sign into the original sign. Iterating over $`d`$ arrays costs $`(2B_p)^d`$ in root moment. The Schatten moment for the sign polynomial is precisely the trace in Lemma 3.1.

**Proof of Theorem 4.** On disjoint pairs the constant, four single edges and four two-edge stars in $`L`$ are exactly the three subtractions in (2.3) (the last subtraction contains the stars). The two matchings, four three-edge products and full four-cycle each contain a matching. Retain only that matching in Lemma 3.1. After relabeling, the comparison matrix is $`Z_{AU} \otimes Z_{BV}`$, where $`Z`$ denotes the indicated rectangular sign array. For $`H_D`$ the empty cross product cancels. For each of the fifteen nonempty subsets retain one selected edge $`au`$ and the spokes $`bw, wv`$ from $`\Lambda`$. The comparison matrix is

```math
Z_{AU} \otimes (Z_{BW} Z_{WV}).
```

All original labels still occur. Factors $`\alpha^j`$ from selecting $`j`$ cross edges are fixed constants.

Integrating (3.1) gives $`\Vert \Vert Z\Vert \Vert_{L^h} \le C(\sqrt{n} + \sqrt{h})`$ for $`h \ge 1`$. By the product norm bound and Hölder, for $`m = \lceil(D+3)\log(2n)\rceil`$ the comparison matrices have operator $`L^{2m}`$ norm at most $`C_D n`$ and $`C_D n^{3/2}`$, respectively. Since $`\operatorname{tr}((X X^\top)^m) \le n^2 \Vert X\Vert^{2m}`$, the factor $`n^{1/m}`$ in root moment is bounded. Symmetrization, (3.2) and Markov at $`e`$ times the root moment bound give the same scales with failure at most $`n^{-D}`$ for each of the finitely many terms.

On collisions $`H_4`$ has bounded entries with at most $`2n`$ nonzero entries per row or column. Its collision part has norm $`O_p(n)`$, where the subscript denotes dependence on density. The diagonal of $`G_F`$ is at most $`n B_p^4`$. Its full block on edges through $`a`$ is a compression of $`S^\top \operatorname{diag}(S_{\cdot a}^2) S`$, of norm at most $`B_p^2 \Vert S\Vert^2`$. Removing the diagonal at most doubles that norm. The star lift of Section 2 contributes another factor two for exactly one overlap. Thus the entire collision subtraction of $`G_F`$ costs $`O_p(n)`$ on the event above. Apply Theorem 1 with $`\rho = 0`$ and $`H_D^0 = p^4 H_D`$. ∎

---

## 4. Independent hyperedges and conditional variances

We use the following rectangular form of [5, Cor. 2.17]. For $`X = \sum_i X_i`$ a sum of independent centered real rectangular matrices of dimensions at most $`d`$, put

```math
\sigma^2 = \max\bigl(\Vert \mathbb{E} X X^\top\Vert,\, \Vert \mathbb{E} X^\top X\Vert\bigr), \qquad v^2 = \Vert \operatorname{Cov}(\operatorname{vec} X)\Vert, \qquad R = \max_i \operatorname*{ess\,sup}\Vert X_i\Vert.
```

With probability at least $`1 - 4d e^{-t}`$,

```math
\Vert X\Vert \le 2\sigma + C\Bigl(\sqrt{\sigma v}\log^{3/4}(2d) + v\sqrt{t} + R^{1/3}\sigma^{2/3} t^{2/3} + Rt\Bigr). \tag{4.1}
```

Zero-padding each $`k \times l`$ summand to a square of side $`d = \max(k, l)`$ preserves the operator norm, $`\sigma`$, $`v`$ and $`R`$, so Corollary 2.17 gives the failure bound $`4d e^{-t}`$ in these dimensions. Here the bilinear variance parameter in the cited inequality is at most $`v`$, since a unit rank-one test matrix has Frobenius norm one. We use (4.1) also conditionally, with the essential supremum taken in the remaining randomness.

**External pairings.** Use disjoint classes $`W, A, B, U, V`$ and restrict the sum in (1.1) to $`W`$, calling it $`\Phi_W`$. For fixed $`a, b, u`$, expose the three sets of $`W`$-triples in (1.1) omitting $`v`$. Each resulting $`\Phi_W(a, b, u, v)`$ is a linear combination of $`3|W|`$ independent centered bounded variables with coefficients bounded by $`B_p`$. Different $`v`$ use disjoint variables. Conditional Hoeffding implies $`\mathbb{E}[\exp(\Phi_W^2/(C_p n)) \mid \text{exposure}] \le 2`$ by integration. Multiplying over $`v`$, applying Markov and taking the polynomial union over $`a, b, u`$ proves the first of

```math
\max_{abu}\sum_v \Phi_W^2 \le C_p n^2, \qquad \max_{uv}\sum_{ab} \Phi_W^2 \le C_p n^3, \qquad \max_{abuv}|\Phi_W| \le C_{p,D}\sqrt{n\log(2n)}. \tag{4.2}
```

For the second estimate first free $`b`$ with $`a, u, v`$ fixed, then sum over $`a`$. The first two estimates have failure $`e^{-c_p n}`$ for sufficiently large $`n`$. The third follows by the one-entry tail and a union bound with failure $`n^{-D}`$.

**One unexposed triple.** A nonempty cross product contains one of $`abu, abv, auv, buv`$. Permuting within boundaries and transposing if necessary, leave $`T_{abu}`$ unexposed. Condition on the other three cross arrays and all $`W`$-triples. Write $`m_{abu}(v) = s_{abuv}\Phi_W`$ for $`H_D`$ and $`m_{abu}(v) = s_{abuv}`$ for $`H_4`$, where $`s_{abuv}`$ is the product of the remaining selected factors. The summands, apart from the scalar $`\alpha^j`$, are $`T_{abu} e_{ab}(e_u \otimes m_{abu})^\top`$. Put $`L_u[ab, v] = m_{abu}(v)`$. Entry supports of the coefficient matrices are disjoint, so their vectorizations are orthogonal and

```math
v = \max_{abu}\Vert m_{abu}\Vert_2, \qquad R \le B_p v, \qquad \sigma^2 = \max\Bigl\{\max_{ab}\sum_u \Vert m_{abu}\Vert_2^2,\; \max_u \Vert L_u\Vert^2\Bigr\}. \tag{4.3}
```

Indeed the left variance is diagonal and the right variance is block diagonal with blocks $`L_u^\top L_u`$. We next bound these conditioning variables in their own randomness.

**Tall matrices with the factor $`T_{abv}`$.** Given $`W`$-triples and the masks $`T_{auv}, T_{buv}`$ if present, $`L_u`$ has independent centered entries at fixed $`u`$. For $`H_D`$, (4.2) bounds the two variance square roots by $`C_p n, C_p n^{3/2}`$. The full covariance is diagonal and $`v, R \le C_{p,D}\sqrt{n\log(2n)}`$. Inequality (4.1) with $`t = (D+5)\log(2n)`$ gives $`\Vert L_u\Vert \le C_{p,D} n^{3/2}`$ with failure $`O(n^{-D})`$, allowing a union over $`u`$ by increasing $`D`$. For $`H_4`$ the independent entries are bounded, so (3.1) in dimensions $`|A||B|, |V|`$ gives $`\Vert L_u\Vert \le C_p n`$ with exponentially small failure.

**Tall matrices without $`T_{abv}`$.** Condition on the remaining mask ($`1, T_{auv}, T_{buv}`$ or $`T_{auv} T_{buv}`$). It is independent of the external triples. For the first pairing fix $`a, u`$, set $`X_{wb} = T_{wab}`$, $`Y_{wv} = T_{wuv}`$ and $`D_{bv} = s_{abuv}`$. The slice is $`D \circ (X^\top Y)`$. Conditional on $`Y`$, its bilinear form at unit vectors $`h, k`$ is

```math
\sum_{wb} X_{wb} h_b [Y(D_{b,\cdot} \circ k)]_w.
```

The squared coefficient sum is at most $`\Vert Y\Vert^2 \max_{bv}|D_{bv}|^2`$. By (3.1), $`\Vert Y\Vert \le C_p\sqrt{n}`$ with exponentially small failure. Conditional Hoeffding and (3.1) now bound the slice by $`C_p n`$, including for the doubly masked pairing. For the second pairing fix $`a, u`$ and expose $`g_w = T_{wau}`$. The slice has entries $`D_{bv}\sum_w g_w T_{wbv}`$, conditionally independent over $`b, v`$ with subgaussian parameter $`C_p\sqrt{n}`$. Products of their exponential moment bounds give the same parameter for each unit bilinear form. Apply (3.1). For the third pairing fix $`b, u`$, expose $`T_{wbu}`$, and use the same calculation over $`a, v`$ with the independent coefficients $`T_{wav}`$. Stacking at most $`n`$ slices costs at most $`\sqrt{n}`$ since the squared norm of a vertical stack is at most the sum of squared slice norms. A union over the slices and $`u`$ gives $`\Vert L_u\Vert \le C_p n^{3/2}`$ simultaneously.

For $`H_4`$ only cross products of size at least two remain after subtracting the four singletons and the constant in (2.8). Hence at least one mask remains. If $`T_{buv}`$ is present, fix $`a`$; the $`b, v`$ slice is $`(T_{buv})_{bv}`$ multiplied on the right by a bounded diagonal matrix (the identity or the $`T_{auv}`$ mask). Its norm is $`O_p(\sqrt{n})`$ by (3.1). If only $`T_{auv}`$ remains, fix $`b`$ and interchange $`a, b`$. Stacking gives $`O_p(n)`$ in both cases. Together with the independent-entry case this exhausts the six doubletons, four tripletons and one quadrupleton.

**Outer concentration.** The estimates yield the following upper bounds in (4.3), with constants depending on $`p, D`$:

| Disjoint cross products | $`\sigma`$ | $`v`$ | $`R`$ |
| :--- | :---: | :---: | :---: |
| $`H_4`$, sizes two through four | $`n`$ | $`\sqrt{n}`$ | $`\sqrt{n}`$ |
| $`H_D`$, sizes one through four | $`n^{3/2}`$ | $`n`$ | $`n`$ |

Indeed the first variance uses $`\Vert m_{abu}\Vert_2^2 \le C_p n`$ or $`C_p n^2`$ respectively, and the second uses the tall-matrix bounds. In (4.1), $`d \le 2n^2`$ and $`t = (D+5)\log(2n)`$. In each row $`v/\sigma_0, R/\sigma_0 = O(n^{-1/2})`$ with $`\sigma_0`$ its displayed scale; all four errors divided by $`\sigma_0`$ tend to zero. Integrating the conditional failure bound proves the desired unconditional bounds for the eleven and fifteen products, respectively.

### Lemma 4.1 (Colored swaps)
Let $`A_w, B_w`$, $`w \in W`$, be mutually independent rectangular matrices with independent centered entries of variance at most one, all dimensions and $`|W|`$ at most $`n`$. Assume the entries are deterministically polynomially bounded. Suppose for every fixed $`D > 0`$ each slice exceeds norm $`C_D\sqrt{n}\log(2n)`$ with probability at most $`n^{-D}`$. Then $`\Vert \sum_w A_w \otimes B_w\Vert \le C'_D n^{3/2}`$ with failure $`O(n^{-D})`$ for every fixed $`D`$.

**Proof.** Write the dimensions as $`a \times u, b \times v_0`$ respectively. For $`Z_w = A_w \otimes B_w`$ different entry coordinates are uncorrelated: a distinct coordinate changes at least one centered independent factor. Each variance is at most one. Consequently for $`X = \sum_w Z_w`$ the entry covariance is bounded by $`|W|I`$, and the left and right variances are diagonal and bounded by $`|W| u v_0 I`$ and $`|W| a b I`$. For unit entry variances all three bounds are equalities. Gate each $`Z_w`$ on both slice norms staying below the stated threshold, giving $`Z'_w`$, and subtract $`\mathbb{E} Z'_w`$. The centered gated variables are independent, with $`R = O_D(n\log^2(2n))`$. Each of the three second-moment matrices decreases in positive semidefinite order under gating and then centering. Thus $`\sigma \le n^{3/2}`$ and $`v(X_{\mathrm{gated}}) \le \sqrt{n}`$. Apply (4.1) with $`t = (D+5)\log(2n)`$; every error is $`o(n^{3/2})`$. If $`\Vert Z_w\Vert \le n^b`$ deterministically, use failure exponent $`D + b + 5`$ for the gate. The total centering shift is at most $`2 n^{b+1} n^{-(D+b+5)}`$ since $`\mathbb{E} Z_w = 0`$, and a union bound controls the event that any gate acts. This proves the assertion. ∎

**Proof of Theorem 5.** The empty cross product in $`H_D`$ contributes two swapped pairings on disjoint pairs after cancellation of the aligned pairing in $`G_T`$. After coloring, each has exactly the form of Lemma 4.1 up to a permutation of the column roles. Its slices satisfy (3.1). Transfer it and the finitely many nonempty products by (3.2); deterministic polynomial bounds follow by counting terms. On collisions $`H_4`$ has $`O(n)`$ bounded entries per row and column. The aligned Gram restricted to a star at $`a`$ is a compression of $`T_a^\top T_a`$, including its diagonal. Removing the diagonal doubles the norm bound; the star lift costs another factor two. The Gram diagonal is at most $`\max_a \Vert T_a\Vert^2`$. Thus the entire collision part costs at most $`5\max_a \Vert T_a\Vert^2`$. By (3.1) for symmetric links followed by a union bound this is $`O_p(n)`$ and $`\max_a \Vert T_a\Vert = O_p(\sqrt{n})`$. Theorem 2 now applies. ∎

---

## 5. Heavy-tailed symmetric tensors: $`q > 2`$ and $`q > 6`$

For any symmetric hollow array $`Y`$, let $`H(Y) = P\Phi(Y) - Y_*^\top Y_*`$. Its disjoint part consists exactly of two crossed pairings; its collision part is the negative of the aligned Gram there. Thus Lemma 4.1, (3.2) and the star estimate in the proof of Theorem 5 give the following consequence: for independent centered unordered entries of variance at most one bounded by a constant $`L`$, $`\Vert H(Y)\Vert \le C_L n^{3/2}`$ with high probability. Here (3.1) controls the rectangular slices and all symmetric links. The same conclusion holds with polynomial entry bounds if the slice tail hypothesis of Lemma 4.1 holds and $`\max_a \Vert Y_a\Vert^2 = O(n^{3/2})`$ with high probability. The color transfer is made on $`Y`$ itself, before undoing any truncation.

**Proof of Theorem 6 (value bound, $`q > 2`$).** Let $`L = \max(1, (2B)^{1/(q-2)})`$ and $`Y_e = \operatorname{clip}_L(T_e) - \mathbb{E}\operatorname{clip}_L(T_e)`$ on unordered triples. These variables are centered, have absolute value at most $`2L`$ and variance at most $`\mathbb{E} T_e^2 = 1`$. Moreover

```math
\mathbb{E}(T_e Y_e) \ge 1 - \mathbb{E}\bigl[T_e^2 \mathbf{1}_{\{|T_e| > L\}}\bigr] \ge 1 - B L^{2-q} \ge \frac{1}{2}.
```

The independent products $`T_e Y_e`$ have variance at most $`4 L^2`$. By Chebyshev, with probability $`1 - O_L(\binom{n}{3}^{-1})`$ their sum exceeds $`\binom{n}{3}/4`$. Intersect with the bounded-array event above. Use the functional of Theorem 3 constructed from $`Y`$ with $`K = C_{2L}`$, and evaluate the original objective $`f_T`$. Its value is $`6\tau\sum_e T_e Y_e = \Omega_{q,B}(n^{9/4})`$. The same substitution as in Theorem 3 gives the spherical value. This use of a bounded witness requires no estimate for $`H(T)`$. ∎

**Proof of Theorem 6 (raw contraction, $`q > 6`$).** Choose $`\gamma = (3/q + 1/2)/2`$, so $`3/q < \gamma < 1/2`$. Let $`U_e = T_e \mathbf{1}_{\{|T_e| \le n^\gamma\}}`$ and $`Y_e = U_e - \mathbb{E} U_e`$. The probability of any discarded entry is at most $`B\binom{n}{3} n^{-q\gamma} = o(1)`$. The deterministic shifts satisfy $`|\mathbb{E} U_e| \le B n^{-\gamma(q-1)}`$. The variables $`Y_e`$ have variance at most one and are bounded by $`2 n^\gamma`$.

For a colored rectangular slice of $`Y`$, apply (4.1) to single entries: $`\sigma \le \sqrt{n}`$, $`v \le 1`$, $`R \le 2 n^\gamma`$. For a symmetric link use summands $`Y_{abc}(e_b e_c^\top + e_c e_b^\top)`$ over unordered $`b, c`$. Their squares are diagonal, their vectorizations have disjoint supports and squared Euclidean norm twice the scalar square. Thus $`\sigma \le \sqrt{n}`$, $`v \le \sqrt{2}`$, $`R \le 2 n^\gamma`$. With $`t = (D+5)\log(2n)`$ both bounds are $`O_{q,B,D}(\sqrt{n})`$ for all sufficiently large $`n`$: the mixed error has polynomial order $`n^{(1+\gamma)/3}`$ and the linear error has order $`n^\gamma`$ times a logarithm. This proves the gate hypothesis and controls every link by union. The preceding swap and collision argument gives $`\Vert H(Y)\Vert \le C_{q,B} n^{3/2}`$ with high probability.

On the no-discard event, restoring the shifts changes each product of two coordinates by at most $`C_B n^{-\gamma(q-2)}`$, by expanding the product and using the truncation threshold. Each entry of $`H`$ contains at most $`4n`$ such products. The operator norm is at most the maximum absolute entry times $`\binom{n}{2}`$. The total change is $`O_B(n^{3 - \gamma(q-2)}) = o(n^{3/2})`$ since $`\gamma(q-2) > 3(q-2)/q > 3/2`$. This proves the raw estimate. ∎

The uniformity of the moment hypothesis is essential for these statements with dimension-independent constants. For example, variance-normalized signed Bernoulli coefficients of occupancy $`\eta_n`$ have $`q`$-th absolute moment $`\eta_n^{1-q/2}`$; at $`\eta_n = n^{-4}`$ the entire tensor vanishes with high probability.

---

## 6. A Gram test for fixed-threshold clipping

**Proof of Theorem 7.** Write $`g(z) = \operatorname{clip}_{M\sqrt{n}}(z) - z`$ and $`h(x) = |x|(|x|-M)_+`$, so that $`-z g(z) = n h(z/\sqrt{n})`$. Use the trace pairing $`\langle X, Y\rangle = \operatorname{tr}(X^\top Y)`$. Write $`I_K`$ for the clique indicator. For graphs take $`G = G_F`$ on the actual edge space. The six ordered splittings of each four-set into two pairs give

```math
-\langle E_{\mathrm{clip}}, G_F\rangle = 6n \sum_{|K|=4} I_K h\bigl(\Lambda(K)/\sqrt{n}\bigr). \tag{6.1}
```

For hypergraphs use $`G = G_T`$ on all pairs. Across the ordered splittings the Gram entries sum to twice the sum of the three pairings. Therefore

```math
-\langle E_{\mathrm{clip}}, G_T\rangle = 2n \sum_{|K|=4} I_K h\bigl(\Phi(K)/\sqrt{n}\bigr). \tag{6.2}
```

In the graph case $`Z_K = \Lambda(K)`$ is a sum of $`n-4`$ independent signs, independent of $`I_K`$. In the hypergraph case $`Z_K = \Phi(K)`$ is a sum of $`3(n-4)`$ independent signs: at each external vertex the three products use disjoint pairs of the six triples, and the inputs are disjoint between external vertices. All those triples are external to $`K`$, giving independence from $`I_K`$. If $`Z`$ is standard normal, the central limit theorem and uniform fourth-moment bounds give

```math
\mathbb{E}\bigl[I_K h(Z_K/\sqrt{n})\bigr] \longrightarrow \begin{cases} 2^{-6}\,\mathbb{E} h(Z), & \text{graph}, \\ 2^{-4}\,\mathbb{E} h(\sqrt{3}\, Z), & \text{hypergraph}. \end{cases}
```

Both limits, denoted by $`\mu_M`$ in their respective cases, are strictly positive.

For disjoint $`K, K'`$ omit the four vertices of the other set from each external sum. The two reduced statistics (including indicators) depend on disjoint input variables, and hence are independent. This deletion changes each normalized argument by at most $`12/\sqrt{n}`$. Since $`|h(x)-h(y)| \le (2|x|+2|y|+M)|x-y|`$, it changes each statistic by $`O_M(n^{-1/2})`$ in $`L^2`$. The statistics themselves have bounded $`L^2`$ norms by the fourth-moment estimate. Cauchy–Schwarz now bounds the covariance of a disjoint pair by $`O_M(n^{-1/2})`$. Intersecting pairs form an $`O(1/n)`$ fraction and have bounded covariance. The average over four-sets thus converges in probability to $`\mu_M`$.

In both models $`G \succeq 0`$ and $`\operatorname{tr} G \le n\binom{n}{2}`$. Equations (6.1) and (6.2) imply $`-\langle E_{\mathrm{clip}}, G\rangle \ge n\binom{n}{4}\mu_M`$ with high probability. Since $`\langle E_{\mathrm{clip}}, G\rangle \ge \lambda_{\min}(E_{\mathrm{clip}})\operatorname{tr} G`$, the asserted bound follows, for example with $`c_M = \mu_M/48`$ for sufficiently large $`n`$. ∎

Consequently an argument charging the entire fixed-threshold clipping error to an $`O(n^{3/2})`$ pair residual fails. The test leaves open whether a different completion can yield the entrywise-nonnegative random clique bounds.

---

## 7. Numerical verification

The companion script `verify_meta_theorems.py` can be run with Python and NumPy from the project root. On the moment side it computes $`\Lambda`$ and $`\Phi`$ directly by summing over external vertices, independently of the Gram products $`F^\top F`$ and $`G_T`$ on the decomposition side. At $`n=36`$ and $`p=0.2, 0.5, 0.8`$ the observed maximum absolute graph discrepancy was $`1.08\times 10^{-19}`$, including the rank-one shift. At $`n=20`$ and $`p=0.25, 0.5, 0.75`$ the corresponding hypergraph discrepancy was $`1.69\times 10^{-21}`$. The script checks both lists of principal minors and the trace pairings (6.1)–(6.2). Tensor Schur complements are tested on raw signs and on a clipped witness for a Student-$`t`$ sample with $`2.5`$ degrees of freedom and finite moment of order $`q=2.4`$.

For Lemma 3.1, exact enumeration of all $`2^{12}`$ sign assignments in a small instance gives trace expectations $`8, 40, 224`$ at $`m = 1, 2, 3`$, respectively, against $`8, 48, 320`$ after erasing factors. A separate 300-trial Monte Carlo experiment estimates the trace ratios for the four-cycle and the four-edge external-vertex term at class size five. The identities and probability bounds above are analytic.

---

## References

1. A. S. Bandeira, M. T. Boedihardjo and R. van Handel. Matrix concentration inequalities and free probability. *Invent. Math.* 234 (2023), 419–487.
2. A. S. Bandeira and R. van Handel. Sharp nonasymptotic bounds on the norm of random matrices with independent entries. *Ann. Probab.* 44 (2016), 2479–2506.
3. B. Barak, S. B. Hopkins, J. Kelner, P. K. Kothari, A. Moitra and A. Potechin. A nearly tight sum-of-squares lower bound for the planted clique problem. *SIAM J. Comput.* 48 (2019), 687–735.
4. V. Bhattiprolu, V. Guruswami and E. Lee. Sum-of-squares certificates for maxima of random tensors on the sphere. *APPROX/RANDOM*, LIPIcs 81 (2017), Art. 31.
5. T. Brailovskaya and R. van Handel. [Universality and sharp matrix concentration inequalities](https://doi.org/10.1007/s00039-024-00692-9). *Geom. Funct. Anal.* 34 (2024), 1734–1838.
6. M. Brennan and G. Bresler. [Reducibility and statistical-computational gaps from secret leakage](https://proceedings.mlr.press/v125/brennan20a.html). *COLT*, PMLR 125 (2020), 648–847.
7. Y. Deshpande and A. Montanari. Improved sum-of-squares lower bounds for hidden clique and hidden submatrix problems. *COLT*, PMLR 40 (2015), 523–562.
8. S. B. Hopkins, P. K. Kothari, A. Potechin, P. Raghavendra and T. Schramm. On the integrality gap of degree-4 sum of squares for planted clique. *ACM Trans. Algorithms* 14 (2018), no. 3, Art. 28. Conference version, *SODA* (2016).
9. S. B. Hopkins, J. Shi and D. Steurer. Tensor principal component analysis via sum-of-square proofs. *COLT*, PMLR 40 (2015), 956–1006.
10. D. Kunisky and X. Yu. A degree 4 sum-of-squares lower bound for the clique number of the Paley graph. *CCC*, LIPIcs 264 (2023), Art. 30. Revised version, [arXiv:2211.02713v2](https://arxiv.org/abs/2211.02713v2) (2024).
11. Y. Luo and A. R. Zhang. [Open problem: Average-case hardness of hypergraphic planted clique detection](https://proceedings.mlr.press/v125/luo20a.html). *COLT*, PMLR 125 (2020), 3852–3856.
12. R. Meka, A. Potechin and A. Wigderson. Sum-of-squares lower bounds for planted clique. *STOC* (2015), 87–96.
13. S. Pang. [SOS lower bound for exact planted clique](https://doi.org/10.4230/LIPIcs.CCC.2021.26). *CCC*, LIPIcs 200 (2021), 26:1–26:63.
14. P. Raghavendra and T. Schramm. Tight lower bounds for planted clique in the degree-4 SOS program. [arXiv:1507.05136](https://arxiv.org/abs/1507.05136) (2015).
15. H. Xu, S. Fu, Y. Qiao and D. Tao. Sharp norms from finite structure: Graph matrices and structured chaoses. [arXiv:2609.14266v1](https://arxiv.org/abs/2609.14266v1) (September 2026).
