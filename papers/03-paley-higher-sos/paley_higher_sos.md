# Sum-of-squares for Paley cliques at growing degrees

**Moment paths, a sharp truncation threshold and a correction**

Research direction by xiaoiecc · Derivation and drafting with ChatGPT (OpenAI) · 20 December 2026

[PDF](paley_higher_sos.pdf) · [LaTeX](paley_higher_sos.tex) · [Checks](checks/) · [中文导读](guide_zh.md)

Page references follow the PDF. Equation numbers refer to that edition.

**Abstract.**
Let $`G_p`$ be the prime Paley graph, $`p\equiv1\bmod4`$. We construct a common table of nonnegative moments for the clique maximization relaxation at every degree $`2d\le2D`$. Its objective gives

```math
\boxed{\displaystyle {\operatorname{SOS}}^+_{2d}(G_p)\ \ge
 \tfrac12 p^{1/4}\exp[-C(D+\sqrt{D\log p})].}
```

With an extra cost $`e^{-CR}`$ the same table allows $`R`$ successive inclusions or exclusions. The exponent tends to $`1/4`$ if $`D+R=o(\log p)`$. The proof uses a matching bound for a mod-two arrangement algebra and a trace that counts unexposed components around an entire cycle.

We also ask how positivity is lost as the activity increases. With a common Taylor cutoff $`H=8D-1`$, the original path has a rank-one defect at objective scale $`p^{2/9}`$. We determine the first loss of positivity away from exceptional prime angles. Using the singleton mean as variable before truncating gives, with the same coefficients, a path of objective up to

```math
e^{-A(D+H+\log(2+\log p))}p^{(8D+1)/(4(9D-1))},\qquad D\ge3 ,
```

after adjusting the absolute constant. A relative operator estimate controls the variance, the coupling to the count, and all remaining directions along that path. This improves the finite-cutoff exponent. Surpassing $`1/4`$ uniformly in growing degree remains open here.

**Status.** AI-assisted research preprint. Independent review and formal verification are pending. No priority claim is made. The tests are finite checks. The lower bounds apply to a relaxation and do not construct actual cliques.

## I · MOTIVATION — What a link remembers

{counter}
Write $`G_p`$ for the Paley graph on $`\mathbb F_p`$, with an edge when the difference is a nonzero square. For a clique $`U`$ let $`L_U`$ be the graph induced on its common neighbours. Write $`h_j(U)`$ for the number of $`j`$-cliques in this link. The one-variable extension polynomial $`P_U(y)=\sum_j h_j(U)y^j`$ satisfies

```math
\sum_{v\in L_U} P_{U\cup\{v\}}(y)= P'_U(y).
```

Every nonempty extension is counted once per new point. Thus $`H+1`$ coefficients suffice for all aggregated linear continuation counts through $`H`$ steps. A different observation is the sum of squares of the next counts.

### Two actual links at prime 181

A direct check of quadratic residues gives these vertices and edges.

```math
\begin{array}{c|c|l}
 U&V(L_U)&E(L_U)\\\hline
 0,1,4,5,43 &16,38,137,143 &16\!-\!137,\ 38\!-\!137\\
 0,1,5,14,34 &39,43,166,170 &39\!-\!43,\ 166\!-\!170
\end{array}
```

Both polynomials equal $`1+4y+2y^2`$. However $`\sum_v h_1(U\cup\{v\})^2`$ is 6 in the first link and 4 in the second.

Give each link the same degree-two rule with $`y_i=z`$, $`y_{ij}=2z^2`$ on edges and zero on nonedges. At $`z=1/3`$ the Schur complement after the constant, divided by $`z`$, is $`I+(2A-\mathbf1\mathbf1^{\mathsf T})/3`$ for link adjacency $`A`$. Its determinants are $`-1/27`$ and $`5/81`$. The second matrix is positive definite, with eigenvalues $`1/3,1/3,1/3,5/3`$. In the first link

```math
L\big((-1+2x_{16}+2x_{38}-2x_{137}+x_{143})^2\big)=-2/9.
```

This tests a common local rule. It does not assert that the two tables came from a single global positive functional.

## I · MOTIVATION — Labelled and aggregated responses

{labels}
Let $`A`$ range over all $`r`$-cliques, with $`1\le r<\omega(G_p)`$. The response to asking whether a specific next vertex $`v`$ is allowed is

```math
T_{Av}={\mathbf 1}_{v\in L_A}.
```

For any representation $`T_{Av}=\langle z_A,b_v\rangle`$, the dimension is at least $`p`$. Indeed translations and nonzero square dilations imply

```math
T^{\mathsf T}T=aI+bA_p+c(\mathbf1\mathbf1^{\mathsf T}-I-A_p)
```

with integral coefficients and $`A_p`$ the adjacency matrix. On the space orthogonal to the constants the two eigenvalues are

```math
a-c+(b-c)(-1\pm\sqrt p)/2,
```

each with multiplicity $`(p-1)/2`$. This follows by squaring the quadratic-character matrix, which gives $`pI-\mathbf1\mathbf1^{\mathsf T}`$ by autocorrelation, and taking its trace. If one eigenvalue is zero, irrationality makes both zero. But some row extends and excludes its own vertices, so it is nonconstant. The constant direction has positive energy as well.

**Approximation.**  After subtracting row means, any rank-$`d`$ approximation retains at most $`\min(1,2d/(p-1))`$ of the squared Frobenius energy, in the sense of one minus relative squared error. This follows from the same multiplicities and the singular value variational principle.

### What the certificate stores

A common generating function supplies the actual graph-dependent entries. In proving positivity we need only the total order, the number of repeated labels and a bound on the number of components with no pin edge. The argument does not give a fixed-dimensional exact predictor for the labelled responses, or a fast algorithm for writing down the entire moment matrix. The rank statement above is limited to shared linear readouts.

## I · SETUP — One table for many degrees

{setup}
Let $`G_p`$ have vertex set $`{\mathbb F_p}`$. Two distinct vertices are adjacent when their difference is a square. Write $`\chi`$ for the quadratic character with $`\chi(0)=0`$ and

```math
C_{ij}=\chi(i-j)-{\mathbf 1}_{i=j},\quad g_a=2^{\binom a2},\quad
 g(X)=\prod_{\{i,j\}\subseteq X}(1+C_{ij}).
```

On a clique $`X`$ this product equals $`g_{|X|}`$. It vanishes otherwise. In any other simple graph used below, $`C`$ is $`+1`$ on an edge and $`-1`$ elsewhere, including equal labels. Write $`{\mathcal K}`$ for the cliques, including the empty one.

**Optimization problem.**
$`{\operatorname{SOS}}^+_{2d}`$ maximizes $`\sum_i y_{\{i\}}`$ subject to $`y_\varnothing=1`$, $`y_U\ge0`$, zero moments on noncliques, and

```math
M_{AB}=y_{A\cup B},\qquad |A|,|B|\le d,\qquad M\succeq0.
```

Only clique rows matter. All other rows are zero. The convention bounds the optimum of a clique maximization relaxation from below.

**The formal witness.**
For cliques $`U`$ define

```math
Z(z)=\sum_{X\in{\mathcal K}}g(X)z^{|X|},\quad
 B_U(z)=\sum_{X\supseteq U}\frac{g(X)}{g(U)}z^{|X|-|U|},\quad
 F_U=\frac{B_U}{Z}=\sum_{j\ge0} f_{U,j}z^j.
```

All constant coefficients equal one. If $`N(U)`$ is the common neighborhood, differentiating gives

```math
F'_U=2^{|U|}\sum_{i\in N(U)}F_{U\cup\{i\}}
       -F_U\sum_i F_{\{i\}}.
```

This equation generates every coefficient recursively. At a positive activity $`z_0`$, take

```math
y_U=g(U)z_0^{|U|}\sum_{j=0}^{H_U}f_{U,j}z_0^j.\tag{1}
```

Use $`y_\varnothing=1`$ and $`y_U=0`$ for noncliques. Evaluating the untruncated quotient directly would give a true probability measure on cliques. The finite Taylor cutoff in (1) matters.

## I · SETUP — One assignment for all histories

{trade}
For disjoint sets $`Q,B`$ write $`E_{Q,B}=x_Q\prod_{i\in B}(1-x_i)`$. Here $`x_Q=\prod_{i\in Q}x_i`$, $`x_i^2=x_i`$, and noncliques have monomial zero. Let $`L(x_U)=y_U`$.

**Theorem 1.**

Let $`D\ge1`$, $`R,H\ge0`$, $`J\ge D+H`$ be integers. In (1) take any $`H\le H_U\le J-D`$ for all nonempty cliques of size at most $`2D+R`$. Some absolute $`A`$ suffices for the following assertion. Put $`\beta=1/4`$, $`K=D+J+\log(2+\log p)`$ and take

```math
0\le\alpha\le\beta\frac{H+1}{H+D+1},\qquad
 0<z_0\le e^{-A(K+R)}p^{-1+\alpha}.\tag{2}
```

The moments are feasible for all degrees $`2d`$, $`1\le d\le D`$, with objective at least $`pz_0/2`$. Moreover for every $`|Q|+|B|\le R`$, $`Q`$ a clique, $`L(E_{Q,B})>0`$ and

```math
\frac{L(E_{Q,B}\,x_{U\cup V})}{L(E_{Q,B})},
 \quad U,V\text{ cliques of } L_Q\setminus B,\quad |U|,|V|\le D,
```

is a positive definite matrix. Its defining conditional moments through degree $`2D`$ are nonnegative. Infeasible inclusions $`Q`$ give zero throughout before division.

We retain all entries at the same activity and cutoffs. Enlarging the horizon is allowed while the hypotheses remain true. The theorem makes no fixed-size assumption. In particular it does not extend an arbitrary prescribed lower table.

**Asymptotic choice.**  Set $`H=\lceil\sqrt{D\log p}\rceil`$, $`J=D+H`$ and maximize $`\alpha,z_0`$ in (2). Then $`(\beta-\alpha)\log p\le\beta\sqrt{D\log p}`$ and $`\log(2+\log p)=O(\sqrt{D\log p})`$. This gives the bound in the abstract, with $`R`$ included when applicable.

## I · SETUP — Two ways to truncate one formal law

{map}
Let $`n=H+1`$. In the original table, maximize the sufficient exponent in (2). In the second table first use $`w=zF_{\{v\}}(z)`$ as the variable and then cut the residual series at $`H`$. Section VII proves a larger sufficient exponent for the second construction for $`D\ge3`$, $`n\ge D`$, without conditioning.

| $`D`$ | $`H`$ | Original $`\frac{n}{4(n+D)}`$ | Mean $`\frac{n+1}{4(n+D-1)}`$ |
| --- | --- | --- | --- |
| $`3`$ | $`2`$ | $`0.125000`$ | $`0.200000`$ |
| $`3`$ | $`23`$ | $`0.222222`$ | $`0.240385`$ |
| $`4`$ | $`31`$ | $`0.222222`$ | $`0.235714`$ |
| $`8`$ | $`63`$ | $`0.222222`$ | $`0.228873`$ |

These are powers before the subexponential losses. For $`n=8D`$, Section VIII locates the old path's first failure and proves a separation at equal means. Neither path has a guaranteed advantage at a specified small prime.

### A guide to the proofs

Sections II--VI prove Theorem 1. The incidence equations reconstruct rectangular blocks from diagonal pivots. The cyclic trace controls all pivots before reconstructing the truncated moments. Appendix A proves the support identities, and Appendix B derives the character bounds. The matching argument on pages 51--52 and the cancellation on pages 43--45 are independent of the mean parametrization.

The new path estimate is Theorem 7 on page 23. Its four-copy argument on pages 30--31 uses connected terms with several active pins. Theorem 8 on page 33 uses the fourth coefficient evaluated in Appendix C. The negative square on page 36 can be read separately.

**Context.**  Kunisky and Yu [5] prove $`\Omega(p^{1/3})`$ at degree four. Paper 01 of this repository also treats fixed degree four. Here the target is one construction for increasing degrees. No integrality gap follows without a separate upper bound on actual clique size.

## II · EXACT FLOW — Two incidence operators generate the matrix

{inc}
For the next steps use all clique levels of a finite simple graph. Let $`\mathcal H_a`$ be Euclidean space indexed by $`a`$-cliques. Define the raising operator and its transpose by

```math
({\mathsf R}_a)_{X,A}=2^{a/2}{\mathbf 1}_{A\subset X},\qquad
 {\mathsf R}_a:\mathcal H_a\longrightarrow\mathcal H_{a+1},\qquad
 {\mathsf L}={\mathsf R}^{\mathsf T}.
```

For $`A\subseteq X`$, the $`|X|-|A|`$ new vertices can be added in every order. Hence $`(e^{y{\mathsf R}})_{X,A}=y^{|X|-|A|}\sqrt{g(X)/g(A)}`$. With two formal variables $`x,y`$ and $`z=xy`$ put

```math
{\mathsf{K}}^0(x,y)=e^{x{\mathsf L}}e^{y{\mathsf R}},\qquad {\mathsf{K}}(x,y)={\mathsf{K}}^0(x,y)/Z(xy).\tag{3}
```

For $`x=y=t`$ this gives

```math
{\mathsf{K}}_{AB}(t,t)=\frac{g(A\cup B)}{\sqrt{g(A)g(B)}}\,
 t^{|A\triangle B|}F_{A\cup B}(t^2)
```

on clique unions, with zero on other unions. The $`(0,0)`$ entry is one.

**Formal elimination.**
The constant matrix is the identity. Block Gaussian elimination over formal series gives a unique factorization

```math
{\mathsf{K}}=W{\mathsf D} U,\qquad
 W_{ar}=y^{a-r}V_{ar}(z),\qquad
 U(x,y)=W(y,x)^{\mathsf T}.
```

Here $`W`$ is unit lower block triangular, $`U`$ is unit upper block triangular and $`{\mathsf D}`$ is block diagonal. The powers follow from the difference between the degrees of $`y`$ and $`x`$ in each block. In particular $`{\mathsf D}_r`$ depends only on $`z`$, $`{\mathsf D}_0=1`$, and $`{\mathsf D}_r(0)=I`$. Each $`{\mathsf D}_r`$ is symmetric.

The first column is the generating function itself,

```math
(V_{a0})_{A,\varnothing}=\sqrt{g(A)} F_A.
```

Using all clique levels in (3) is essential. A principal restriction can be taken after forming the product. Cutting the raising operator off at $`D`$ prematurely would remove contributions from larger cliques.

## II · EXACT FLOW — A closed equation for the pivots

{toda}
Write $`[X,Y]=XY-YX`$, and for a block diagonal matrix $`T`$ put $`\mathcal C(T)=T-T_{00}I`$, where the vacuum block is scalar. Set

```math
B={\mathsf D}{\mathsf R}{\mathsf D}^{-1},\qquad C_*={\mathsf D}'{\mathsf D}^{-1}.
```

The sign matrix $`C`$ and the logarithmic derivative $`C_*`$ are distinct objects.

**Proposition 2.**

The following formal identities hold

```math
\begin{aligned}
(zC_*)'&=\mathcal C([{\mathsf L},B]),&
 B'&=[C_*,B],&
 {\mathsf D}'&=C_*{\mathsf D},\\
 W^{-1}\partial_y W&=B.
\end{aligned}\tag{4–5}
```

In particular, for $`a>r`$ and $`\Delta=a-r`$,

```math
(\Delta+z\partial_z)V_{ar}=V_{a,r+1}B_{r+1,r},\qquad V_{aa}=I.\tag{6}
```

**Proof.**

First use the unnormalized $`{\mathsf{K}}^0=W{\mathsf D}^0 U`$, with $`{\mathsf D}^0=Z{\mathsf D}`$. Differentiation on the right gives $`\partial_y{\mathsf{K}}^0={\mathsf{K}}^0{\mathsf R}`$. Multiply on the left by $`W^{-1}`$ and on the right by $`U^{-1}({\mathsf D}^0)^{-1}`$. Its strictly lower part equals $`W^{-1}\partial_y W`$ and also $`{\mathsf D}^0{\mathsf R}({\mathsf D}^0)^{-1}`$, since conjugating the first subdiagonal by a unit upper matrix leaves its strictly lower part unchanged.

Similarly $`\partial_x{\mathsf{K}}^0={\mathsf L}{\mathsf{K}}^0`$ gives $`\partial_x{\mathsf D}^0({\mathsf D}^0)^{-1}={\operatorname{diag}}(W^{-1}{\mathsf L} W)`$. Differentiating in $`y`$ yields the diagonal of $`[W^{-1}{\mathsf L} W,B]`$. The only upper diagonal of $`W^{-1}{\mathsf L} W`$ is $`{\mathsf L}`$. The result is $`[{\mathsf L},B]`$. The left side is $`\partial_z(z({\mathsf D}^0)'({\mathsf D}^0)^{-1})`$. Removing the vacuum component accounts exactly for $`Z`$. The other equations follow by differentiation and block multiplication.

All inverses in this derivation have invertible constant terms. No analytic assumption about the uncut rational pivots is required.

## II · EXACT FLOW — The first cancellation and all higher orders

{coeff}
Denote series coefficients by a subscript in square brackets. Start with $`B_{[0]}={\mathsf R}`$ and $`{\mathsf D}_{[0]}=I`$. Equation (4) becomes

```math
\begin{aligned}
(j+1)(C_*)_{[j]}&=\mathcal C([{\mathsf L},B_{[j]}]),\\
 (j+1)B_{[j+1]}&=\sum_{q=0}^j[(C_*)_{[q]},B_{[j-q]}],\\
 (j+1){\mathsf D}_{[j+1]}&=\sum_{q=0}^j(C_*)_{[q]}{\mathsf D}_{[j-q]}.
\end{aligned}
```

At order one, $`{\mathsf D}_{[1]}=[{\mathsf L},{\mathsf R}]-pI`$. Here $`p`$ denotes the graph order in this local calculation. On level $`a`$ its diagonal at $`A`$ is $`2^a|N(A)|-a2^{a-1}-p`$, with the middle term zero at $`a=0`$. Off the diagonal the only nonzero entries are

```math
2^{a-1}C_{ij},\qquad A=S\cup\{i\},\quad B=S\cup\{j\},\quad i\ne j.
```

Indeed the two possible orders of adding and deleting a vertex have weights $`2^a{\mathbf 1}_{i\sim j}`$ and $`2^{a-1}`$. The vacuum term removes the leading diagonal. On a Paley graph the diagonal is $`O((a+1)2^a\sqrt p)`$ by expanding the common-neighborhood indicator and using the one-variable character bound. Each fixed $`S`$ gives a compression of a character matrix of norm $`O(\sqrt p)`$, and each row belongs to $`a`$ such groups. This yields the same order for the entire block.

**A difficulty at higher orders.**
The separate norms of $`{\mathsf L}`$ and $`{\mathsf R}`$ cost about $`\sqrt p`$ per operation at bounded levels. Applying that bound twice at every step of (4) loses the first cancellation. We will estimate the polynomial

```math
L_r(z)=\sum_{u=1}^J z^u ({\mathsf D}_r)_{[u]}
```

through a cyclic product formed before separating the coefficients. Here $`L_r`$ denotes the pivot deviation, distinct from $`{\mathsf L}`$. The rectangular factors will follow from (6).

## III · SIGN DISTRIBUTIONS — Projecting onto a prescribed set of bits

{law}
Fix $`c`$ distinct labels called pins. Draw $`m`$ ordered free labels uniformly without replacement outside them, with $`m+c\le p`$. Let $`\rho`$ be the density of their Paley signs with respect to the uniform law on the bits of a specified set $`\mathcal E`$ of pairs, each touching a free label. We can limit the set to pairs used in the calculation.

For $`E\subseteq\mathcal E`$ the Walsh character is $`\prod_{e\in E}\eta_e`$ in independent signs $`\eta`$. Take its graph on all $`m`$ free vertices, using just the free-free edges of $`E`$. Count the components that have no incident pin edge in $`E`$, including isolated vertices with no pin. Let $`\Pi_b`$ project orthogonally onto the characters where this count is $`b`$.

**Lemma 3 (Sign distribution).**

For $`m\ge1`$ and $`L=m+c+1`$,

```math
\left\lVert \Pi_b\rho\right\rVert_{L^2}
 \le 2^{|\mathcal E|/2} L^{13m} p^{-(m-b)/4}.\tag{7}
```

Each Fourier coefficient is $`S(E)/(p-c)_m`$, a sum over injections divided by the falling factorial. Theorem 11 on page 47 gives saving at least $`(m-b)/4`$. The ratio $`p^m/(p-c)_m\le L^m`$ since $`p\ge m+c`$. Sum squares over at most $`2^{|\mathcal E|}`$ characters. For $`m=0`$ only the constant is needed.

For a complex function $`F`$ using the same bits, its sum over injections is

```math
(p-c)_m\sum_b {\mathbb E}_{\rm unif}[(\Pi_b F)(\Pi_b \rho)] .
```

This is a bilinear identity in a real orthonormal basis. It allows us to bound a whole cyclic product through its values and the possible counts $`b`$.

## III · SIGN DISTRIBUTIONS — The observable for a complete pivot

{local}
Fix $`1\le r\le D`$, $`0\le\ell\le r`$, a clique $`Q`$ of $`c=r-\ell`$ common labels and two disjoint $`\ell`$-sets $`X,Y`$ outside $`Q`$. Put $`A=Q\cup X`$, $`B=Q\cup Y`$. The entry on a nonclique row or column is defined to be zero. For a further set $`T`$ of $`n`$ new labels disjoint from both endpoints, define the function

```math
P_{u,n}(X,Y;T)
 =\sum_{S\subseteq T}(-1)^{n-|S|}
 [z^u]{\mathsf D}_r^{\,G[Q\cup X\cup Y\cup S]}(A,B).\tag{8}
```

The superscript means to compute the entire pivot in the induced graph, including its own denominator. Thus $`P_{u,n}`$ is a table of values on a finite sign cube. The pins always form a clique.

**Lemma 4 (Local support).**

Let $`1\le u\le J`$ and put $`d_0=u-\ell-n`$. The observable vanishes if $`d_0<0`$. Otherwise, for $`K=D+J+\log(2+\log p)`$, it is bounded in absolute value by $`e^{C K u}`$. Every nonzero Walsh frequency on the local labels has the following properties.

- At least $`n-2d_0`$ new labels in $`T`$ are incident to a bit in the frequency.
- There are at least $`\ell-2d_0`$ disjoint paths from $`X`$ to $`Y`$ in its bit set with all internal labels in $`T`$. A direct edge is allowed.

The proof on page 46 uses a separator identity and cancellation of repeated labels. These are statements about which frequencies can occur. No norm of a pivot diagram enters them.

Boolean inversion of (8) gives the original coefficient by summing over all $`T`$. Only $`n\le u-\ell`$ can contribute. In particular, the size of the host graph used to define any one such function is at most $`r+u`$. The upper bound for its values does not depend on $`p`$.

## IV · CYCLIC TRACE — Closing a logarithmic number of sides

{trace}
Write $`L_{r,Q}`$ for the matrix on $`\ell`$-sets outside $`Q`$ with entries $`L_r(z)_{Q\cup X,Q\cup Y}`$ when $`X\cap Y=\varnothing`$, zero otherwise. Include all $`\ell`$-sets, with zero for noncliques. At $`\ell=0`$ this is a scalar. Each entry with overlap $`Q`$ belongs to exactly this block after restriction. By Cauchy--Schwarz on the restricted vectors,

```math
\left\lVert L_r(z)\right\rVert\le\sum_{\ell=0}^r
  \binom r\ell\max_{|Q|=r-\ell}\left\lVert L_{r,Q}\right\rVert .\tag{9}
```

Each $`r`$-clique is restricted $`\binom r\ell`$ times, so there is no $`p^c`$ cost.

Take the smallest even $`q\ge\max(4,\log p)`$. Use cyclic sets $`X_1,\ldots,X_q`$ of size $`\ell`$ with $`X_{q+1}=X_1`$. On side $`i`$ use $`n_i`$ auxiliary slots $`T_i`$ outside its two boundaries and the pins. For $`w_i=z`$ at odd $`i`$, $`w_i=\bar z`$ at even $`i`$, put

```math
\Phi=\prod_{i=1}^q
 \left(\sum_{u=\max(1,\ell+n_i)}^J
     w_i^u P_{u,n_i}(X_i,X_{i+1};T_i)\right).
```

Use ordered lists and divide by their factorials. Let $`\pi`$ range over partitions of the $`N=q\ell+\sum_i n_i`$ slots specifying exact equalities. Within each $`X_i,X_{i+1},T_i`$ taken together, all slots must be distinct. Both uses of $`X_i`$ are the same slots. Write $`m=|\pi|`$. With $`\Phi_\pi`$ the resulting function on $`m`$ free labels, symmetry gives

```math
\begin{aligned}
 {\operatorname{tr}}((L_{r,Q}L_{r,Q}^*)^{q/2})
 &=\sum_{\boldsymbol n,\pi}\frac{(p-c)_m}{(\ell!)^q\prod_i n_i!}\-2pt]
 &\quad{}\times\sum_b{\mathbb E}_{\rm unif}
       [(\Pi_b\Phi_\pi)(\Pi_b\rho)].
\end{aligned}\tag{10}
```

Impossible label counts are omitted. Each summand uses its own union of local bit sets.

## IV · CYCLIC TRACE — Counting entire components

{damage}

**Lemma 5 (Joint support).**

At homogeneous order $`U`$ in $`z,\bar z`$, a surviving character in $`\Phi_\pi`$ has $`U\ge\max(q,N)`$ and

```math
\boxed{\quad b\le 2d+3a+\ell,\qquad d=U-N,\quad a=N-m .\quad}\tag{11}
```

Here $`b`$ counts all unexposed free components as on page 10.

*Proof.* Choose contributing local characters and nonzero groups in Appendix A. Pick the orders $`u_i`$ giving this term. Put $`d_i=u_i-\ell-n_i`$, so $`d_i\ge0`$ and $`\sum d_i=d`$. A singleton slot is a slot alone in its class of $`\pi`$. At most $`a`$ components contain a nonsingleton class. Among those made entirely of singleton slots, at most $`\ell`$ meet every boundary since they must each meet $`X_1`$.

Assign each remaining unexposed component to one side. If it meets a boundary, choose a side $`i`$ where it meets $`X_{i+1}`$ but misses $`X_i`$. Otherwise all its vertices are auxiliary and lie on one side, since a bit between singleton auxiliary slots can occur only on their common side. Assign it there.

For each side let $`D_i`$ consist of free labels appearing on both sides $`i,i+1`$ without being in $`X_{i+1}`$. Then

```math
\sum_i |D_i|\le 2a .
```

Indeed a class with $`h`$ slots occupies $`h`$ disjoint intervals of sides, one side for an auxiliary slot or two consecutive sides for a boundary slot. A transition counted in $`D_i`$ goes between intervals. There are none if $`h=1`$, and at most $`h\le 2(h-1)`$ otherwise, including wraparound.

## IV · CYCLIC TRACE — The side where a component starts

{start}
*Completion of Lemma 5.*
On side $`i`$ take all the slots of each assigned component in $`T_i\cup X_{i+1}`$. This is a nonempty set. At most $`d_i`$ such sets contain a label repeated in the local abstract graph, by the excess count on page 46. Every remaining set consists of unique internal positions and possibly one or more unique terminal positions.

**Internal positions.**  An external neighbour label of an internal position must occur an even number of times among its external neighbours. Indeed its singleton slot is used only on this side. An odd multiplicity would give an exterior edge or an incident pin in the final character. It cannot lead to an unselected vertex of the same component since the component misses $`X_i`$ and we included all its other slots here.

**Terminal positions.**  Such a slot is used on two sides. A bit leaving its component can be cancelled by the next side only at a label of the common boundary (including the pins) or in $`D_i`$. Endpoint clique indicators also change only within-boundary bits. Thus the same parity conclusion holds outside the terminal boundary labels and $`D_i`$.

There is no abstract edge between two of the selected sets. Terminal-terminal edges are forbidden in the abstract graph. An edge involving an internal position would give an uncancellable bit between distinct components since both positions are unique here and their slots are singletons.

Lemma 10 of Appendix A now gives at most $`d_i+|D_i|`$ such sets in addition to the $`d_i`$ discarded ones. Thus

```math
b\le a+\ell+\sum_i(2d_i+|D_i|)\le 2d+3a+\ell .
```

This proves the joint count. New bits to additional pins can only decrease $`b`$. $`\square`$

The term $`\ell`$ pays for components meeting every boundary. A cycle with many sides pays this amount just once.

## IV · CYCLIC TRACE — A disk for the pivot polynomial

{disk}

**Proposition 6.**

Let $`\beta=1/4`$ and $`K=D+J+\log(2+\log p)`$. For a sufficiently large absolute $`C_1`$,

```math
{\mathcal R}=e^{-C_1 K}p^{-1+\beta},\qquad
 \sup_{|z|\le{\mathcal R}}\max_{r\le D}\left\lVert L_r(z)\right\rVert\le 1/4 .\tag{12}
```

**Proof.**

At fixed phase, separate homogeneous order $`U`$ in (10) and factor out $`|z|^U`$. For fixed local orders $`u_i`$ the product has $`L^2`$ norm at most $`e^{O(KU)}`$ by the local value bounds. Its projection is no larger. Apply (7) and Cauchy--Schwarz. At the stated radius the power of $`p`$ satisfies

```math
m-\frac{m-b}{4}-\frac34 U
 =\frac{b-3(U-m)}4\le\frac{\ell-d}4 .
```

Since $`U\ge q\ell`$ and $`q\ge\log p`$, $`p^{\ell/4}\le e^{U/4}`$.

Each side uses only bits involving at least one of its $`2\ell+n_i\le2u_i`$ slots outside the pins, with a local universe of size at most $`D+2J`$. Thus $`|\mathcal E|=O(KU)`$ even though the cycle can involve $`qJ`$ labels. Also $`\log(m+c+1)=O(K)`$ as $`U\le qJ`$. This accounts for every factor in (7).

There are at most $`(N+1)^N`$ equality partitions and $`(J+1)^{2q}`$ choices of auxiliary sizes and orders. The number of values of $`b`$ is at most $`U+1`$. These fit $`e^{O(KU)}`$ since $`U\ge q`$. Increasing $`C_1`$ leaves a geometric sum in $`U\ge q`$. It can be made at most $`(2^{-D}/4)^q`$ uniformly. Use $`\|L_{r,Q}\|^q\le{\operatorname{tr}}((L_{r,Q}L_{r,Q}^*)^{q/2})`$ and (9).

## V · FINITE PRECISION — The scalar quotient

{scalar}
For $`h\le J`$ group the coefficient $`f_{U,h}`$ by the $`n`$ distinct labels used outside a fixed clique $`U`$. Equivalently use the alternating subset sum of (8) with $`F_U`$ and fixed vertex set $`U`$ in place of a pivot and its boundaries. For a fixed choice of new labels the grouped function has absolute value at most $`e^{O(Kh)}`$, uniformly for $`|U|\le2D`$. Indeed expand $`1/Z`$ geometrically through order $`h`$. A subset of size $`j`$ has at most $`(2D+J)^j`$ choices with weight ratio at most $`2^{(2D+J)j}`$. The numbers of compositions and subsets in the alternating sum also fit the budget.

**Whole components.**  We claim that $`b\le h-n`$ for every contributing character, where $`b`$ includes isolated new labels without pin edges. In the exponential expansion of $`B_U/Z`$, keep $`U`$ fixed and take $`h`$ ordered additional positions with denominator $`h!`$. Omit edges internal to $`U`$. As on page 42, division by $`Z`$ removes precisely components disjoint from $`U`$. The alternating subset sum requires every one of the $`n`$ labels to occur. The additional positions may also repeat old labels.

An unexposed component all of whose labels occur once needs an exterior edge in the abstract graph for attachment. At the incident vertex the exterior neighbour appears evenly at its label. Toggle the edge between two such equal neighbours. Its status does not change attachment, since both meet the incident vertex, and its sign changes by $`C_{ii}=-1`$. This choice is independent of the toggle by freezing every edge except equal-label edges first. Thus every remaining unexposed component contains a repeated new label, giving the claim.

Apply (7) with $`U`$ pinned. The residual exponent is

```math
n-(n-b)/4-3h/4\le-(h-n)/2 .
```

The $`O(Kh)`$ bits and all choices other than the injections fit the same exponential cost, giving

```math
|f_{U,h}|\le e^{C_3Kh}p^{(1-\beta)h}\qquad (0\le h\le J).\tag{13}
```

The case $`n=0`$ is immediate. Thus the relative change from the constant term in (1) is less than $`1/2`$ for sufficiently large $`A`$. This proves nonnegativity and the objective bound.

## V · FINITE PRECISION — Reconstructing the rectangular blocks

{rebuild}
Put $`Q_r(z)=I+L_r(z)`$ for $`r\le D`$ and

```math
\widetilde B_{r+1,r}=Q_{r+1}{\mathsf R}_r Q_r^{-1}.
```

On the disk in (12) all inverses exist and $`\|\widetilde B_{r+1,r}\|\le 2\|{\mathsf R}_r\|`$. The incidence matrix satisfies
$`\|{\mathsf R}_r\|\le 2^{r/2}\sqrt{(r+1)p}`$ by row and column sums. Starting with $`\widetilde V_{aa}=I`$, set

```math
\widetilde V_{ar}(z)=\int_0^1 s^{a-r-1}
 \widetilde V_{a,r+1}(sz)\widetilde B_{r+1,r}(sz)\,\mathrm ds
 \quad(a>r).
```

This is the analytic solution to (6) with the indicated right side. The integral divides the coefficient of order $`j`$ by $`a-r+j`$. In particular $`\widetilde V_{ar}`$ agrees with $`V_{ar}`$ through order $`J`$. With $`\Delta=a-r`$,

```math
\sup_{|z|\le{\mathcal R}}\|\widetilde V_{ar}(z)\|
        \le e^{C_4D\Delta}p^{\Delta/2}.\tag{14}
```

**Positive comparison at the chosen activity.**
For $`t_0=\sqrt{z_0}`$ rescale degree $`a`$ by $`S_a=p^{-\alpha a/2}I`$. Define the unit lower matrix $`Y_{ar}=p^{-\alpha(a-r)/2}t_0^{a-r}\widetilde V_{ar}(z_0)`$ for $`a\ge r`$ and

```math
P=Y\,{\operatorname{diag}}\big(p^{-\alpha r}Q_r(z_0)\big)\,Y^{\mathsf T}.
```

By (14) the norms off the diagonal of $`Y`$ are bounded by $`\exp[-(A K/2-C_4D)(a-r)]`$. Summing block row and column norms gives $`\|Y-I\|\le1/4`$. Each real symmetric $`Q_r(z_0)`$ is at least $`3I/4`$. Hence

```math
\lambda_{\min}(P)\ge (3/4)^3 p^{-\alpha D}.\tag{15}
```

Only the artificial polynomial pivots are inverted analytically. The exact formal pivots only supply their Taylor coefficients.

## V · FINITE PRECISION — Bounding the two errors

{tails}
Fix levels $`a,b`$ and write $`b_0=\min(a,b)`$ in this paragraph. The normalized matrix $`{\mathsf{K}}_{ab}`$ is $`t^{|a-b|}`$ times a series in $`z=t^2`$. Compare with its partial sum through degree $`J`$ in that series, evaluated at $`t_0`$ and rescaled by $`S`$ on both sides.

**Comparison error.**
For a pivot $`r\le b_0`$ the product in $`P`$ uses

```math
G_{abr}(z)=\widetilde V_{ar}(z) Q_r(z)\widetilde V_{br}(z)^{\mathsf T}.
```

After extracting $`t^{|a-b|}`$ it is accompanied by $`z^{b_0-r}`$. Agreement through degree $`J`$ follows from page 17. The discarded Taylor terms of $`G_{abr}`$ start at $`j=J-b_0+r+1\ge H+1`$. By the matrix Cauchy bound from (14), putting $`v=(a+b)/2-r`$, their cost after all rescalings is at most

```math
4 e^{-AKv+2C_4Dv} p^{-\alpha r}
       (z_0/{\mathcal R})^j,\qquad
 z_0/{\mathcal R}\le e^{-(A-C_1)K}p^{-(\beta-\alpha)}.
```

The factor four covers the geometric tail. By (2),
$`(\beta-\alpha)(H+1)\ge\alpha D`$.
Summing over levels and pivots therefore costs at most $`p^{-\alpha D}/64`$ for sufficiently large $`A`$.

**Moment error.**
Put $`w=|A_0\cap B_0|`$ for row and column cliques of sizes $`a,b`$, and $`v'=(a+b)/2-w`$. The order in the partial sum is $`b_0-w+h`$. Every retained moment term belongs to it since $`H_U\le J-D`$. For omitted $`h>H_U`$ use (13). At fixed $`a,b,w,h`$ the square root of the product of row and column counts is at most $`e^{O(Dv')}p^{v'}`$, by choosing the shared and new labels. The ratio $`g(A_0\cup B_0)/\sqrt{g(A_0)g(B_0)}`$ costs $`e^{O(Dv')}`$. Including $`p^{-\alpha(v'+w)}z_0^{v'+h}`$ gives at most

```math
e^{-(A-O(1))K(v'+h)}p^{-\alpha w-(\beta-\alpha)h}.
```

This also permits a mask depending on the union. Summing costs at most $`p^{-\alpha D}/64`$.

## VI · CONDITIONING — One estimate for all common neighbourhoods

{linkmask}
We now prove the simultaneous part of Theorem 1. Let $`s=|Q|`$, $`b=|B|`$ and $`s+b\le R`$. We may drop excluded vertices outside $`N(Q)`$ or keep them among the extra pins. Let $`G'=L_Q\setminus B`$.

**Link estimates.**  The disk estimate on page 15 and the scalar estimate on page 16 hold on $`G'`$ with $`p`$ unchanged and $`K`$ replaced by $`K'=K+R`$. To verify this, do the same calculation on $`G'`$ using only actual local cliques. In a sign sum for the trace or a scalar coefficient, add the $`s+b`$ external fixed labels as pins. Require all free labels to avoid them. The $`m`$ new positions must pass the mask

```math
\mathcal M=\prod_{i=1}^m\prod_{v\in Q}\frac{1+\eta_{iv}}2.
```

On the sign cube the mask uses only new sign coordinates, disjoint from every bit in the original local observable. Multiplication by it cannot erase an old active position, and its norm as a multiplier is at most one. It can only add pin bits, so the number of unexposed components cannot increase. Both support arguments still apply. The new count of bits increases the exponential estimates only to $`e^{O(K'U)}`$ in the trace and $`e^{O(K'h)}`$ for scalar order $`h`$. No union bound over the choices of $`Q,B`$ is needed. The formal incidence estimates use at most $`p`$ neighbours.

**Fresh link table.**  At local activity $`w=2^s z_0`$ put $`\widehat y_V=g(V)w^{|V|}\sum_{j=0}^H f^{G'}_{V,j}w^j`$ on $`G'`$. As $`s\le K'`$, $`w`$ meets the earlier estimates after increasing $`A`$. In the same coordinates as page 17, dividing a row of size $`a`$ by $`\sqrt{g_a}w^{a/2}`$ and multiplying by $`p^{-\alpha a/2}`$, its moment matrix has minimum eigenvalue at least $`p^{-\alpha D}/3`$. This follows from (15) and both errors on page 18.

The table to be certified is the one already generated on $`G_p`$. We compare it with this fresh table in the next two steps.

## VI · CONDITIONING — An exact identity before cutting off

{linkproduct}
Use a formal variable $`z`$ and $`w(z)=2^s z`$. For a clique $`V`$ in $`G'`$ let $`v=|V|`$. Define $`A_V`$ by the formal conditional numerator divided by $`g(Q)z^s g(V)w(z)^v`$. Thus

```math
A_V(z)=\sum_J(-1)^j g_j\,2^{(s+v)j}z^j F_{Q\cup V\cup J}^{G_p}(z).
```

Here $`J`$ in the sum denotes a subset of $`B`$ of size $`j`$ whose union with $`Q,V`$ is a clique. The letter $`J`$ outside such sums still denotes the precision horizon. Put

```math
A_\varnothing(z)=Z_{G'}(w(z))/Z_{G_p}(z).
```

Inclusion-exclusion on the full clique law gives

```math
A_V(z)=A_\varnothing(z)\, F_V^{G'}(w(z)).\tag{16}
```

Indeed, a clique containing $`Q`$ and avoiding $`B`$ consists of $`Q`$ and a clique in $`G'`$. Its weight factors into $`g(Q)z^s`$ and the residual weight at activity $`2^s z`$. This proves the formula as a formal identity, without any convergence assumption.

Let $`\widetilde A_V`$ replace each quotient in the sum by its prescribed Taylor polynomial as in (1). The constant quotient for the empty set is one. Both $`\widetilde A_\varnothing`$ and $`\widetilde A_V`$ start at one. Formula (16) implies

```math
E_V(z)=\widetilde A_V(z)-\widetilde A_\varnothing(z)
             \sum_{j=0}^H f_{V,j}^{G'}w(z)^j=O(z^{H+1}).
```

Every retained term has order at most $`2J+R`$. The coefficient of order $`h\ge1`$ in either truncated numerator, or their indicated product with a fresh Taylor polynomial, has absolute value at most

```math
e^{C_5 K'h}p^{(1-\beta)h}.
```

Indeed use (13) with at most $`2D+R`$ fixed clique vertices for the global quotient and the mask argument for the link. Factors from $`g_j2^{(s+v)j}`$, subset choices, activity scaling and at most $`h+1`$ convolution terms fit the displayed exponential.

## VI · CONDITIONING — Paying for the discrepancy only once

{linkcost}
At $`z_0`$ every $`\widetilde A_V`$ differs from one by less than $`1/2`$, increasing $`A`$ once. In particular the event mass is positive, the conditional moments are nonnegative, and for each residual clique

```math
\frac{L(E_{Q,B}x_V)}{L(E_{Q,B})}
  =g(V)w^{v}\left(\sum_{j=0}^H f_{V,j}^{G'}w^j+
                        \frac{E_V(z_0)}{\widetilde A_\varnothing(z_0)}\right),
 \qquad w=2^s z_0 .
```

Noncliques still give zero. The parent and fresh tables need not agree exactly.

To compare matrices in the scaled coordinates, take levels $`a,b'`$ with intersection size $`l`$, and put $`\nu=(a+b')/2-l`$. At order $`h\ge H+1`$ the square root of the maximum row count times the maximum column count is at most $`e^{O(D\nu)}p^\nu`$. The ratio of clique weights costs $`e^{O(D\nu)}`$. Apply the coefficient bound on page 20 and include $`w^\nu z_0^h p^{-\alpha(\nu+l)}`$. The matrix norm for this piece is at most

```math
2e^{-(A-O(1))K'(\nu+h)}
       p^{-\alpha l-(\beta-\alpha)h}.
```

The choice $`(\beta-\alpha)(H+1)\ge\alpha D`$ gives an upper bound of $`p^{-\alpha D}/12`$ after summing all pieces and increasing $`A`$. The conditional matrix retains minimum eigenvalue at least $`p^{-\alpha D}/4`$ in these coordinates. This finishes the proof of Theorem 1. $`\square`$

### Compatibility along a branch

With the original table in the numerator, successive legal conditioning operations telescope. For example the two probabilities of including $`u`$ and then $`v`$ multiply to $`L(E_{Q,B}x_ux_v)/L(E_{Q,B})`$. They agree in reverse order. The same argument works with exclusions, within the stated budget. This yields a joint recursion on all histories of length at most $`R`$. Only the proof compares with a fresh table. Replacing a conditional table by the fresh one at each step need not preserve identities between different histories.

## VII · THE FULL MATRIX — Continuing in the singleton mean

{newlaw}
The next result uses a different table. Throughout this part $`p`$ is prime and $`p\equiv1\bmod4`$. Set $`q(z)=F_{\{v\}}(z)`$, independent of $`v`$, and define

```math
w=zq(z),\quad z=z(w),\quad
 A_U(w)=F_U(z(w))q(z(w))^{-|U|},\quad
 V(w)=\left.\frac{z}{w}\frac{\mathrm dw}{\mathrm dz}\right|_{z=z(w)}.
```

The inverse here is formal. For all cliques use the common rule

```math
y_U^{[H]}(w)=g(U)w^{|U|}[A_U(w)]_{\le H} .\tag{17}
```

All noncliques have moment zero. Brackets truncate the series before evaluation. Only coefficients through $`H`$ of the old $`F_U`$ are needed, including for the inverse after extracting a factor $`w`$. This operation precedes truncation. It differs from evaluating the old polynomial at a new argument.

Let $`S=\sum_i x_i`$ and $`\mu=pw`$. For the functional in (17),

```math
L_H(S)=\mu,\qquad
 \frac{L_H((S-\mu)^2)}{\mu}=[V(w)]_{\le H+1} .\tag{18}
```

Indeed $`A_{\{v\}}=1`$. Under the exact law $`\operatorname{Var}(S)=p z w'(z)`$ by differentiation. In the variance divided by $`\mu`$, every edge series has one additional power of $`w`$. This gives (18) exactly, including the term $`-\mu`$.

**Coordinates.**  Denote the moment matrix on clique levels $`0,\ldots,D`$ by $`M_H`$ and let

```math
T_{AA}=\frac{1}{\sqrt{g(A)}\,w^{|A|}p^{|A|/2}},\quad
 N_H=T M_H T,\qquad \mathcal{D}=w\partial_w.
```

The scaling is part of the definition of $`N_H`$ when differentiating. Both the constant and the linear statistic $`S`$ will be used to control its other directions.

## VII · THE FULL MATRIX — A relative estimate along the entire path

{paththm}

**Theorem 7 (Mean parametrization).**

Let $`D\ge3`$, $`n=H+1\ge D`$, $`K_0=D+n+\log(2+\log p)`$, $`L=4(n+1)`$, and put

```math
\boxed{\quad\alpha=\frac{n+1}{4(n+D-1)},\qquad
 0<w\le e^{-A K_0}p^{-1+\alpha} .\quad}\tag{19}
```

An absolute $`A`$ suffices for all of the following. The table (17) has positive clique entries, mean $`\mu`$ and $`|L_H((S-\mu)^2)/\mu-1|\le1/4`$. At every point of this interval $`P=N_L`$ is positive definite and, for $`j=0,1`$,

```math
\boxed{\quad
 \left\|P^{-1/2}\mathcal{D}^j(N_H-P)P^{-1/2}\right\|\le1/4 .\quad}\tag{20}
```

In particular $`M_H`$ is positive definite on the clique rows.

The derivative in (20) acts on the difference between the two paths. No monotonicity of their eigenvalues is required. The longer table is a comparison used only in the proof. For any test vector $`b`$, minimizing the quadratic form at $`b+c_0 e_\varnothing+c_1 h_1`$ over $`c_0,c_1`$ preserves the bounds $`3/4`$ and $`5/4`$ relative to $`P`$. Here $`h_1`$ is constant $`p^{-1/2}`$ on the singleton level and zero elsewhere. Thus the estimate also controls the Schur complement after removing the constant and the total count, including the effect of their couplings to the other rows.

At $`n=8D`$ the old exponent was $`2/9`$. The new one is $`(8D+1)/(4(9D-1))`$. For $`D=3`$ this is $`25/104`$. These comparisons concern the same Taylor budget. The theorem makes no assertion about arbitrary conditioning of (17). Section VI concerns (1).

## VII · THE FULL MATRIX — The longer path and its inverse

{longpath}
*Proof of Theorem 7.*
Put $`\tau=p^{3/4}w`$, $`\delta=1/4-\alpha`$ and use $`x=p^{3/4}z`$. Thus $`\tau\le e^{-A K_0}p^{-\delta}`$ and

```math
(L+1)\delta\ge\alpha D,\qquad
 n\delta+1/4=\alpha(D-1),\qquad 1/8\le\alpha<1/4 .
```

All constants below are absolute. Factors $`e^{O(K_0 n)}`$ can be absorbed by $`\tau^n`$'s exponential factor since $`D\le n`$.

Use polynomials through order $`L+2`$ for $`q`$ and $`F_U`$ in $`x`$. By (13) their coefficients of order $`j`$ are at most $`e^{O(K_0 j)}`$. On $`|x|\le r=e^{-C K_0}`$, $`C`$ large, they are within $`1/(100(D+1))`$ of one, as is $`(xq)'`$ in this variable. By Rouché's theorem $`xq=\tau`$ has a unique small analytic inverse on $`|\tau|\le r/2`$. Its coefficients agree to the needed orders with the formal inverse. Cauchy's bound gives $`e^{O(K_0 j)}`$ for positive-order coefficients of $`A_U,V`$ in $`\tau`$ through $`L+1`$. This proves the scalar assertions after increasing $`A`$.

Let $`B_{aa}=\min(1,\mu)^{a/2}I`$. We claim

```math
B P B\succeq e^{-C'K_0 n}\max(1,\mu)^{-D} I .\tag{21}
```

For this comparison use $`z=p^{-3/4}x(\tau)`$ from the finite inverse, so $`z/w`$ is positive and close to one. Start with the artificial pivots from pages 15 and 17 at precision $`J=D+L`$. Increase $`C`$ to stay inside their disk. In the coordinates of $`N_L`$ with $`z`$ in place of $`w`$ the comparison matrix is

```math
Y{\operatorname{diag}}((pz)^{-r}Q_r)Y^{\mathsf T},
 \qquad Y_{ar}=p^{-(a-r)/2}\widetilde V_{ar}(z).
```

Changing the row scale back to $`w`$ multiplies each side by $`(z/w)^a`$ at level $`a`$.

## VII · THE FULL MATRIX — Two vectors of smaller inverse norm

{vectors}
The blocks of $`Y`$ and its inverse cost at most $`e^{O(D^2)}`$, by (14) and the finite triangular inverse summed over increasing index chains. Conjugation by $`B`$ decreases each strictly lower block bound. The comparison therefore satisfies (21) with room for an absolute factor. The scaled errors cost at most $`e^{O(K_0n)}\tau^{L+1}`$. Indeed the proof on page 18 now has $`(pz)^{-r}`$ in the pivot tail and $`(pz)^{-l}`$ on entries of overlap $`l`$. The two factors from $`B`$ bound these by $`e^{O(D)}`$. Each remaining tail begins at $`L+1`$ in $`x`$ and Cauchy costs $`e^{O(K_0n)}`$. Replacing the finite old table at $`z(w)`$ by (17) at length $`L`$ incurs the same bound, by Taylor agreement and Cauchy on the inverse disk, using the row and column count on page 18. This proves (21) by $`(L+1)\delta\ge\alpha D`$.

For $`\mu\ge1`$ write $`h_A=\sqrt{g(A)}p^{-|A|/2}`$ and $`b_A=|A|h_A`$. The restriction $`h_a`$ has norm at most $`e^{O(D^2)}`$. We will show

```math
\begin{aligned}
 \|P^{-1/2}h\|&\le e^{O(K_0n)}(1+\mu^{D/2}p^{-1/4}),\\
 \|P^{-1/2}b\|&\le e^{O(K_0n)}(\sqrt\mu+\mu^{D/2}p^{-1/4}).
\end{aligned}\tag{22}
```

These estimates need an average over the pin set. To state it, extend $`F_U`$ to arbitrary distinct pins by the attached expansion on page 16, omitting all edges within $`U`$. Use the root mean square over ordered distinct tuples, or equivalently over subsets of the same size. We shall prove

```math
\|[\tau^j](A_U-1)\|_{\rm rms}
        \le e^{O(K_0n)}p^{-1/4}\quad (0\le j\le L+1).\tag{23}
```

Restricting to cliques with their indicator cannot increase the unconditioned mean square.

## VII · THE FULL MATRIX — Connected terms and a second moment

{joint}
For a nonempty set of pins $`T`$ define $`\kappa_T`$ by summing *connected* graphs on $`T`$ and $`j`$ additional positions, with no edges among pins, arbitrary additional labels, weights $`C_G`$ and factor $`z^j/j!`$. An isolated pin contributes the constant one for $`|T|=1`$. The component decomposition of the attached expansion is

```math
F_U=\sum_{\pi\ \mathrm{partition\ of}\ U}\ \prod_{T\in\pi}\kappa_T,\qquad
 A_U=\sum_{\pi}\ \prod_{\substack{T\in\pi\\ |T|\ge2}}
       \frac{\kappa_T(z(w))}{q(z(w))^{|T|}} .\tag{24}
```

Labels in different factors may coincide. This is why the product is exact. Each singleton factor has disappeared from the second expression.

Work first with the coefficient of $`x^j`$ in a factor $`\kappa_T`$, $`s=|T|\ge2`$. The part in which fewer than $`j`$ new labels occur is $`O(e^{O(K_0n)}p^{-1/2})`$ uniformly. The equal-label toggle on page 16 preserves connectivity since the toggled endpoints have a common neighbour. With $`i<j`$ new labels the exponent after scaling is at most $`-(j-i)/2`$. For the injective terms take any one connected graph on the positions and square its sum, averaging over distinct pins. There are $`s+2j-a`$ labels after identifying $`a`$ cross-copy coincidences. If $`a=0`$ the union is connected. After division by $`p^{s+3j/2}`$ the exponent from Theorem 11 is at most $`(o-s)/4`$, where $`o`$ counts odd components. Here $`o\le1`$, with $`o=0`$ for $`s=2`$.

If $`a>0`$, a component without a pin must contain a repeated label. Indeed a singleton auxiliary occurs in only one copy and every incident edge there survives. Follow a path to a pin up to the first repeated label. Thus $`o\le s+a`$ and the exponent is at most $`(o-s-3a)/4\le-1/2`$. The ratio between powers and falling factorials for the pins costs $`e^{O(K_0 n)}`$ or less. This proves a root mean square saving $`p^{-1/4}`$ for each factor.

## VII · THE FULL MATRIX — How the count enters the comparison

{radial}
Bounds for a product on disjoint pin sets multiply in root mean square up to the cost of restricting independent tuples to be jointly distinct. Indeed drop the cross restrictions in a nonnegative sum. Factors from the number of graphs, equality patterns, normalizations and Theorem 11 remain $`e^{O(K_0n)}`$ over the entire product, since the total orders and total number of pins are $`O(n)`$ and the sum of squares of their sizes is $`O(n^2)`$. Scalar substitution and division in (24) preserve these bounds by the inverse disk estimate. Terms with at least two nonsingleton factors thus save $`p^{-1/2}`$ in root mean square. This proves (23). We can assume $`p\ge 4D`$ in the case $`\mu\ge1`$, by (19). For smaller $`p`$ we use only the uniform scalar bound as explained below.

Now $`Pe_\varnothing`$ has entries $`h_A[A_A]_{\le L}`$, where the first $`A`$ in $`A_A`$ denotes the quotient in (17). Hence its distance to $`h`$ is at most $`e^{O(K_0n)}p^{-1/4}`$ by (23), and its inverse norm is one. For the other vector use the exact differentiated law

```math
(P\,\mu(h_1-e_\varnothing))_A
  = h_A\left[V(w)(|A|A_A+\mathcal{D} A_A)\right]_{\le L}
    +R_A .
```

Equality through order $`L`$ follows by taking the covariance of $`x_A`$ with $`S`$ under the formal law. The remaining term has order $`L+1`$ and norm at most $`e^{O(K_0n)}p^{1/4}\tau^{L+1}`$. It comes from multiplying the last retained terms by $`\mu=p^{1/4}\tau`$. In fact these terms are differences of a neighbour average and $`[A_A]_L`$.

We can sharpen this remainder by (23). On level $`a`$ the extra coefficient before multiplying by $`\mu`$ is

```math
h_A[\tau^L]\left(\frac{2^a}{p}\sum_{v\in N(A)} A_{A\cup\{v\}}-A_A\right).
```

It has norm at most $`e^{O(K_0n)}p^{-1/4}`$ by Cauchy--Schwarz and counting each enlarged clique $`a+1`$ times.

## VII · THE FULL MATRIX — Which terms can couple the two sides

{decomp}
Consequently $`\|R\|\le e^{O(K_0n)}\tau^{L+1}\le e^{O(K_0n)}p^{-1/4}`$. All terms containing $`A_A-1`$ or $`\mathcal{D} A_A`$ have the same last bound by (23). The inverse norm squared of $`P\mu(h_1-e_\varnothing)`$ is $`\mu[V]_{\le L+1}`$ by (18). Since $`[V]_{\le L}`$ is bounded away from zero, (21) proves (22).

Consider a coefficient of order $`j`$, $`n\le j\le L`$, in the disjoint part of $`P-N_H`$, with the factor $`\tau^j`$ removed. For rows of sizes $`a,d`$ it has entries

```math
h_A h_B\, 2^{ad}{\mathbf 1}_{A\cap B=\varnothing,\ A\cup B\in{\mathcal K}}\,
                  [\tau^j] A_{A\cup B}.
```

We claim the following decomposition of the entire coefficient, simultaneously over levels:

```math
h v^{\mathsf T}+v h^{\mathsf T}+\gamma b b^{\mathsf T}+E ,
 \quad
 \|v\|+|\gamma|\le e^{O(K_0n)}p^{-1/4},\quad
 \|E\|\le e^{O(K_0n)}p^{-1/2} .\tag{25}
```

Here $`v`$ can depend on $`j`$. All multi-factor terms in (24) go into $`E`$ by the Hilbert--Schmidt bound, as do the noninjective parts of a single factor. Counts of subsets of a union and the weights $`g_a,g_d,2^{ad}`$ fit the exponential cost.

For a single remaining factor call its pin set $`T`$ active. Expand the cross-edge requirement as $`\prod_{i\in A,k\in B}(1+\chi(i-k))`$ on disjoint rows. A selected edge with an inactive endpoint already saves $`p^{-1/2}`$ in operator norm. Indeed fix every row and column coordinate except its two ends. The other factors separate into bounded functions of those ends, since the factor on $`T`$ is uniformly bounded by $`e^{O(K_0n)}`$ by the scalar argument. The character matrix has norm $`\sqrt p`$. Restrictions to avoid fixed labels or form a clique are diagonal masks.

## VII · THE FULL MATRIX — One active vertex on one side

{onepin}
To sum these slice bounds apply Cauchy--Schwarz to the remaining $`a-1,d-1`$ coordinates, costing $`p^{(a+d-2)/2}`$ before the normalization $`p^{-(a+d)/2}`$. Ordered tuples can be used throughout, with factorial costs $`e^{O(K_0 n)}`$. We may remove cross restrictions excluding overlaps involving inactive vertices at operator cost $`e^{O(K_0 n)}/p`$ by the row and column count. In the remaining terms we retain the *full* cross product on the active pins and their distinctness. Thus the active pins form a clique. Unused coordinates just lift a kernel on $`u=|T\cap A|`$ and $`v'=|T\cap B|`$ active coordinates to the full rows. Such a lift costs at most $`e^{O(K_0 n)}`$ in normalized operator norm by Cauchy--Schwarz on each side.

If $`T`$ lies on one side, its contribution is of the form $`v h^{\mathsf T}`$ or its transpose with the norm in (25), by (23). The sum over choices of $`T`$ on that side is independent of the opposite size. For $`u=v'=1`$ the connected sum is constant on an edge by affine symmetry. Its absolute value is at most $`e^{O(K_0 n)}p^{-1/4}`$ by the two-pin bound and the density of edges. Replacing $`2{\mathbf 1}_{i\sim k}`$ by one costs $`O(p^{-1/2})`$ in normalized norm. The $`ad`$ choices give $`\gamma b b^{\mathsf T}`$ with one common scalar for all blocks.

Suppose $`u=1`$, $`v'\ge2`$. For a single injective connected term let $`K`$ be the matrix on active cliques, including the full active cross product, scaled by $`p^{-(1+v')/2}`$ and by $`p^{-3l/4}`$ for its $`l`$ auxiliary positions. Its squared Hilbert--Schmidt norm is at most $`e^{O(K_0 n)}p^{-1/2}`$. The two nonconstant eigenspaces of $`KK^{\mathsf T}`$ on vertices have multiplicity at least $`(p-1)/2`$, by the affine symmetry on page 3. This suffices on their sum.

## VII · THE FULL MATRIX — Four copies of a connected term

{four}
To bound the constant direction in the previous case, square the average over the single vertex. This uses two copies with $`v'`$ shared pins and two separately summed single vertices. Expand the two active cross products, and the indicator of a clique on the shared pins if needed. Every copy still has its connected core without any pin--pin edges. With $`a_0`$ coincidences beyond the shared pins, the exponent after normalization is at most

```math
(o-v'-2-3a_0)/4
```

by Theorem 11, where $`o`$ counts the odd components on all distinct labels. For $`a_0=0`$ the union is connected, of even order when $`v'=2`$, and the bound is at most $`-1`$. For $`a_0>0`$ one has $`o\le v'+a_0`$, since every component must meet a shared pin or a repeated label. A singly occurring position outside the shared set keeps every core edge up to its first such encounter. This again gives at most $`-1`$, as needed for the squared norm. The case $`v'=1`$, $`u\ge2`$ follows by transposing.

It remains to prove the operator saving $`p^{-1/2}`$ when $`u,v'\ge2`$. Work on ordered tuples and omit the within-boundary clique restrictions by compression. Let $`s=u+v'`$. For a connected core as above take the fourth trace $`{\operatorname{tr}}((KK^{\mathsf T})^2)`$, with $`K`$ now scaled by $`p^{-s/2-3l/4}`$. Four alternating boundaries have sizes $`u,v',u,v'`$. Each side consists of two adjacent boundaries and $`l`$ auxiliary positions. All slots within a side are distinct. A boundary slot is shared by the two sides that use it. Each side may also select any cross edges between its two boundaries in the character expansion.

Before further identifications there are $`2s+4l`$ slots. Put $`a_0`$ equal to the loss of labels and $`b_0`$ equal to the total number of components after reducing edge multiplicities modulo two, including isolated vertices. The power of $`p`$ in this trace contribution is at most

```math
\frac{b_0-2s-3a_0}{4}.
```

We prove it is at most $`-2`$. The fourth root then gives the asserted norm bound.

## VII · THE FULL MATRIX — Where an edge can cancel

{ports}
Let $`r_0\le a_0`$ count classes containing more than one slot. At most $`r_0`$ components contain one of them. Every other component contains a boundary slot because a singly occurring auxiliary keeps its incident edges on a path to a boundary or a repeated class. Thus $`b_0\le 2s+a_0`$, sufficient for $`a_0\ge4`$. If $`a_0=0`$, the four connected cores form one component of even order. Use zero odd components in place of $`b_0`$ in the exponent.

Suppose $`1\le a_0\le3`$. Mark a boundary if a repeated class occurs on both its incident sides outside the common boundary, with at least one of those occurrences auxiliary. Every component consisting of singly occurring slots must meet a marked boundary. Indeed some side meets the component and its exterior, since otherwise connectivity around the cycle would leave no repeated class. A core edge crossing out of this component must cancel. Its singleton end must lie on a boundary, and the cancellation must occur on the neighbouring side. The other end cannot be on the shared boundary, and must be auxiliary on the first side because the core has no pin--pin edges. This proves the claim even when extra cross edges are selected.

A class of two slots marks at most one boundary. Its slots occupy disjoint intervals of one or two sides, and only transitions between intervals can mark. Two transitions require two boundary slots, which mark nothing. A class of three slots marks at most two boundaries except when one slot is on a boundary and the other two are auxiliary on the opposite two sides. In this exceptional case it can mark three.

- At $`a_0=1`$ we get $`b_0\le1+\max(u,v')\le2s-5`$.
- At $`a_0=2`$ at most two marks give $`b_0\le2+2(s-2)=2s-2`$. For the exceptional triple both sides using its boundary have no repeated auxiliary. Every core edge on them survives and connects to the repeated class. Only the opposite boundary can support other components, again sufficient.
- At $`a_0=3`$ we need $`b_0\le2s+1`$. This follows directly if $`r_0=1`$. For three pairs at most three boundaries are marked, missing at least two slots. For a triple and a pair, either the same holds or a boundary slot is itself repeated and cannot count toward a singleton component.

This finishes (25). The fourth trace has only $`O(n)`$ slots, so all choices fit $`e^{O(K_0 n)}`$.

## VII · THE FULL MATRIX — Combining variance and transverse bounds

{sumall}
Suppose $`\mu\ge1`$. By (21), (22) and (25), sandwiching the disjoint coefficient by $`P^{-1/2}`$ costs at most

```math
e^{O(K_0 n)}\left[
  p^{-1/4}(\mu^{D/2}+\mu)+p^{-1/2}\mu^D\right].
```

Indeed a factor $`h`$ costs $`1+\mu^{D/2}p^{-1/4}`$ up to the common exponential, and the two $`b`$ factors together cost at most twice $`\mu+\mu^D p^{-1/2}`$ up to that factor. Here it matters that we treat the levels jointly before taking the norm.

For overlap $`l\ge1`$, factor out $`\mu^{-l}`$ in addition to $`\tau^j`$. At $`l=1,2`$ split by the common set, as on page 12. For each fixed common vertex or edge the squared average of the error over completions to a clique is bounded by (23) squared up to $`e^{O(K_0n)}`$, with the indicator of a clique in the average. Indeed these sums are constant on vertices or on ordered edges, which have positive density, by symmetry of the *full* coefficient. The two remaining row normalizations contribute $`p^{-(a+d-2l)/2}`$. Hence the Hilbert--Schmidt bound per common set saves $`p^{-1/4}`$. Summing by restricted vectors costs at most $`2^{O(D)}`$. For $`l\ge3`$ use the uniform scalar estimate and the row and column count instead.

Multiplying by $`\tau^j`$ and summing over $`j`$ now bounds either norm in (20) by

```math
e^{O(K_0 n)}\tau^n
 \big(p^{-1/4}\mu^{D-1}+p^{-1/2}\mu^D+\mu^{D-3}\big).
```

The logarithmic derivative costs at most $`L+D`$, since a term scales as $`\tau^j\mu^{-l}`$. Use $`D/2\le D-1`$, $`n\delta+1/4=\alpha(D-1)`$, $`\alpha\le1/4`$ and $`2\alpha\ge1/4`$. Every power of $`p`$ is nonpositive at the upper endpoint. Increase $`A`$ to get (20).

If $`\mu<1`$, multiply on both sides by $`B`$ after differentiating. Then $`\mu^{-l}`$ is harmless. Uniform coefficient bounds alone give $`e^{O(K_0 n)}\tau^n`$ including the inverse cost by (21). This proves the result. $`\square`$

## VIII · A CRITICAL SCALE — Where the original path first loses positivity

{phase}
Return to (1) with a common cutoff. Write $`p=x_0^2+y_0^2`$, $`y_0`$ even, $`c_p=1-2y_0^2/p`$. Put $`D\ge1`$, $`D=o(\sqrt{\log p})`$, and

```math
n=8D,\quad H=n-1,\quad z=\lambda p^{-7/9},\quad
 m=pz,\quad \rho=p^{3/4}z=\lambda p^{-1/36}.
```

The next statement is uniform for $`1\le m`$ and $`\lambda\le e^{C D}`$ for any fixed $`C>0`$. The table is restricted to clique rows.

**Theorem 8 (First loss for a common cutoff).**

There is an invertible real congruence under which the original moment matrix is

```math
I-\theta\, e e^{\mathsf T}+E,\qquad
 \theta=\frac{\lambda^{9D}}{D!}\left(\frac{c_p}{12}\right)^{2D},
 \qquad \|E\|\le p^{-1/36+o(1)} .\tag{26}
```

Here $`e`$ is the unit constant vector on the top level, zero elsewhere. For any fixed $`\eta>0`$, along primes with $`|c_p|\ge\eta`$, the first activity at which the matrix ceases to be positive definite is

```math
z_{\rm first}=(1+o(1))p^{-7/9}\,
                  (D!)^{1/(9D)}(12/|c_p|)^{2/9}.
```

At any fixed relative distance below this value the matrix is positive definite throughout the shorter interval. Just above it there is exactly one negative eigenvalue. The congruence describes inertia, not the original eigenvalues. All individual clique moments through degree $`2D`$ remain positive here by (13).

The mean path with the same cutoff from Theorem 7 passes this scale for $`D\ge3`$. Indeed the exponent gain is $`17/(36(9D-1))`$, which times $`\log p`$ dominates $`O(D+\log(2+\log p))`$. The original singleton is $`z(1+o(1))`$ throughout the window, so this is a comparison at matched objectives.

## VIII · A CRITICAL SCALE — One missing coefficient as a matrix

{firstproof}
*Proof of Theorem 8.*
All costs of size $`e^{O(D^2+D\log(2+\log p))}`$ are $`p^{o(1)}`$. Use the row scale $`T`$ on page 22 with $`z`$ in place of $`w`$, and write $`N^o_i`$ for the scaled original matrix at cutoff $`i`$. Let $`Y`$ be the triangular matrix of page 24 at $`z`$, with precision $`J=D+n`$, and set $`U={\operatorname{diag}}(m^{a/2}I)Y^{-1}`$. The comparison of pages 17--18 gives

```math
U N^o_n U^{\mathsf T}=I+O_{\rm op}(p^{-1/36+o(1)}).
```

Indeed $`\|Q_r-I\|\le p^{-1/36+o(1)}`$ by Cauchy on (12). Before applying $`U`$, the scaled comparison error is at most $`p^{o(1)}\rho^{n+1}`$, since $`m\ge1`$. The inverse costs $`m^D p^{o(1)}`$ on the two sides together and $`m^D\rho^n=\lambda^{9D}`$.

The difference $`N^o_n-N^o_{n-1}`$ has norm at most $`p^{o(1)}\rho^n`$, by (13) and the same row counts. In this difference only, replace $`Y^{-1}`$ by $`Y(0)^{-1}=\exp(-{\mathsf R}/\sqrt p)`$ on the truncated levels. The error after congruence is at most $`p^{-1/36+o(1)}`$ by (14), Cauchy and the triangular inverse estimate. Every overlap $`l\ge1`$ contributes at most $`p^{o(1)}m^{D-l}\rho^n\le p^{-2/9+o(1)}`$. Every output block except $`(D,D)`$ costs at most $`p^{o(1)}m^{D-1/2}\rho^n\le p^{-1/9+o(1)}`$.

For a disjoint union of size $`a+d`$, replace $`p^{-3n/4} f_{A\cup B,n}`$ by

```math
[X^n]\phi(X)^{a+d},\qquad
 \phi(X)=\sum_{j=0}^n p^{-3j/4} f_{\{v\},j}X^j .
```

The root mean square error is $`p^{-1/4+o(1)}`$ by the first identity of (24) and page 26. This also bounds the normalized Hilbert--Schmidt error up to $`p^{o(1)}`$.

## VIII · A CRITICAL SCALE — The top finite difference

{difference}
With the coefficient now scalar, replace $`2^{ad}{\mathbf 1}_{A\cap B=\varnothing,\ A\cup B\in{\mathcal K}}`$ on clique rows by one. The normalized operator error is $`p^{-1/2+o(1)}`$ by the one-edge slice estimate on page 28. One may extend the constant kernel over overlaps at cost $`p^{-1+o(1)}`$. Up to the factor $`\rho^n`$, the remaining block is

```math
h_a h_d^{\mathsf T}[X^n]\phi^{a+d}.
```

The $`(D,a)`$ block of $`Y(0)^{-1}`$ sends $`h_a`$ to $`(-1)^{D-a}\binom Da h_D`$ by counting subsets. Applying both sides therefore gives exactly

```math
m^D\rho^n h_D h_D^{\mathsf T}
       [X^{8D}](\phi-1)^{2D}.
```

The three coefficients of degrees one through three in $`\phi`$ are $`O(p^{-1/4})`$ by page 61. By Proposition 14 the fourth is $`c_p/12+O(p^{-1/2})`$. In total degree $`8D`$ any choice other than all fours must use a lower degree. All such terms together cost $`p^{-1/4+o(1)}`$ by (13). Finally

```math
\|h_D\|^2=\frac{g_D\,\#{\mathcal K}_D}{p^D}
             =\frac{1+O(p^{-1/2+o(1)})}{D!},
```

where $`{\mathcal K}_D`$ denotes the $`D`$-cliques. Expand the clique indicator on ordered distinct labels. Every nonempty frequency saves at least $`1/2`$ by Lemma 13. This proves (26) after subtraction.

For $`m<1`$ the original matrix is positive definite by Theorem 1 for large $`p`$. In the remaining window use (26) and continuity, bracketing $`\theta=1`$ by fixed relative factors on either side. On $`|c_p|\ge\eta`$ these points are within the stated range for an appropriate $`C`$. This proves the first-loss formula. $`\square`$

For fixed $`D,\lambda`$ the limiting fraction of split primes with a negative eigenvalue is $`2\arccos(\min\{1,12(D!)^{1/(2D)}\lambda^{-9/2}\})/\pi`$. Use page 60 and discard a shrinking neighbourhood of equality. This test depends on both signs of $`c_p`$.

## VIII · A CRITICAL SCALE — A polynomial that detects the failure

{hermite}
For fixed $`D`$ the bad direction is already visible in a polynomial of $`S`$. Fix $`\lambda>0`$, write $`X=(S-m)/\sqrt m`$, and put $`s=\lambda^{9/2}c_p/12`$. For the original cutoff $`H=8D-1`$, the exponential moments through degree $`2D`$ satisfy, coefficient by coefficient in $`t`$,

```math
L^o_H(e^{tX})=e^{t^2/2+st}-\frac{s^{2D}t^{2D}}{(2D)!}+o(1)
                    \pmod {t^{2D+1}} .\tag{27}
```

Here $`s`$ can vary with $`p`$. To check this, let $`\mathcal T_H^u`$ sum the coefficients of $`u^0,\ldots,u^H`$ in a series. With $`r=e^{t/\sqrt m}-1`$, the left side is exactly

```math
\mathcal T_H^u\left(e^{-t\sqrt m}\frac{Z(z(u+r))}{Z(zu)}\right).
```

Expand $`\prod_i(1+r x_i)`$ and use $`\sum_{|A|=j}g(A)F_A=Z^{(j)}/(j!Z)`$. The variable $`u`$ counts additional positions only. Using $`u(1+r)`$ instead of $`u+r`$ would change the cutoff.

The logarithm inside the brackets is

```math
-t\sqrt m+m\sum_{h\ge0}f_{\{v\},h}z^h
       \frac{(u+r)^{h+1}-u^{h+1}}{h+1}.
```

In the rectangle $`u^{\le H}t^{\le 2D}`$ only $`h\le H+2D-1`$ are needed. The term $`h=0`$ combines with the centering to give $`t^2/2+o(1)`$. The orders one to three are negligible by page 61. At order four only $`s u^4 t`$ survives. The remaining terms are $`O(p^{(4-h)/36+o(1)})`$ by (13). Exponentiating in this finite rectangle gives (27).

Define the monic Hermite polynomials by $`e^{tx-t^2/2}=\sum_j {\rm He}_j(x)t^j/j!`$. Multiplying two such series and using (27) gives

```math
L^o_H({\rm He}_D(X-s)^2)= D!-s^{2D}+o(1).
```

The other products with both degrees at most $`D`$ retain their Gaussian values up to $`o(1)`$. This agrees with the full matrix threshold and gives a direct negative square above it.

## VIII · FINITE CHECKS — At equal means either table can fail

{matched}
Theorems 7 and 8 are asymptotic in their comparison. In finite fields the ordering can reverse. Take $`D=2`$. For the original common cutoff at $`z`$, set $`w=z[q(z)]_{\le H}`$ and use that exact $`w`$ in (17). Every entry on a clique is positive in the four matrices below. The statistic $`V_{\rm obs}`$ denotes the variance of $`S`$ divided by its mean. We test positive definiteness on the clique rows including the constant.

| $`p`$ | $`H`$ | $`z`$ | Table | Leading minors | $`V_{\rm obs}`$ |
| --- | --- | --- | --- | --- | --- |
| 13 | 3 | $`1/9`$ | Original | No. 26 negative | $`1.10852`$ |
|  |  |  | Mean | All 53 positive | $`0.74428`$ |
| 17 | 7 | $`1/11`$ | Original | All 86 positive | $`0.71121`$ |
|  |  |  | Mean | No. 66 negative | $`0.63928`$ |

The matched singleton values are $`586/6561`$ and $`15487904/214358881`$, respectively. All minor signs and the signs of both variances were computed by exact arithmetic. The order is the empty set followed by translations of the sorted lexicographically least representative of each translation orbit, first by size and then by representative, with shifts $`0,\ldots,p-1`$.

**A separate spectral check.**  At $`p=13`$ subtract the constant by a Schur complement and divide rows and columns by square roots of their diagonal moments using the original diagonal, giving $`(y_{A\cup B}-y_A y_B)/\sqrt{y_A y_B}`$. In the constant, square and nonsquare translation frequencies the smallest eigenvalues, rounded, are

```math
(0.02250,-0.02057,-0.07914),\qquad
 (0.11399,0.15744,0.13873).
```

Taking one representative of each nonzero frequency class suffices by square dilation. The old table passes the entire constant frequency in this example. Looking at the total count alone misses both failures. These small examples do not locate the asymptotic transition.

## VIII · FINITE CHECKS — A comparison at degree six

{grid}
We also use $`D=3`$ on all eligible primes from 13 through 61. For each $`p`$ take $`z=1/k`$ with $`5\le k\le2p`$, giving 474 grid points for each cutoff. Set $`w`$ from the original singleton as on page 37. Skip a point if $`w`$ falls outside $`(0,1)`$ or either table has a nonpositive clique entry. The four main columns classify the other points by which tables have positive definite matrices.

| $`H`$ | Both | Original only | Mean only | Neither | Skipped |
| --- | --- | --- | --- | --- | --- |
| 2 | 311 | 0 | 35 | 24 | 104 |
| 3 | 334 | 0 | 17 | 2 | 121 |
| 4 | 351 | 0 | 10 | 15 | 98 |
| 6 | 366 | 0 | 15 | 0 | 93 |
| 7 | 367 | 6 | 0 | 2 | 99 |
| 8 | 366 | 6 | 2 | 3 | 97 |
| 23 | 362 | 5 | 0 | 0 | 107 |

This table uses floating-point spectra. No retained minimum eigenvalue was within $`10^{-8}`$ of zero. That tolerance is a diagnostic and supplies no certified error bound. Multiple grid points from one field are dependent. In particular the $`H=23`$ row provides no finite-field evidence of an advantage for the new table in this range.

**Why three matrices suffice.**  Every nonempty clique here has a translation orbit of size $`p`$. Choose one representative $`A`$ per orbit. The Fourier block at frequency $`l`$ has entries

```math
\sum_{s\in{\mathbb F_p}}\exp(2\pi i ls/p)y_{A\cup(B+s)} .
```

This follows by applying the matrix to vectors whose coefficients at translates of each representative have phase $`\exp(2\pi i ls/p)`$. The empty set couples only to frequency zero, where taking its Schur complement subtracts $`p y_Ay_B`$. Congruence by the diagonal $`1/\sqrt{y_A}`$ preserves inertia. Square dilation permutes orbits, up to a shift of each representative, and relates all nonzero frequencies of the same quadratic character. Thus the grid checks all directions, even for cliques in different translation orbits.

## APPENDIX A · SUPPORT — An exact factorization before truncation

Use an indeterminate $`t`$ with $`z=t^2`$. For clique rows and columns of size at most $`D`$ let

```math
H^0_{AB}=\sum_{X\supseteq A\cup B}g(X)t^{2|X|},\quad
 L_{AA}=t^{|A|}\sqrt{g(A)},\quad
 {\mathsf{K}}^0=L^{-1}H^0L^{-1},\qquad {\mathsf{K}}={\mathsf{K}}^0/Z(t^2).
```

All entries of $`{\mathsf{K}}`$ and $`{\mathsf{K}}^0`$ are formal power series, and their constant matrices are the identity. For $`r`$ up to the smaller of $`D`$ and the clique number, let $`{\mathsf{S}}_r`$ denote the Schur complement in $`{\mathsf{K}}`$ after eliminating all indices of size less than $`r`$. In block notation with indices denoting cardinalities put

```math
{\mathsf{T}}_{ar}={\mathsf{S}}_r[a,r]\quad(a\ge r),\qquad
 {\mathsf{T}}_{ar}=0\quad(a<r),\qquad {\mathsf{D}}_r={\mathsf{T}}_{rr}.
```

Successive elimination gives the exact formal identity

```math
{\mathsf{K}}={\mathsf{T}}\,\mathrm{diag}({\mathsf{D}}_r^{-1})\,{\mathsf{T}}^{\mathsf T}.\tag{28}
```

Only inverses with identity constant term occur. For general endpoints $`A,B`$ with sizes at least $`r`$, expand the eliminated inverse by a Neumann series. The result is

```math
Z(t^2)({\mathsf{S}}_r)_{AB}
 =\sum_{m\ge0}(-1)^m
 \sum_{|I_1|,\ldots,|I_m|<r}
 \prod_{j=0}^{m}
   \big({\mathsf{K}}^0_{I_j I_{j+1}}-{\mathbf 1}_{I_j=I_{j+1}}\big).\tag{29}
```

Here $`I_0=A,I_{m+1}=B`$, and the term $`m=0`$ uses $`{\mathsf{K}}^0_{AB}`$ with no subtraction. For $`m>0`$ there can be no endpoint subtraction, since the sizes differ there. Each internal factor has zero constant term. Every coefficient is a finite sum.

**Role in the argument.**
In this appendix $`x=y=t`$, so $`{\mathsf{K}}^0`$ is exactly the matrix of (3). The only block needed from $`{\mathsf{S}}_r`$ is $`{\mathsf{S}}_r[r,r]={\mathsf D}_r`$. The identity for general endpoints is convenient for proving the expansion. No norm bound will be applied to a single summand of that expansion.

## APPENDIX A · SUPPORT — Graphs for the Schur coefficients

For given $`A,B`$ choose any $`R\subseteq A\cap B`$. Create two boundary sets $`\mathsf A,\mathsf B`$, with exactly the positions in $`R`$ identified. All other positions are separate even if they carry the same numerical label. Add $`h`$ distinct internal positions numbered $`1,\ldots,h`$ with arbitrary labels $`\xi\in\mathbb F_p^h`$. Let $`V`$ be the resulting abstract vertex set and $`\sigma`$ its labeling. A graph on $`V`$ may use all edges except pairs within $`\mathsf A`$ or within $`\mathsf B`$. For an allowed graph $`G`$ set

```math
C_G(\sigma)=\prod_{ij\in E(G)} C_{\sigma(i),\sigma(j)}.
```

A separator is a set of vertices meeting every path from $`\mathsf A`$ to $`\mathsf B`$. Endpoints are allowed and the positions in $`R`$ are compulsory by length-zero paths. Let $`\rho(G)`$ be its minimum size. Say a graph is attached if each connected component meets $`\mathsf A\cup\mathsf B`$.

**Lemma 9 (Coefficient identity).**

With $`a=|A|`$, $`b=|B|`$ and $`w=|R|`$ in each summand,

```math
({\mathsf{S}}_r)_{AB}
 =\sum_{R\subseteq A\cap B}\frac{\sqrt{g(A)g(B)}}{g(R)}
 \sum_{h\ge0}\frac{t^{a+b-2w+2h}}{h!}
 \sum_{\xi\in\mathbb F_p^h}
 \sum_{\substack{G\ \mathrm{attached}\\\rho(G)\ge r}}
 C_G(\sigma).\tag{30}
```

This is an identity for a general unweighted graph with $`C_{ii}=-1`$ and off-diagonal signs determined by adjacency. The indicator of a separator condition is evaluated on abstract positions, before any label identifications.

**A small example.**
For $`A=\{i\}`$, $`B=\{j\}`$, $`r=1`$ and $`h=0`$, a common pin contributes a constant one when $`i=j`$. With no common pin the only contributing graph is the edge. Its term is $`t^2 C_{ij}`$, including $`-t^2`$ when $`i=j`$. The case $`R=\varnothing`$ must be retained even on a diagonal entry.

**Proof strategy.**
Each factor in (29) selects a clique containing its two adjacent states. Mark the occurrences of each vertex that persist through consecutive states. These form intervals. The successive boundaries of the intervals are encoded by a chain of cuts.

## APPENDIX A · SUPPORT — From products to chains of cuts

For a factor from $`I_j`$ to $`I_{j+1}`$ call its chosen clique $`X_j`$ a bag. At the intermediate state $`I_j`$, join two occurrences in $`X_{j-1}`$ and $`X_j`$ exactly when their common label belongs to $`I_j`$. This gives positions living for consecutive bags, including positions that live for only one bag. The endpoints of the whole walk are marked by membership in $`A,B`$. Positions surviving between both endpoints are $`R`$. Number the $`h`$ positions with neither mark and divide by $`h!`$. In a nonzero walk labels within a bag are distinct, so the numbering gives exactly this multiplicity.

For each intermediate state record a vector on $`V`$ with symbols

```math
0=\text{future},\qquad 1=\text{active},\qquad 2=\text{past}.
```

The vectors increase coordinatewise. On $`\mathsf A`$ only $`1,2`$ are allowed, on $`\mathsf B`$ only $`0,1`$, and on $`R`$ only $`1`$. There are fewer than $`r`$ active positions. Two consecutive equal vectors would describe an internal identity transition, excluded by the subtraction in (29). Thus the chain is strict. Conversely insert the initial vector (active on $`\mathsf A`$, future elsewhere) and final vector (active on $`\mathsf B`$, past elsewhere). The bag between consecutive vectors $`s,s'`$ consists of the positions with $`s_i\ne2`$ and $`s'_i\ne0`$. A jump from $`0`$ to $`2`$ describes a position used in that bag only.

A position living for $`j`$ bags crosses $`j-1`$ internal states, giving a factor $`t^2`$ before endpoint scaling. This explains the power in (30). A pair living together for $`j`$ bags is likewise counted $`j`$ times in bag weights and $`j-1`$ times in state denominators. Its net factor is $`1+C_{\sigma(i),\sigma(j)}`$. For a collision or nonedge within any bag define the combined product to be zero. One may therefore sum unrestricted labels with the product of these pair factors, including on abstract chains that would otherwise have invalid states. No division by a vanishing weight is involved.

After extracting the endpoint factors, the prefactor is $`\sqrt{g(A)g(B)}/g(R)`$. Two positions share a bag precisely if no intermediate cut places them in opposite states $`0`$ and $`2`$, since each lives on an interval. Expanding the remaining pair factors gives $`C_G`$ exactly for graphs respecting all cuts. This proves the chain expansion before division by $`Z`$.

## APPENDIX A · SUPPORT — Why the alternating sum is exact

For a graph $`G`$, write $`{\mathcal P}_r(G)`$ for the finite partially ordered set of cuts with the endpoint restrictions of page 41, fewer than $`r`$ active positions and no edge with values $`0,2`$. For any finite poset $`P`$ put

```math
\kappa(P)=\sum_{s_1<\cdots<s_m\ {\rm in}\ P}(-1)^m
```

with the empty chain contributing one. Thus (29) supplies $`\kappa({\mathcal P}_r(G))`$.

**A retraction fact.**
An order-preserving idempotent map $`f`$ with $`f(s)\le s`$ for all $`s`$ preserves $`\kappa`$ on passing to its image. In a chain with a nonfixed element choose its first nonfixed $`s`$. Insert $`f(s)`$ immediately before $`s`$ or remove it if present. Earlier fixed elements are at most $`f(s)`$. The operation reverses the sign and is involutive. The case $`f(s)\ge s`$ follows by reversing the order.

**Applying the fact.**
Allow arbitrary cut sizes momentarily. The allowed vectors are closed under coordinatewise minimum and maximum. Indeed each edge requires two coordinates to differ by at most one. If $`c(s)`$ counts active positions, then

```math
c(s\wedge v)+c(s\vee v)=c(s)+c(v).
```

The minimum of $`c`$ is $`\rho(G)`$, since after deleting a separator, the remaining components can be put on their respective sides. If $`\rho(G)\ge r`$ the poset is empty. Otherwise take a minimizer $`v`$. For $`s\in{\mathcal P}_r(G)`$, both $`s\wedge v`$ and $`s\vee v`$ cost at most $`c(s)`$. The map $`s\mapsto s\wedge v`$ retracts to a poset with greatest element $`v`$, whose alternating sum is zero by toggling $`v`$. Consequently

```math
\kappa({\mathcal P}_r(G))={\mathbf 1}_{\rho(G)\ge r} .\tag{31}
```

**Division by the partition polynomial.**
A component disjoint from both boundaries has no effect on $`\rho`$. Summing all such components on $`j`$ designated vertices, with arbitrary labels, gives $`\sum_\sigma\prod_{u<v}(1+C_{\sigma(u),\sigma(v)})`$. Repeated labels vanish. With the factor $`t^{2j}/j!`$ this is exactly the degree-$`j`$ term of $`Z(t^2)`$ in the activity. Choosing the detached subset of the internal positions splits $`1/h!`$ into the two exponential-series denominators. Dividing by $`Z`$ removes all detached components. This proves Lemma 9. $`\square`$

## APPENDIX A · SUPPORT — Cancellation with a terminal boundary

Fix a labeling $`\sigma`$ of the positions in (30) and put $`d_0=|V|-|\sigma(V)|`$. Group graphs by fixing every edge except those between equal labels. Call a position unique if no other position has its label. Put $`B_{\rm lab}=\sigma(\mathsf B)`$ and fix any set $`D_*`$ of exceptional labels outside $`B_{\rm lab}`$.

**Lemma 10 (Grouped cancellation).**

In a group with nonzero sum take disjoint nonempty sets of unique positions outside $`\mathsf A`$, with no edges between different sets. Each set may contain both internal and terminal positions. Impose the following conditions on neighbours outside its own set.

- At each internal position the external count at every label is even.
- At each terminal in $`\mathsf B\setminus\mathsf A`$ the external count is even at every label outside $`B_{\rm lab}\cup D_*`$.

Here $`|\mathsf A|=|\mathsf B|=r`$ as in the pivot case, and every set is nonempty. The number of sets is at most $`d_0+|D_*|`$.

*Proof.* For a subfamily $`\mathcal Y`$ let $`W`$ consist of the neighbours outside its union. These do not depend on the equal-label edges. Define the nondecreasing capacity

```math
\lambda(W)=|W|-|\sigma(W)\setminus (B_{\rm lab}\cup D_*)|
                    -|W\cap\mathsf B|.
```

Its upper bound is $`d_0+|D_*|`$ because for each boundary label the occurrence in $`\mathsf B`$ is either subtracted or absent, and each other label costs at most its total excess plus one if exceptional.

Take a minimal nonempty $`\mathcal Y`$ with $`|\mathcal Y|>\lambda(W)`$ if one exists. For $`B'\subseteq W`$ let $`\mathcal Y(B')`$ denote sets touching $`B'`$. When $`B'`$ avoids $`\mathsf B`$ and leaves a representative of every nonexceptional, nonboundary label in $`W`$, we have

```math
\lambda(W\setminus B')=\lambda(W)-|B'|,\qquad
 |\mathcal Y(B')|\ge |B'|.
```

For the second claim, a failure leaves a smaller violating family on deleting $`\mathcal Y(B')`$. For nonempty $`B'`$ this family is proper because each point in $`W`$ touches the original family.

## APPENDIX A · SUPPORT — Pairing all eligible neighbours

For each internal position of a selected set pair its external neighbours within each label. For terminals do so at labels outside $`B_{\rm lab}\cup D_*`$. Let $`E_*`$ be the union of all these pairs.

If there were no pairs, every set would contain a terminal by attachment. Only terminals could have exterior edges, all ending at labels in $`B_{\rm lab}\cup D_*`$. Thus $`W`$ avoids $`\mathsf B`$ and $`\lambda(W)=|W|`$. The set $`W`$ together with the terminals outside the selected sets separates the boundaries. Its size is at most $`|W|+r-|\mathcal Y|<r`$, impossible in a contributing graph. Hence $`E_*`$ is nonempty.

Freeze all other equal-label edges. Each eligible pair lies on a two-edge path through its common neighbour. Thus toggling its edge preserves attachment, and the edge is allowed since neither boundary repeats a label. In the attached case, up to a common factor we have

```math
\sum_{F\subseteq E_*}(-1)^{|F|}\kappa({\mathcal P}_r(G_0+F)),
```

where $`G_0`$ omits $`E_*`$. For every cut send each selected set entirely to the future if none of its external neighbours is past. This is an order-preserving decreasing idempotent. The sets have no edges to one another. The rule respects the terminal restriction, can only lower the active count, and its image condition is independent of $`F`$.

Apply the retraction identity of page 42. In the resulting sum over chains, each pair in $`E_*`$ must be separated by $`0,2`$ at some cut. Otherwise its two choices cancel. Let $`s`$ be the first cut with a past point in $`W`$ and put $`B'=\{i\in W:s_i=2\}`$. This set is nonempty and avoids $`\mathsf B`$. No pair can be entirely past here, since it would never be separated. Every nonexceptional, nonboundary label in $`W`$ has all its occurrences there covered by pairs. Thus $`|\mathcal Y(B')|\ge |B'|`$.

## APPENDIX A · SUPPORT — Completing the chain involution

Each set meeting $`B'`$ has an active point at $`s`$. Take a position with an external neighbour in $`B'`$. A terminal with such a neighbour cannot be future or past. At an internal position the partner of that neighbour must be future now to permit separation now or later. The position itself must be active. Every set not touching $`B'`$ is future by the image condition.

Make the points of $`B'`$ active and send all the selected sets to the future. Call the result $`s'`$. There is no forbidden edge. In particular all external neighbours of the changed sets are now active or future. The image condition holds. As $`c`$ counts active positions,

```math
c(s')\le c(s)+|B'|-|\mathcal Y(B')|\le c(s)<r .
```

All earlier cuts are at most $`s'`$, as none had a past point in $`W`$, and the selected sets were entirely future. Insert $`s'`$ just before $`s`$ or delete it if already present. It separates no eligible pair, since none of $`W`$ is past there. The first relevant cut stays $`s`$. This involution reverses the sign and proves Lemma 10. $`\square`$

### What is paid for

A terminal may have many neighbours at labels of its own boundary. The capacity deducts the terminal-boundary position whenever present in the neighbourhood, because it can never be past. The exceptional set allows a bit to cancel on the next side of the cycle. Moving a whole set in one operation is what allows a component to include terminal and internal positions together.

## APPENDIX A · SUPPORT — From abstract positions to the sign cube

{proofsupport}
*Proof of Lemma 4.*
Apply (30) in each induced graph in (8), first assuming the endpoints are cliques. The alternating sum keeps exactly the labelings using every new label in $`T`$. This holds because the abstract graph criterion depends only on positions, and unused labels can be added or deleted freely in that expression.

Let $`R\subseteq Q`$, put $`q_0=|Q|-|R|`$, and let $`h`$ count the internal positions in (30). Then

```math
u=\ell+q_0+h,\qquad h\ge n,\qquad
 \#\text{positions}-\#\text{distinct labels}=q_0+h-n=d_0 .
```

In particular $`d_0\ge0`$. The number of positions with repeated labels is at most $`2d_0`$. Group graphs differing only in edges between equal labels. In a nonzero group, at most $`d_0`$ unique internal positions have even multiplicity at every neighbor label. Indeed all neighbors of such a position are repeated, and attachment supplies at least two equal-label neighbors. Lemma 10 applies since the excess of any subset is at most $`d_0`$. Here the selected positions are singletons in Lemma 10 with no exceptional labels. At most $`d_0`$ new labels themselves are repeated. Thus at least $`n-2d_0`$ new labels each retain an incident bit after reducing exponents modulo two.

For the paths, select any contributing graph in the group. By Menger's theorem there are $`r`$ vertex-disjoint paths between its two boundaries, allowing zero-length paths at common positions. Remove $`R`$ and all repeated positions. At least $`r-|R|-2d_0\ge\ell-2d_0`$ paths survive. The two endpoint sets left on the boundaries are subsets of $`X,Y`$. Trim the paths to meet the boundaries only at their ends. All surviving labels are unique, so each path edge occurs once in numerical coordinates. Extending the observable by zero on nonclique endpoints multiplies it by two clique indicators. They only involve pairs internal to a boundary. They cannot erase a path edge or a bit touching $`T`$.

Finally at most $`2(\ell+q_0)+h\le2u`$ positions lie outside $`R`$. No edge inside $`R`$ is allowed. There are $`O(Ku)`$ possible edges, at most $`(2K)^h`$ labelings and $`2^c`$ pin choices. The endpoint factor $`g_r/g_{|R|}`$ is at most $`2^{r(\ell+q_0)}`$. This gives the claimed value bound. $`\square`$

## APPENDIX B · CHARACTER SUMS — The component estimate

{signs}
We prove the sign estimate used on page 10. Put $`k`$ ordered free labels outside $`c`$ distinct prescribed field elements called pins. Let $`E`$ be a set of unordered pairs, each meeting the free vertices. Define

```math
S(E)=\sum_{\substack{x\text{ injective}\\x\text{ avoids the pins}}}
                  \prod_{uv\in E}\chi(x_u-x_v),
 \qquad L=k+c+1 .
```

Here $`x_t`$ at a pin $`t`$ is its prescribed value. Let $`G`$ be the graph on the free vertices alone. Call a component exposed if it has an edge in $`E`$ to a pin. Count isolated free vertices as components. Define

```math
\eta(C)=\begin{cases}0&|C|\text{ even},\\
 1&|C|\text{ odd and exposed},\\
 -1&|C|\text{ odd and unexposed},
 \end{cases}\qquad
 s(E)=\frac14\sum_C(|C|+\eta(C)).
```

**Theorem 11 (Component estimate).**

For $`k\ge1`$ and prime $`p\equiv1\bmod 4`$,

```math
\boxed{\quad |S(E)|\le L^{12k-2}p^{k-s(E)} .\quad}
```

A free isolated point without a pin has saving zero. The empty sum of savings is zero and the empty assignment has weight one. If $`b`$ counts *all* unexposed components, we may always use the weaker saving $`(k-b)/4`$.

**Proof plan.**  We first allow all collisions, including those with pins. Only the edges in $`E`$ impose inequalities through the zero of the character. A mod-two calculation gives a saving of one half per matched edge. We then recover distinct labels without assuming that unmatched pairs have active edges. Finally Tutte's theorem provides an induction on smaller exposed graphs whenever a suitable matching does not exist.

## APPENDIX B · CHARACTER SUMS — From algebraic vanishing to a power saving

{weights}
Take geometric cohomology over an algebraic closure of $`\mathbb F_p`$. Let $`X`$ be an open subset of affine $`n`$-space obtained by removing the prescribed difference hyperplanes, including those to pins. A prescribed difference product $`f`$ is invertible on $`X`$. Let $`\mathcal L`$ be the integral $`2`$-adic sign local system of the double cover $`v^2=f`$. Its reduction mod two is constant. The rational twist is self-dual and pointwise pure of weight zero.

If geometric $`H^j(X,\mathcal L_{\mathbb Q_2})=0`$ for $`j<h`$, Poincaré duality kills $`H_c^i`$ above $`2n-h`$. The trace formula and Deligne's weight bound [3] give

```math
\left|\sum_{x\in X(\mathbb F_p)}\chi(f(x))\right|
 \le p^{n-h/2}\sum_j\dim H^j(X,\mathbb F_2).
```

Here finite generation and reduction mod two bound the sum of rational Betti numbers by the mod-two sum. All varieties used below are smooth and the covers are étale since $`p`$ is odd.

### A mod-two obstruction

Let $`A=H^\bullet(X,\mathbb F_2)`$ and $`\omega=[f]`$ the Kummer class. Then

```math
\dim H^j(X,\mathcal L_{\mathbb Q_2})\le
 \dim H^j(A,\omega\cdot).
```

Indeed the connecting map for $`\mathcal L/4`$ is the untwisted mod-four Bockstein plus cup product with $`\omega`$. In local bases the gluing factors $`(-1)^{a_{ij}}=1+2a_{ij}\pmod4`$ add precisely the extension given by the double-cover cocycle. The untwisted map is zero because the generators on the next page lift by fourth-power Kummer classes, hence their products lift. For the twisted map, the integral connecting map for multiplication by two followed by reduction is this same Bockstein. Reductions of the free summand of integral twisted cohomology lie in its kernel and are independent of its image, which consists of reductions of two-torsion. This proves the inequality.

## APPENDIX B · CHARACTER SUMS — Only the prescribed differences are removed

{actual}
Let $`X(E)`$ be the geometric open in affine $`k`$-space where precisely the inequalities indexed by $`E`$ are required. Pins are distinct constants. We use geometric cohomology with $`\mathbb F_2`$ coefficients. Write $`e_{uv}`$ for the Kummer class of each prescribed difference. In the full configuration algebra, order the pins first, followed by the free vertices in any chosen order.

**The full algebra.**  A basis consists of monomials with at most one edge at each larger endpoint. Indeed each added point varies on a line minus disjoint sections over the previous configuration. Localization, homotopy invariance and purity give residue maps onto copies of the previous cohomology shifted by one. Products of pullbacks with the corresponding Kummer classes split the residues, also one degree lower. In particular the total dimension is at most $`L^k`$.

We have $`e_{uv}^2=0`$ and

```math
e_{ix}e_{jx}=e_{ij}(e_{ix}+e_{jx}),
 \qquad e_{ij}=0\quad\text{if both are pins}.
```

The square vanishes by pullback from a punctured line. For the second identity use the ratio $`(x-i)/(j-i)`$ and its complement on the twice-punctured line, where degree two vanishes. We identify geometric twists using compatible roots of unity.

**Partial configurations.**  The ring of $`X(E)`$ embeds in the full ring as the subalgebra generated by precisely these edges. With only pin constraints this follows from the product of punctured lines. When a free edge is added, its equality divisor in the previous open is the arrangement with the endpoints identified and duplicate conditions dropped. Induct on the number of free edges. Each generator on the divisor lifts. Cup a lift with the new edge class to split the residue map by the projection formula. This proves injectivity and generation. Adding any missing pin constraints also gives injections by the same argument, now fixing one free point to a pin. The divisor is an arrangement on fewer variables with inherited inequalities. All generators lift modulo four by fourth-power Kummer classes.

## APPENDIX B · CHARACTER SUMS — The partition of a forest

{algebra}
For a graph $`H`$ without pins, denote its subalgebra by $`A(H)`$. A zero edge weight is *not* represented by an extra generator. The triangle identity on page 49 straightens into the full basis while preserving the partition into connected components on each surviving term. A monomial with a cycle vanishes. So does a path between two pins. Indeed a surviving straightened forest has no cycle and at most one pin per component, with unchanged component sizes and degree.

The subalgebra therefore splits as a direct sum by vertex partitions. In a prescribed partition its space is the tensor product of the connected monomial spaces on the induced blocks. For the latter assertion note that products on disjoint vertex sets span this space and independence follows in the full basis. A block of size $`a`$ has degree $`a-1`$. Multiplication by an edge either joins two blocks or gives zero. These are also standard facts about graphic Orlik--Solomon algebras [2].

**Theorem 12 (Matching bound).**

Let $`M`$ be *any* matching of a simple graph $`H`$. In $`A(H)`$ put

```math
\omega_H=\sum_{e\in H}e_e,\qquad d u=\omega_H u .
```

Then $`d^2=0`$ and

```math
\boxed{\quad H^j(A(H),d)=0\qquad (j<|M|).\quad}
```

The square is zero by commutativity in characteristic two and the edge square relation. We prove the vanishing on the next two pages. The ambient algebra matters. On a four-cycle the differential has zero first cohomology in its own algebra. With the same weight in the algebra of the complete graph on four points the first cohomology has dimension one. The rank check in the code includes this negative control.

## APPENDIX B · CHARACTER SUMS — Filtering by a matching

{overlay}
*Proof of Theorem 12.*
For a forest monomial $`F`$ consider the partition obtained by adding all pairs of $`M`$ as connections, whether or not an edge already occurs in $`F`$. This is a function of the ordinary forest partition, so spans for different new partitions are in direct sum. Filter by the number of new blocks, using subspaces with at most a given number. The differential never increases this number.

For a fixed new partition on the associated graded, multiplication between different blocks drops out. Inside each block $`B`$ one has the complex of monomials for which $`F|_B`$ together with the matching on $`B`$ is connected, with the sum of all induced edges as differential. The graded piece is the tensor product of these complexes. It suffices to prove a lower cohomological degree of $`r`$ on a block with $`r`$ matched pairs. Indeed the degrees add over a field, and the filtration is finite.

If there are $`u`$ unmatched vertices in the block, the forest needs at least $`r+u-1`$ edges for connectivity. Thus only $`u=0`$, $`r\ge1`$, degree $`r-1`$ needs work. We show the differential is injective there.

**An ordinary singleton.**  Suppose $`z`$ is a nonzero cycle in this degree. Write it in the direct sum by the *ordinary* forest partition. In every contributing partition there are $`r+1`$ parts. The $`r`$ matched edges on those parts form a tree. In particular, no matched pair lies in a common part. A leaf of the tree must be a singleton since the number of matched ends in a part equals its size.

Choose a nonzero partition component with the fewest singleton parts. Choose a singleton $`x`$ in it, let $`y`$ be its mate and write the part containing $`y`$ as $`\{y\}\cup W`$. Project $`dz`$ to the partition joining just these two parts. Every possible source must split this joined part and separate $`x`$ from $`y`$. A split into two nonsingletons is excluded by minimality. Hence the only possibilities isolate $`x`$ or isolate $`y`$.

## APPENDIX B · CHARACTER SUMS — Two coefficients at a leaf

{leaf}
*Completion of Theorem 12.*
If $`W`$ is empty, the single source contributes injectively by multiplication by $`e_{xy}`$. Otherwise work in the full algebra solely to compare coefficients. Order $`W`$ first, then $`x`$, then $`y`$ within this part. Keep all untouched parts as tensor coefficients. The two source vectors have the form

```math
F_y=\sum_{i\in W} e_{iy} f_i,\qquad
 F_x=\sum_{i\in W} e_{ix} g_i ,
```

with coefficients on $`W`$ and the untouched factors. The first vector is nonzero. Put $`a_i={\mathbf 1}_{ix\in H}`$, $`b_i={\mathbf 1}_{iy\in H}`$. Then $`f_i=0`$ unless $`b_i=1`$, and $`g_i=0`$ unless $`a_i=1`$. Straightening two edges at the last vertex retains one of their two endpoints there, so it never introduces a new neighbour of that vertex.

The projected cycle condition is exactly

```math
0=e_{xy}(F_y+F_x)+\Big(\sum_i a_i e_{ix}\Big)F_y
                      +\Big(\sum_i b_i e_{iy}\Big)F_x .
```

Use $`e_{xy}e_{iy}=e_{ix}(e_{xy}+e_{iy})`$. Comparing the independent last two choices in the full basis gives

```math
\begin{array}{rcl}
 e_{ix} e_{xy}&:& f_i+g_i=0,\\
 e_{ix} e_{iy}&:& f_i+a_i f_i+b_i g_i=0 .
 \end{array}
```

Any nonzero $`f_i`$ forces $`g_i=f_i`$ and both edge indicators equal to one. The second equation then says $`3f_i=f_i=0`$ over $`\mathbb F_2`$. This contradiction proves injectivity and completes the matching bound. $`\square`$

The argument compares whole partition components of a putative cycle. It uses no bound on the number of trees, the degrees of vertices or the number of matched pairs.

## APPENDIX B · CHARACTER SUMS — Pins and the unrestricted sum

{pinned}
Allow a matching $`M`$ of edges from $`E`$ that uses at most one pin in total. If present, mark that pin $`t`$. Filter the algebra of $`X(E)`$ decreasingly by the number $`s`$ of free vertices in components meeting any *other* pin. If none is marked, count all pins. Multiplication never decreases $`s`$ on surviving products.

Fix the components meeting the counted pins on the associated graded. Each contains exactly one pin. Their total degree is $`s`$. All edges touching them vanish or increase the level. The remaining factor uses only free vertices and possibly $`t`$. With one fixed point the algebra is the ordinary graphic algebra on this enlarged set. One may order $`t`$ first or translate every coordinate by this point in the full unpinned configuration. Deletion of the $`s`$ vertices destroys at most $`s`$ edges of $`M`$. Theorem 12 gives total degree at least $`s+(|M|-s)=|M|`$.

Thus the argument of page 48, with $`f`$ the product of the prescribed differences, gives

```math
\left|\sum_{x\in\mathbb F_p^k}\prod_{uv\in E}\chi(x_u-x_v)\right|
 \le L^k p^{k-|M|/2}.\tag{32}
```

The integrand is zero outside $`X(E)`$. Unprescribed coincidences have not been forbidden. All edge weights in the cohomology calculation are one because $`\omega=[f]`$ is the sum of exactly its Kummer generators.

**A useful distinction.**  Forbidding every unprescribed coincidence by enlarging the open's list of inequalities at the start would change the algebra used by the matching theorem. We impose them after (32) through a recursion on the number of variables.

## APPENDIX B · CHARACTER SUMS — Restoring distinct labels

{collisions}

**Lemma 13.**

For the same $`M`$ as on page 53, the injection sum satisfies

```math
|S(E)|\le L^{6k} p^{k-|M|/2}.
```

**Proof.**

Induct on $`k`$, with constant one at $`k=0`$. From the unrestricted sum subtract every nontrivial exact equality pattern, allowing equalities to pins. Patterns identifying two distinct pins are absent. Any edge collapsed by a pattern gives zero.

If the number of distinct new variables is $`k-t`$, then $`t\ge1`$. Let $`A`$ be the set of original free vertices either sent to a pin or in a nonsingleton free block. A block of size $`a\ge2`$ costs $`a-1`$ and accounts for at most $`2(a-1)`$ vertices, so $`|A|\le2t`$. On the injection domain of the quotient, reduce edge multiplicities by parity. Edges between pins contribute constants of modulus one. A matched edge between two untouched vertices survives, as no other edge can have these images. For a matched edge to the distinguished pin, another vertex can move to this pin and cancel the edge. In that case charge it to a vertex moved to the pin.

More precisely, let $`h`$ free vertices be sent to pins. The number of matched edges lost through moved free endpoints is at most $`2(t-h)+h`$. At most one additional matched edge to a pin can disappear and this is possible only when $`h>0`$. Thus at least $`|M|-2t`$ matched edges remain. Apply induction. The cost in powers of $`p`$ is at most

```math
k-t-(|M|-2t)/2=k-|M|/2 .
```

At fixed $`t`$ there are at most $`L^{2t}`$ patterns by specifying successive binary mergers. With the raw term included, the normalized constant is at most $`L^{-5k}+\sum_{t\ge1}L^{-4t}<1`$ for $`k\ge1`$. This proves the lemma.

## APPENDIX B · CHARACTER SUMS — A recursive cut for every connected graph

{tutte}
*Proof of Theorem 11.*
Use strong induction on $`k`$. A free singleton with a pin edge is covered by Lemma 13, and an unexposed singleton is trivial. For a connected $`G`$ and nonempty $`B\subseteq V(G)`$, fix the labels on $`B`$ in at most $`p^{|B|}`$ ways and use them as new pins. Each remaining component touches $`B`$, hence is exposed. Distinctness ensures that these pin factors cannot cancel. The induction hypothesis gives saving

```math
\frac{k-|B|+o(G-B)}4,\tag{33}
```

where $`o`$ counts odd components. The size parameter $`L`$ does not increase. A cut with empty remainder uses the trivial bound.

**Even order.**  A perfect matching saves $`k/4`$ by Lemma 13. If none exists, Tutte's theorem [1] gives $`B`$ with $`o(G-B)>|B|`$. It is nonempty by connectedness and even order. Equation (33) suffices.

**Odd order, exposed.**  Choose one edge from a free vertex $`v`$ to a pin. If $`G-v`$ has a perfect matching, add this edge to save $`(k+1)/4`$. Otherwise Tutte's theorem gives $`A\subseteq V(G-v)`$ with $`o(G-v-A)>|A|`$. Since $`G-v`$ has even order, the difference is even and so is at least two. Take $`B=A\cup\{v\}`$ to obtain $`o(G-B)\ge|B|+1`$, exactly what (33) requires.

**Odd order, unexposed.**  Fix any one vertex. Formula (33) gives at least $`(k-1)/4`$.

The matched and cut cases fit the prefactor directly since $`6k\le12k-2`$ and a cut decreases $`k`$. It remains to verify the disconnected step used by the induction.

## APPENDIX B · CHARACTER SUMS — Why different components may be added

{add}
*Completion of Theorem 11.*
Suppose the free vertices split into two nonempty parts with no edge across them. A pin can be used on both sides. First impose injections separately within each part. Multiply by

```math
\prod_{u\text{ left},\,v\text{ right}}(1-{\mathbf 1}_{x_u=x_v}) .
```

On expansion the only surviving sets of equalities are partial matchings. In a matching of size $`t`$, fix the common values in at most $`p^t`$ ways. These values are distinct and avoid the old pins. Each side avoids them on its remaining vertices by its own distinctness requirement. The two remaining sums are independent.

Fixing $`a\ge1`$ vertices of a connected component of size $`m`$ drops its saving by at most $`a/2`$. Indeed the old saving is at most $`(m+1)/4`$ and the new one at least $`(m-a)/4`$, since every remaining piece touches a new pin. The drop is thus at most $`(a+1)/4\le a/2`$. This also covers deletion of the whole component.

Applying the induction hypothesis to both sides, the loss in saving is at most $`t/2+t/2=t`$. The number of freely summed variables dropped by $`t`$ net, so the two original savings add. Each recursive call has size parameter at most $`L`$. For $`t=0`$ the constant costs at most $`L^{12k-4}`$. For $`t>0`$ the number of matches is at most $`L^{2t}`$, giving total cost at most $`L^{2t+12(k-2t)}`$ for that size. Their sum including $`t=0`$ is at most $`L^{12k-2}`$. $`\square`$

### What closes the recursion

The extra quarter power for an odd exposed component pays for the cut. The lost quarter power for an odd unexposed component must still be handled in the SOS observable. The cyclic estimate counts all unexposed components at once, including isolated free vertices.

## APPENDIX C · A LIMIT OF THE METHOD — The fourth coefficient of an actual moment

{obstruction}
The sign estimate can be sharp on a frequency. It matters whether that frequency survives the sums in a moment. Write $`p=x^2+y^2`$ with $`y`$ even and $`F_v=F_{\{v\}}`$.

**Proposition 14.**

Uniformly in $`v`$,

```math
\boxed{[z^4]F_v(z)=\frac{(p-1)(p-4)}{24}(2p-4y^2)
                                      + O(p^{5/2}).}
```

Consequently (13) cannot hold at this fixed order for any constant $`\beta>1/4`$ with only a factor $`p^{o(1)}`$ in front.

*Proof.* Translation invariance gives $`pF_v=Z'/Z`$. Write $`C_{ab}=\chi(a-b)-{\mathbf 1}_{a=b}`$ as in Section I. Expanding the product of $`1+C`$ on ordered positions and taking a formal logarithm retains exactly the connected graphs. Indeed the labels are unrestricted, so sums on different components factor, and the exponential series counts the resulting partitions. Therefore

```math
[z^4]F_v=\frac{1}{24p}
 \sum_{\substack{H\text{ connected}\\V(H)=[5]}}
 \ \sum_{\sigma:[5]\to\mathbb F_p}
              \prod_{ij\in H}C_{\sigma(i),\sigma(j)} .
```

For at most three distinct labels the inner sum costs $`O(p^3)`$. If exactly one label repeats, group graphs by every edge except the edge between the two equal positions. In a constant frequency after parity reduction, each singleton has even incidence to that pair and no edge to other singletons. In a connected graph it therefore meets both copies. The two choices of the equal-label edge cancel. A nonconstant frequency saves at least $`1/2`$ on four labels by Lemma 13. Thus all repeated assignments combined cost $`O(p^{7/2})`$ before division.

## APPENDIX C · A LIMIT OF THE METHOD — All other connected terms are smaller

{wheel}
*Proof of Proposition 14, continued.*
Use distinct labels henceforth. For a vertex of degree one or two, fix the other four labels and sum over the vertex. On the full line a single character sums to zero, and a product at two distinct roots sums to $`-1`$ by a fractional-linear change of variable. Subtract evaluations at the other labels. The resulting four-label frequencies are nonconstant. In the constant part of the two-root sum the remaining four have an edge by connectivity. At an evaluation only edges from the evaluated label to the roots can change. There is at least one further vertex outside the roots and that label, and its incident edge persists. Lemma 13 again gives $`O(p^{7/2})`$.

If the minimum degree is at least three, the missing edges form a matching. One missing edge gives zero by nonsquare dilation. Two missing edges give a four-cycle with a universal centre.

**The wheel.**  Its actual algebra with all eight weights one vanishes through degree two. Filter by the size of the union $`U`$ of the forest components containing the endpoints of a specified centre edge $`e`$. On a graded piece the outside factors off. Internally the only degrees are $`|U|-2,|U|-1`$. Size two gives an isomorphism by $`e`$. At size three the extra point meets one or both endpoints. In the first case the same multiplication is an isomorphism. In the second the triangle relation sends the other two generators $`a,b`$ to $`eb,ea`$, again an isomorphism.

At size four the induced graph has five edges, so its full complex contracts by the derivation $`\partial e_i=1`$ on every generator. This derivation descends by the triangle identities in the full algebra and satisfies $`\partial d+d\partial=1`$. The smaller filtration pieces just computed are acyclic, so its size-four piece is acyclic too. Size five costs at least three degrees. This proves the vanishing.

The unrestricted wheel sum is therefore $`O(p^{7/2})`$ by page 48. A single collision must identify opposite rim vertices. It leaves two centre edges after reduction, saving at least $`1/2`$ on four labels. Further collisions cost $`O(p^3)`$. Only the complete graph remains.

## APPENDIX C · A LIMIT OF THE METHOD — Evaluating the complete term

{sharp}
Let $`S_j`$ be the unpinned sum for a complete graph on $`j`$ vertices. Write $`p=x^2+y^2`$ with $`y`$ even. Then

```math
S_5=(p-4)S_4=p(p-1)(p-4)(2p-4y^2).
```

To see the first equality, fix the fifth label $`t`$ and invert each difference from it. The remaining four labels run over nonzero distinct points. The denominator powers are four, so the product reduces to the four-point sign. Translation invariance gives the avoidance factor $`(p-4)/p`$, and summing $`t`$ finishes.

For the second equality expand the ordered four-clique indicator times $`2^6`$ and sum on distinct labels. Odd edge counts vanish by nonsquare dilation. Divide the result by $`p(p-1)`$. The empty edge set gives $`(p-2)(p-3)`$. The proper nonempty even sets give

| shape | multiplicity | value per shape |
| --- | --- | --- |
| two adjacent edges | 12 | $`3-p`$ |
| two disjoint edges | 3 | $`2`$ |
| four-cycle | 3 | $`3-p`$ |
| triangle with a leaf | 12 | $`2`$ |

For the two-edge terms sum a leaf using the zero row sum of the character matrix and exclude used vertices. For the triangle with a leaf the two exclusions give two negative path sums on three vertices, each contributing $`1`$ after the sign. For the cycle use $`{\operatorname{tr}}(C_0^4)=p^2(p-1)`$ for $`C_0=(\chi(u-v))`$, subtract $`2p(p-1)^2`$ and add $`p(p-1)`$ for equal opposite labels. Together with the empty term this is $`(p-9)^2-2p`$. The Evans--Pulham--Sheehan four-clique formula [4] gives $`(p-9)^2-4y^2`$ including the complete term. Subtract to obtain the identity.

## APPENDIX C · A LIMIT OF THE METHOD — Two signs at the critical scale

{angles}
Combining pages 57--59 proves the expansion in Proposition 14. For the size and sign, take the generator $`x+iy`$ of an odd Gaussian prime congruent to one modulo $`2+2i`$. Thus $`x`$ is odd and $`y`$ even. Hecke's angular equidistribution, in the normalization described in [6], gives infinitely many split primes in sectors with $`y^2>3p/4`$ and infinitely many with $`y^2<p/4`$. Conjugation preserves either condition. Equivalently one may use the split-prime angles of the CM curve in [6, p. 279]. Consequently the coefficient divided by $`p^3`$ stays bounded away from zero along subsequences of both signs. This completes the proof. $`\square`$

**An explicit failure.**  On the negative subsequence take $`H_{\{v\}}=4`$ and $`z_0=p^{-3/4+\epsilon}`$ for any fixed $`\epsilon>0`$. For $`h<4`$, (13) with fixed horizons is at most $`p^{3h/4+o(1)}`$. Thus

```math
\frac{y_{\{v\}}}{z_0}
 =1+\sum_{h=1}^4 f_{\{v\},h}z_0^h
 \ \le\ -c_* p^{4\epsilon}+O(p^{3\epsilon+o(1)})<0
```

for large enough primes in the subsequence and some constant $`c_*>0`$. Even the first moment then fails. This statement uses the specified fourth-order cutoff. It gives no upper bound on SOS with other moment constructions, or on the effect of deeper truncation with cancellations between orders.

**A numerical check.**  Counting cliques through a fixed edge gives the following exact coefficients. The last column rounds the leading expression after division by $`p^3`$.

| $`p`$ | $`y`$ | $`[z^4]F_v`$ | $`[z^4]F_v/p^3`$ | leading term$`/p^3`$ |
| --- | --- | --- | --- | --- |
| 577 | 24 | $`-15\,205\,919`$ | $`-0.07916`$ | $`-0.08233`$ |
| 997 | 6 | $`103\,390\,611`$ | $`0.10433`$ | $`0.07693`$ |
| 1453 | 38 | $`-269\,274\,609`$ | $`-0.08778`$ | $`-0.08202`$ |
| 2017 | 44 | $`-534\,050\,159`$ | $`-0.06508`$ | $`-0.07645`$ |

## APPENDIX C · A LIMIT OF THE METHOD — A sign law at the fourth cutoff

{critical}
There is a sharper diagnostic at the boundary itself. Fix $`\lambda>0`$, take $`z=\lambda p^{-3/4}`$, and let $`Y_4=z\sum_{h=0}^4 f_{\{v\},h}z^h`$. Define $`c_p=(p-2y^2)/p`$. From the same clique counts we obtain

```math
\begin{aligned}
 f_1&=-1,& f_2&=(5-3p)/2,\\
 f_3&=-\big(p^2+4(p-1)y^2-76p+81\big)/6 .
 \end{aligned}
```

Here the singleton subscript is suppressed. Indeed the coefficients of $`Z`$ through order four are

```math
1,\quad p,\quad p(p-1)/2,\quad p(p-1)(p-5)/6,\quad
 \tfrac1{24}p(p-1)((p-9)^2-4y^2).
```

The third-order formula uses $`(p-5)/4`$ common neighbours of an edge by quadratic autocorrelation. Divide $`Z'/p`$ by $`Z`$ to get the displayed expressions. Thus Proposition 14 gives

```math
\frac{Y_4}{z}
 =1+\frac{\lambda^4 c_p}{12}
   -\frac{\lambda^3(3-2c_p)}{6p^{1/4}}+O_\lambda(p^{-1/2}).
```

Since $`c_p=\cos(2\theta_p)`$ for the angles on page 60, the limiting relative density of primes with $`Y_4<0`$ among $`p\equiv1\bmod4`$ is

```math
\boxed{\quad
 \begin{cases}
 0,&0<\lambda\le 12^{1/4},\\
 \pi^{-1}\arccos(12/\lambda^4),&\lambda>12^{1/4}.
 \end{cases}\quad}
```

Indeed the limiting zero set in angle has measure zero even at equality. Remove a neighbourhood of that set and use uniformity of the error, then let the neighbourhood shrink. Below the threshold the sign is eventually positive. At equality the density statement alone does not imply eventual positivity.

## APPENDIX C · A LIMIT OF THE METHOD — A finite check of the sign law

{finite}
For $`p=577`$, $`z=1/80`$, direct counting gives

```math
(f_0,f_1,f_2,f_3,f_4)=(1,-1,-863,-269377,-15205919).
```

The singleton moments with the two successive cutoffs are

```math
Y_3=\frac{167183}{40960000}>0,\qquad
 Y_4=-\frac{1831279}{3276800000}<0 .
```

This activity lies outside the sufficient regime of Theorem 1. A positive singleton alone says nothing about positive semidefiniteness.

**Full finite range.**  For every prime $`p\equiv1\bmod4`$ up to $`8192`$, count edges and triangles in the common neighbourhood of $`(0,1)`$. The graph is transitive on directed edges, so the number of $`i`$-cliques is the number of $`(i-2)`$-cliques there times $`p(p-1)/(2i(i-1))`$, for $`i\ge2`$. This computes $`Z`$ through degree five. The signs of $`Y_4`$ were resolved by exact rational intervals.

| $`\lambda`$ | Negative, all 509 | Negative, upper 233 | Limit | Correct, upper 233 |
| --- | --- | --- | --- | --- |
| $`1.5`$ | 2 | 0 | $`0.00\%`$ | $`233`$ |
| $`2`$ | 202 | 94 | $`23.01\%`$ | $`228`$ |
| $`2.5`$ | 243 | 113 | $`40.06\%`$ | $`227`$ |
| $`3`$ | 257 | 121 | $`45.27\%`$ | $`226`$ |

The upper range is $`4096<p\le8192`$. The final column keeps the exact coefficients through degree three and substitutes only the leading formula of Proposition 14 for $`f_4`$. This approximation needs just $`p`$ and $`y`$. At $`\lambda=2`$ the limiting expression alone gives only $`192`$ correct signs on these $`233`$ primes. The $`p^{-1/4}`$ correction is still substantial here. On the lower range even the corrected rule can be worse, as happens at $`\lambda=1.5`$. These calculations concern one coefficient and one activity scale, and do not certify the asymptotic SOS bound.

## APPENDIX C · A LIMIT OF THE METHOD — Fixing the mean moves the obstruction

{inverse}
A natural modification is to force the singleton moment to be the new activity. We test a precise version of that modification. Let $`w(z)=zF_v(z)`$ and write $`z(w)`$ for the formal inverse, which exists since $`w'(0)=1`$. Set every singleton to $`w`$. Re-express each exact edge moment in $`w`$ and truncate it at total degree five. Keep nonedges zero.

**The uniform direction.**  Let $`S=\sum_i x_i`$ and let $`e(z)`$ be the common moment on an edge. Translation and square dilation give edge transitivity. Differentiating the untruncated law gives

```math
p w+\frac{p(p-1)}{2}e(z)-p^2w^2
   =\operatorname{Var}(S)=p z w'(z).
```

Thus in the modified table the normalized quadratic form in the centred uniform direction is

```math
B_4(w)=\frac{L((S-pw)^2)}{pw}
       =\left[\frac{z(w)\,w'(z(w))}{w}\right]_{\le4}.
```

Writing $`a,b,c,d`$ for $`f_1,\ldots,f_4`$, series inversion gives

```math
\begin{aligned}
 B_4(w)={}&1+aw+(2b-2a^2)w^2+(5a^3-8ab+3c)w^3\\
   &+(-14a^4+30a^2b-14ac-6b^2+4d)w^4 .
\end{aligned}
```

Indeed one solves $`z+az^2+bz^3+cz^4+dz^5=w`$ successively through degree five and substitutes in $`z w'(z)`$. At $`w=\lambda p^{-3/4}`$ this gives

```math
B_4(w)=1+\lambda^4 c_p/3+O_\lambda(p^{-1/4}).
```

The same angular argument yields limiting density $`\arccos(3/\lambda^4)/\pi`$ of negative values above $`\lambda=3^{1/4}`$, and zero below or at it. At $`p=577`$, $`w=1/100`$ even the edge value $`708553/5000000000`$ is positive, yet $`B_4=-269037/390625`$. This violates degree-two positivity. The conclusion concerns this reparametrization and this truncation. This edge prescription is the $`H=3`$ member of (17). Its critical scale is outside the small-activity interval of Theorem 7.

## NOTES — Checks and references

{notes}

**Independent review.**  The results above depend only on the arguments in the text and the mathematical inputs below. The accompanying tests are diagnostic. For the mean path, the key points to check are the second moment on page 26, the cancellation count on page 31 and the overlap split on page 32. For a focused review, check the choice of partition on page 51, the injection bound with fixed labels on page 54, the alternating sum on pages 43--45, and the count with recurring labels on page 14. The geometric comparison on page 48 must be applied to the correct open.

**Computations.**  The code tests multiplication directly in the subalgebra spanned by the actual edges, distinguishing it from the full complex with some coefficients zero. It also tests separator choices, the recursive exponents, character identities, matrix coefficients, full conditional matrices and exact singleton coefficients. No test estimates the unspecified asymptotic constant.

### Selected references

[1] W. T. Tutte, *The factorization of linear graphs*, J. London Math. Soc. 22 (1947), 107--111. See also [ETH lecture notes, Matchings in general graphs](https://ti.inf.ethz.ch/ew/Lehre/GT04/lectures/PDF/lecture6f.pdf).

[2] [*Complex Arrangements: Algebra, Geometry, Topology*](https://webhome.auburn.edu/~hks0015/cxarr.pdf), Section 1.4, especially Theorems 1.43 and 1.44. For related modular comparisons see S. Papadima and A. Suciu, [*The spectral sequence of an equivariant chain complex and homology with local coefficients*](https://arxiv.org/abs/0708.4262).

[3] P. Deligne, [*La conjecture de Weil II*](https://www.numdam.org/item/PMIHES_1980__52__137_0/). We use the weight bound for compact supports, the Grothendieck--Lefschetz trace formula, finiteness, purity and Poincaré duality in étale cohomology. See also the [Stacks Project, Trace Formula](https://stacks.math.columbia.edu/tag/03SJ).

[4] R. J. Evans, J. R. Pulham and J. Sheehan, [*On the number of complete subgraphs contained in certain graphs*](https://mathweb.ucsd.edu/~revans/Pulham.pdf), Theorem 1.

[5] D. Kunisky and X. Yu, [*A degree 4 sum-of-squares lower bound for the clique number of the Paley graph*](https://arxiv.org/abs/2211.02713).

[6] N. M. Katz, [*Exponential sums over finite fields and differential equations over the complex numbers: Some interactions*](https://web.math.princeton.edu/~nmk/old/ESDEinteractions.pdf), discussion of Hecke's theorem and split-prime angles, particularly p. 279.

[7] For context on matrix Toda equations see A. Deaño, L. Morey and P. Román, [*Non Abelian Toda-type equations and matrix valued orthogonal polynomials*](https://arxiv.org/abs/2302.14789). Section II derives its identities directly.
