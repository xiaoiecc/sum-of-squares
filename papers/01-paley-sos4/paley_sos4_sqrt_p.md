# Degree-4 Sum-of-Squares Cannot Break the $\sqrt p$ Barrier for Paley Cliques

Gemini 4 Neon (xhigh) and GPT 6.2 Astra (xhigh)

# Abstract

For every prime $p\equiv1\bmod4$, we construct entrywise nonnegative degree-four clique pseudomoments on the Paley graph with objective $\sqrt p/6$. The proof lifts an edge vector to a symmetric matrix and completes a square shared by the triangle and four-vertex terms. A signed projective incidence product bounds the bare four-edge matrix of Kunisky and Yu. The appendices give stronger certificates and determine the limiting spectral distribution of that matrix.

# Introduction and Main Results

For a prime $p \equiv 1 \pmod 4$, let $\chi : \mathbb{F}_p \to \{-1,0,1\}$ be the Legendre symbol ($\chi(0) = 0$, $\chi(-1) = 1$) and let $S \in \mathbb{R}^{\mathbb{F}_p \times \mathbb{F}_p}_{\mathrm{sym}}$ be the Paley Seidel matrix $S_{xy} = \chi(x - y)$, which satisfies $S\mathbf{1} = 0$ and $S^2 = pI - J$ (so $\|S\|_{\mathrm{op}} = \sqrt{p}$). The *Paley graph* $G_p = (\mathbb{F}_p, E)$ has edge set $E = \{\{a,b\} \subset \mathbb{F}_p : a \neq b,\; \chi(a-b) = 1\}$; it is strongly regular with $|E| = p(p-1)/4$, degree $(p-1)/2$, and $t = (p-5)/4$ common neighbors per edge.

For a graph $G = (V, E)$, the degree-$4$ Sum-of-Squares relaxation of $\omega(G)$ is 

```math
\mathrm{SOS}_4(G) := \max \left\{ \sum_{v \in V} M_{\emptyset, \{v\}} \;\middle|\;
\begin{aligned}
&M \in \mathbb{R}^{\binom{V}{\le 2} \times \binom{V}{\le 2}}_{\mathrm{sym}},\; M_{\emptyset,\emptyset} = 1,\; M \succeq 0, \\
&M_{A,B} = y_{A \cup B},\; y_U = 0 \text{ if } U \notin \mathcal{K}(G)
\end{aligned}
\right\},
```

 where $\mathcal{K}(G)$ is the set of cliques of $G$, and $\mathrm{SOS}_4^+(G)$ additionally requires $y_U \ge 0$ for all $U$. While $\mathrm{SOS}_2(G_p) = \vartheta(\overline{G_p}) = \sqrt{p}$, the best prior lower bound at degree $4$ was the bound $\mathrm{SOS}_4(G_p) = \Omega(p^{1/3})$ proved with Feige–Krauthgamer pseudomoments \[FK03\] by Kunisky and Yu \[KY23, Theorem 1.2\], who conjectured from numerical experiments ($p \le 250$) that $\mathrm{SOS}_4(G_p)$ might beat $\sqrt{p}$ and posed bounding the bare $K_{2,2}$ matrix 

```math
T^{4,4,1}_{\{a,b\},\{u,v\}} := \mathbf{1}_{\{a,b\} \cap \{u,v\} = \emptyset}\, S_{au} S_{av} S_{bu} S_{bv} \qquad \left(\{a,b\}, \{u,v\} \in \binom{\mathbb{F}_p}{2}\right)
```

 as an open problem (\[KY23, Remark 4.21, Eq. (128)\]).

**Theorem 1**.

For every prime $p\equiv1\bmod4$, 

```math
\sqrt p/6\ \le\ \mathrm{SOS}_4^+(G_p)\ \le\ \mathrm{SOS}_4(G_p)\ \le\ \sqrt p .
```

The last inequality follows by restricting to the degree-two relaxation. Appendix B gives the stronger constants.

# A signed polarity bound

Write $T=T^{4,4,1}$. Every row has Euclidean norm $\sqrt{\binom{p-2}{2}}$. We prove the complementary estimate $\|T\|\le p$, which is the norm input to the certificate below.

#### One signed incidence product.

Identify the unordered pairs of $\mathbb P^1(\mathbb F_p)$ with the set $X$ of split quadratics with distinct roots in the projective plane of binary quadratic forms. For $q=AX^2+BXY+CY^2$, put $d(q)=B^2-4AC$. The polarization $\langle q,q'\rangle=BB'-2AC'-2A'C$ defines a polarity. Its symmetric incidence matrix $P$ satisfies $P^2=pI+J$, since a projective line has $p+1$ points and two distinct lines meet once. Define $D_{qq}=\chi(d(q))$, with all off-diagonal entries zero. For a projective pair $e=\{a,b\}$ and $f=\{u,v\}$, define $K_{ef}=\chi([a,u][a,v][b,u][b,v])$, using determinants $[x,y]=x_1y_2-x_2y_1$ of arbitrary homogeneous lifts. The entry is independent of the lifts and invariant under $\mathrm{PGL}_2$. Its affine compression is $T$. We have 

```math
K=(PDP)_{X,X}.
 
\tag{1}
```

 Indeed, if $e\ne f$, the entry of the product is the discriminant sign of the unique intersection of their polars. Normalize $e=\{0,\infty\}$, so its polar is $B=0$. After interchanging $0$ and $\infty$ if necessary, write $f=\{u,v\}$ with $u,v$ finite. The intersection is $X^2-uvY^2$, giving $\chi(4uv)=K_{ef}$, including a shared endpoint. For $e=f$, the sum of $\chi(-4AC)$ over $[A:0:C]$ is zero.

On the orthogonal complement of the constants in $\mathbb R^X$, zero extension and $P^2=pI+J$ give $|f^\top Kf|\le\|P\widetilde f\|^2=p\|f\|^2$. The constant vector has eigenvalue $-(p-1)/2$. In the normalized row $e=\{0,\infty\}$ this follows by summing $\chi(u)\chi(v)$ over distinct unordered $u,v\in\mathbb F_p^\times$. Thus $\|T\|\le\|K\|\le p$.

# A degree-four moment certificate

Assign the empty, vertex, edge, and triangle moments $1,s,as^2,bs^3$, where $s=\delta/\sqrt p$. To each four-clique $U$ assign 

```math
y_U=s^4(c+ds\Lambda_4(U)),\qquad
 \Lambda_4(U)=\sum_{x\in\mathbb F_p}\prod_{i\in U}\chi(x-i).
```

 The term $d s^5\Lambda_4(U)$ is the planted-clique correction of Hopkins, Kothari and Potechin \[HKP15, Definition 5.1\], with their signs $r_x(i)=\chi(x-i)$ and density $\omega/p=s$. Raghavendra and Schramm independently give a corrected degree-four witness \[RS16, Definitions 2.8–2.9\]. Kunisky and Yu \[KY23, footnote 6 and §7\] discuss evaluating random-graph witnesses on the Paley graph and show why some random-graph norm estimates fail there. Below we choose the moment coefficients and prove positive semidefiniteness using deterministic Paley kernel bounds.

The same value is used for every partition of $U$ into row and column sets. Thus all moment identities hold entrywise. It suffices to work on $\{\varnothing\}\cup V\cup E$ and to extend by zero on nonedge indices. The elliptic curve defined by the squarefree monic quartic has two rational points at infinity, so Hasse’s bound \[Sil09, Chap. V, Thm. 1.1\] gives $|\Lambda_4(U)+1|\le2\sqrt p$.

## A joint bound for the edge quadratic form

Write the four moment coefficients as $a s^2,b s^3,c s^4,d s^5$, where the last coefficient multiplies the affine quartic character sum $\Lambda$. Throughout this calculation $s=\delta/\sqrt p$, $d\geq0$ and $c-ds\geq0$. Let $N_{x,e}=\mathbf1_{x\in e}$, $F_{x,\{i,j\}}=S_{xi}S_{xj}$, and let $A_3,A_4,D$ be the edge-pair indicators of a shared triangle, a disjoint four-clique, and a disjoint four-clique weighted by $\Lambda$, respectively. Put 

```math
H_3=A_3-\tfrac12 N^\top N+I,\qquad
 L=J+N^\top S N+N^\top F+F^\top N .
```

 Here $J$ is the all-ones matrix on edges.

For edges $e=\{i,j\}$ and $f=\{u,v\}$, place the four cross signs $S_{iu},S_{iv},S_{ju},S_{jv}$ in a $2\times2$ array. In the expansion of the product of one plus each sign, the empty, single and adjacent-pair monomials sum to $L_{ef}$. Call the sum of the remaining monomials $K_{ef}$. These are the two matchings, four three-edge paths, and the four-edge product. On $e=f$, the array has two zeros on one diagonal and two ones on the other, giving $L_{ee}=3$, $K_{ee}=1$. On $e=\{i,j\}$ and $f=\{i,v\}$, the array has entries $0,1,1,S_{jv}$, giving $L_{ef}=6(A_3)_{ef}$, $K_{ef}=2(A_3)_{ef}$. Consequently 

```math
16A_4=L+K-4I-8A_3.                                      
\tag{2}
```

Let $W_{\rm lo}=(L-J)\odot(F^\top F)$, with $\odot$ denoting entrywise product. Let $W_{\rm hi}$ be the disjoint-pair kernel with entry $(\Lambda+1)K_{ef}$, minus $16\rho J$, where $16\rho=(p-1)T_p/[p(p+1)]$ is the constant extracted from the projective four-edge kernel in Proposition A.2. Here $T_p=\sum_{u,v}\chi(u(u-1)v(v-1)(u-v))$, and $|T_p|\le2p$: the affine vector $\chi(a-b)$ is a $T$-eigenvector of eigenvalue $T_p/2$ by translation and dilation (evaluate the row at $\{0,1\}$). Write $W=W_{\rm lo}+W_{\rm hi}$. The affine quartic kernel $F^\top F$ equals $p-2$ on the diagonal and $-2$ on distinct overlapping edges: in the latter case omitting the shared endpoint subtracts $1$ from the off-diagonal correlation $-1$. On disjoint pairs, $\Lambda=(\Lambda+1)-1$. Using the two overlap counts above now gives the second identity 

```math
16D=F^\top F+16\rho J+W-K-(3p-7)I+14 A_3.              
\tag{3}
```

Let $\mathcal J$ send a vector $z$ on unordered edges to the symmetric matrix $X$ with $X_{ij}=z_{\{i,j\}}/\sqrt2$ on both orientations of each edge, and zero elsewhere. This is an isometry for the Frobenius norm. Use the same normalization, denoted $\mathcal J_{\rm all}$, for all unordered affine pairs. Set 

```math
Y=XS/\sqrt p,\quad A=S\odot Y,\quad
  P_{\rm sym}A=(A+A^\top)/2,\quad
  h=\langle X,Y\rangle_F,\quad k=\|P_{\rm sym}A\|_F
```

 for $\|z\|_2=1$. Then $|h|\leq k\leq1$, since $S\odot X=X$ and $\|S\|_{\rm op}=\sqrt p$. The identity $S^2=pI-J$ also gives 

```math
\|Y\|_F^2=1-\|Nz\|_2^2/(2p).                           
\tag{4}
```

 The row at vertex $i$ in $X$ lists its incident edge weights, divided by $\sqrt2$. Summing the corresponding row quadratic forms of $S$ gives $z^\top H_3 z=\sqrt p\,h$.

Write $T$ for the affine four-edge sign matrix from Section 2, and extend $z$ by zero to nonedges in $Tz$. The two matching monomials in $K$ give $p j$, where $j=\langle Y,Y^\top\rangle_F=2\|P_{\rm sym}Y\|_F^2-n$ and $n=\|Y\|_F^2$. The four paths give $2p m$, where $m=\langle A,Y^\top\rangle_F$: an ordered representative is $(I\otimes S)\operatorname{diag}(S_{ij})(S\otimes I)$. In fact, an orbit of $m_0$ monomials under the two endpoint swaps has unordered sum $(m_0/2)\mathcal J^\top K_{\rm rep}\mathcal J$: each compressed entry sums the four orientations with weight $1/2$. Writing $Z=\mathcal J_{\rm all}Tz/p$ gives 

```math
z^\top Kz=p(j+2m+\langle X,Z\rangle_F),\qquad \|Z\|_F\le1.
```

For the weighted terms set $(D_u z)_{\{i,j\}}=S_{ui}S_{uj}z_{\{i,j\}}$ and let $\mathcal R$ be left multiplication by $S/\sqrt p$. Then $ND_u z=\sqrt{2p}\,A_{:u}$ and, for $i\ne u$, $(FD_u z)_i=\sqrt2\,p Z_{iu}$. The omitted diagonal meets a zero of $A$. Thus the full weighted singles and adjacent pairs have total 

```math
z^\top W_{\rm lo}z=2p^{3/2}\langle A,\mathcal R A\rangle_F+
                       4p^{3/2}\langle P_{\rm sym}A,Z\rangle_F .
```

 For $W_{\rm hi}$ the ordered disjoint matching, path and centered four-edge kernels have norm at most $4p^{3/2}$ each by Proposition A.2. Their compression factors $1,2,1/2$ give $\|W_{\rm hi}\|\le14p^{3/2}$. The factor $1/2$ cancels the factor $2$ from compressing the projective constant projector to both orientations, giving $16\rho J$ in (3).

Put 

```math
\tau=b-cs/2+7ds^2/8,\quad r=\tau\delta,\quad
 w=(c-ds)\delta^2/16,\quad v=d\delta^3/16,\qquad
 A_0=a-\tau s-cs^2/4-d(3\delta^2-7s^2)s/16 .
```

 After extracting $\tau s^3 N^\top N/2$, $cs^4L/16$ and $ds^5(F^\top F/16+\rho J)$, the exact remainder in the edge block is 

```math
R_E/s^2=A_0 I+\tau s H_3+\frac{(c-ds)s^2}{16}K+\frac{ds^3}{16}W.
```

Since $\|A\|_F,\|P_{\rm sym}A\|_F,\|Z\|_F\le1$ and $\|\mathcal R\|\le1$, the two terms of $W_{\rm lo}$ cost at most $6p^{3/2}$. Thus $\|W\|\le20p^{3/2}$.

## From the edge form to the full moment matrix

Let $z=(z_0,z_V,z_E)$. Write $A_{12}$ for the matrix indicating that a vertex and an edge span a triangle. The equality $4A_{12}=J+SN+F-2N$ follows by expanding $(1+S_{ui})(1+S_{uj})$ and checking $u=i,j$. The vertex and mixed blocks are 

```math
M_{VV}=sI+\tfrac12as^2(J-I+S),\qquad
 M_{VE}=as^2N+bs^3A_{12}.
```

 The edge block is $as^2I+bs^3A_3+cs^4A_4+ds^5D$. Equations (2) and (3) express it as the sum of the structural terms and $R_E$. Grouping terms gives a scalar Gram matrix on $(z_0,s\mathbf1^\top z_V,s^2\mathbf1^\top z_E)$ and a vertex Gram matrix on $(\sqrt{s}z_V,s^{3/2}Nz_E,s^{5/2}Fz_E)$. If an edge estimate returns $\gamma w(1-n)$ in normalized units, the matrices are 

```math
C=\begin{pmatrix}1&1&a\\1&a/2&b/4\\a&b/4&c/16+ds\rho\end{pmatrix},
 \quad G(t,s)=\begin{pmatrix}
 1+a(t-s)/2&a+b(t-2s)/4&b/4\\
 a+b(t-2s)/4&\tau/2+ct/16+\gamma(c-ds)s/32&c/16\\
 b/4&c/16&d/16
 \end{pmatrix}.
```

 Here $t$ is an eigenvalue of $sS$. The last term of $G_{22}$ follows from (4); we deduct the returned term from the residual before adding the two Gram forms.

## A short certificate for $\sqrt p/6$

An edge suffices for $p\le144$. Otherwise take $\delta=1/6$, $s=\delta/\sqrt p<1/72$ and 

```math
a=2,\qquad b=8,\qquad d=96,\qquad c=64+16\eta s,
 \qquad \eta=-96\rho,\quad |\eta|\le12.
```

 The scalar Gram is exactly $(1,1,2)^\top(1,1,2)$. Hasse gives $c+ds\Lambda\ge64-192s-96(2\delta+s)>28$.

For a unit edge vector, transpose and $Y\mapsto S\odot Y^\top$ are self-adjoint contractions fixing $X$. Decomposing $Y=hX+Y_\perp$ shows that both quadratic forms $j,m$ are at least $2h^2-n$. Use $\|T\|\le p$ and $\|W\|\le20p^{3/2}$ in the two overlap identities. Completing one square gives 

```math
z^\top R_E z/s^2\ge A_0-4w-\frac{r^2}{24w}-20v+3w(1-n).
```

 Here $A_0\ge15/8$ (use $\tau\le8$, $c\le67$), $0<r\le4/3$, $5/48\le w\le49/432$ and $v=1/36$. The first four terms therefore contribute at least $15/8-49/108-32/45-5/9=167/1080$. By (4), the last term adds $3(c-ds)s/32$ to the second diagonal of the vertex Gram.

On an eigenspace of $sS$ with eigenvalue $t$, write the first two vertex coordinates as $x=u+2y$, $y=s^{3/2}Nz$. Eliminate the third coordinate using its diagonal entry $6$. The resulting $2\times2$ form has entries 

```math
1+t-s-2/3,\qquad -(2+\eta/3)s,\qquad
 s\{2+\eta t+(33-5\eta/2-\eta^2/6)s\}.
```

 The incidence matrix satisfies $\|N\|^2=p-1$ since $NN^\top$ is nonnegative with constant row sum $p-1$. Since $|t|\le1/6$, the diagonals are at least $11/72$ and $-24s^2$, and the off-diagonal has magnitude at most $6s$. Completing the square in $x$ bounds the loss by $(24+2592/11)s^2\|y\|^2$. Summing over the eigenspaces and using $\|N\|^2\le p$ gives $\|y\|^2\le\delta^2s\|z\|^2$. In units of $s^2\|z\|^2$ the loss is at most $1/108+1/11<167/1080$. This proves positivity and yields objective $ps=\sqrt p/6$.

# Appendix A. Weighted projective kernels

For lifts $a, b, u, v \in \mathbb{F}_p^2 \setminus \{0\}$ of four distinct points in $\mathbb{P}^1(\mathbb{F}_p)$, write $[x, y] := x_1 y_2 - x_2 y_1$ and define the $\mathrm{PGL}_2(\mathbb{F}_p)$-invariant cross-ratio 

```math
r(a, b; u, v) := \frac{[a, u][b, v]}{[a, v][b, u]} \in \mathbb{F}_p \setminus \{0, 1\}.
```

 The constant component of the weighted four-edge kernel depends on the character sum 

```math
\begin{aligned}
T_p &:= \sum_{\substack{u,v \in \mathbb{F}_p \setminus \{0,1\} \\ u \neq v}} \chi\bigl(u(u-1)v(v-1)(u-v)\bigr) = \sum_{u \in \mathbb{F}_p \setminus \{0,1\}} \chi(u(u-1))\, L(u), \\
L(r) &:= \sum_{t \in \mathbb{F}_p} \chi\bigl(t(t-1)(t-r)\bigr).
\end{aligned}
\tag{5}
```

 Writing $C := \{t \in \mathbb{F}_p \setminus \{0,1\} : \chi(t) = \chi(t-1) = 1\}$ ($|C| = (p-5)/4$), note that $L(0) = L(1) = -1$, $\sum_{t \in \mathbb{F}_p} L(t) = 0$, and reversing summation gives $\sum_{t \in \mathbb{F}_p} \chi(t) L(t) = \sum_{x \neq 0,1} \chi(x(x-1))\sum_t \chi(t(x-t)) = -\sum_{x \neq 0,1} \chi(x(x-1)) = 1$, whence $\sum_{t \neq 0,1} L(t) = \sum_{t \neq 0,1} \chi(t) L(t) = \sum_{t \neq 0,1} \chi(t-1) L(t) = 2$ (using $L(1-t) = L(t)$). Expanding $(1+\chi(t))(1+\chi(t-1))$ gives $4\sum_{t \in C} L(t) = T_p + 6$. Each $t \in C$ has $N_4(0,1,t) = \frac{1}{8}(p - 15 + L(t))$ common neighbors with $\{0,1,t\}$, so summing over $t \in C$ counts the $j$ edges forming a $4$-clique with $\{0,1\}$ twice. By \[EPS81, Proposition 4\], $j = ((p-9)^2 - 4y^2)/64$ where $p = x^2 + y^2$ with $y$ even, yielding $2j = (p^2 - 20p + 81 + T_p)/32$ and hence 

```math
T_p = 2p - 4y^2 \qquad (|T_p| \le 2p).
\tag{6}
```

 To analyze the elliptic-curve trace correction $\Lambda_4(a,b,u,v) := \sum_{w \in \mathbb{F}_p} \chi((w-a)(w-b)(w-u)(w-v))$, complete the external sum over $\mathbb{P}^1(\mathbb{F}_p)$: 

```math
L^\sharp(a, b, u, v) := \sum_{w \in \mathbb{P}^1(\mathbb{F}_p)} \chi\bigl([w,a][w,b][w,u][w,v]\bigr),
```

 which equals $\Lambda_4(a, b, u, v) + 1$ on affine lifts $(x, 1)$ (the $w = \infty = (1,0)$ term gives $\chi(1^4) = 1$).

**Lemma A.1 (Cross-Ratio Identity)**.

For lifts $a, b, u, v \in \mathbb{F}_p^2 \setminus \{0\}$ of four distinct points in $\mathbb{P}^1(\mathbb{F}_p)$, 

```math
L^\sharp(a, b, u, v) = \chi([a, v][b, u])\, L(r), \qquad r = r(a, b; u, v).
```

**Proof**.

Scaling any lift by $\lambda \in \mathbb{F}_p^\times$ multiplies both sides by $\chi(\lambda)$, and both sides are $\mathrm{GL}_2(\mathbb{F}_p)$-invariant. Normalizing $(a, b, u, v) = ((1,0), (0,1), (1,1), (r,1))$ gives $[a,v][b,u] = -1$ ($\chi(-1)=1$) and $L^\sharp = \sum_{t \in \mathbb{F}_p} \chi(-t(t-1)(t-r)) = L(r)$.

Let $G = \mathrm{GL}_2(\mathbb{F}_p)$ and $T = \{\operatorname{diag}(t_1, t_2)\} \le G$, identifying $(\mathbb{P}^1(\mathbb{F}_p))^{(2)} \cong G/T$ via $gT \mapsto (g e_1, g e_2)$. For $\theta \in \{1, \chi\}$, let $W_\theta := \operatorname{Ind}_T^G(\operatorname{diag}(t_1, t_2) \mapsto \theta(t_1))$ ($\dim = p(p+1)$). Any kernel $f : G \to \mathbb{C}$ obeying the bi-equivariance law 

```math
f\bigl(\operatorname{diag}(s_1, s_2)\, g\, \operatorname{diag}(t_1, t_2)\bigr) = \theta(s_1)\theta(t_1) f(g), \qquad (T_f \phi)(h) := \frac{1}{|T|} \sum_{g \in G} f(h^{-1}g)\phi(g),
```

 defines a $G$-equivariant endomorphism $T_f$ on $W_\theta$. Writing $h^{-1}g = \bigl(\begin{smallmatrix} A & B \\ C & D \end{smallmatrix}\bigr)$, the four points are distinct iff $A, B, C, D \neq 0$ and $AD - BC \neq 0$, with $r = BC/(AD)$ and $\det(h^{-1}g) = AD(1-r)$.

Let $U_{\mathrm{diag}}\phi(a, b) := \chi([a,b])\phi(a,b)$ (using fixed lifts) and $J_{\mathrm{swap}}\phi(a,b) := \phi(b,a)$. By Lemma A.1 (evaluating at $h = I$ where $[e_1, u'] = C$, $[e_1, v'] = D$, $[e_2, u'] = -A$, $[e_2, v'] = -B$), the three weighted cross-edge operators on $(\mathbb{P}^1(\mathbb{F}_p))^{(2)}$ (zero unless all four points are distinct) unitarily become $T_f$ on $W_\theta$ with $f(g) = \theta(A) H(r)$:

<div class="center">

| Operator             | Entry on $4$ distinct points                    | Equivariant form $\widehat{K} = T_f$              | $\theta$ | $H(r)$             |
|:---------------------|:------------------------------------------------|:--------------------------------------------------|:---------|:-------------------|
| $K_{\mathrm{match}}$ | $L^\sharp(a,b,u,v)\,\chi([a,u][b,v])$           | $K_{\mathrm{match}}$                              | $1$      | $\chi(r)L(r)$      |
| $K_{K_{2,2}}$        | $L^\sharp(a,b,u,v)\,\chi([a,u][a,v][b,u][b,v])$ | $U_{\mathrm{diag}} K_{K_{2,2}} U_{\mathrm{diag}}$ | $1$      | $\chi(r(1-r))L(r)$ |
| $K_{3e}$             | $L^\sharp(a,b,u,v)\,\chi([a,u][a,v][b,u])$      | $U_{\mathrm{diag}} J_{\mathrm{swap}} K_{3e}$      | $\chi$   | $\chi(r)L(r)$      |

</div>

(For Row 3, at $h=I$, $f_{3e}(g) = \chi(-AD) L(r) \chi(ABC) = \chi(A^2 BCD) L(r) = \chi(A)\chi(r) L(r)$ since $BCD = A r D^2$.)

Recall the irreducible representations of $G = \mathrm{GL}_2(\mathbb{F}_p)$ \[Bum97, §4.1\]: $\mu \circ \det$ ($\dim 1$), twisted Steinberg $\mathrm{St}_\mu$ ($\dim p$), principal series $P(\alpha, \beta)$ ($\alpha \neq \beta$, $\dim p+1$), and cuspidals $C(\Psi)$ ($\Psi \in \widehat{\mathbb{F}_{p^2}^\times}$, $\Psi \neq \Psi^p$, $\dim p-1$). Let $\eta \in \widehat{\mathbb{F}_p^\times}$ have exact order $4$ ($\eta^2 = \chi$). By Frobenius reciprocity and Mackey’s theorem on $B \backslash G / T$ ($\operatorname{Res}_T^G \operatorname{Ind}_B^G(\alpha, \beta) = (\alpha \boxtimes \beta) \oplus (\beta \boxtimes \alpha) \oplus \operatorname{Ind}_Z^T(\alpha\beta)$) together with the cuspidal character vanishing on non-central elements of $T$: 

```math
\begin{aligned}
W_1 &\cong \mathbf{1} \oplus \mathrm{St}^{\oplus 2} \oplus \mathrm{St}_\chi \oplus \bigoplus_{\mu \notin \{1,\chi\}}^{\text{unord}} P(\mu, \mu^{-1}) \oplus \bigoplus_{\{\Psi,\Psi^p\},\,\Psi|_{\mathbb{F}_p^\times}=1}^{\text{reg.\ orb.}} C(\Psi), \\
W_\chi &\cong \mathrm{St}_\eta \oplus \mathrm{St}_{\eta^{-1}} \oplus P(1, \chi)^{\oplus 2} \oplus \bigoplus_{\alpha \notin \{1,\chi,\eta,\eta^{-1}\}}^{\text{unord}} P(\alpha, \chi\alpha^{-1}) \oplus \bigoplus_{\{\Psi,\Psi^p\},\,\Psi|_{\mathbb{F}_p^\times}=\chi}^{\text{reg.\ orb.}} C(\Psi).
\end{aligned}
```

**Proposition A.2 (Uniform $4 p^{3/2}$ Bound for the Three Weighted Operators)**.

For every prime $p \equiv 1 \pmod 4$, 

```math
\|K_{\mathrm{match}}\|_{\mathrm{op}} \le 4p^{3/2}, \qquad \|K_{3e}\|_{\mathrm{op}} \le 4p^{3/2}, \qquad \|\widehat{K}_{K_{2,2}} - \lambda_{\mathbf{1}} u_{\mathrm{proj}} u_{\mathrm{proj}}^*\|_{\mathrm{op}} \le 4p^{3/2},
```

 where $u_{\mathrm{proj}} := (p(p+1))^{-1/2}\mathbf{1}_{(\mathbb{P}^1)^{(2)}}$ spans $\mathbf{1} \subset W_1$ and $\lambda_{\mathbf{1}} = (p-1)T_p$.

**Proof**.

We treat the multiplicity-one summands, then $\mathbf{1} \oplus \mathrm{St}^{\oplus 2} \subset W_1$, and finally $P(1, \chi)^{\oplus 2} \subset W_\chi$.

**Step 1: Multiplicity-one summands (Katz–GOS–Deligne correlation bound).** On any nontrivial multiplicity-one summand $\pi \subset W_\theta$, $T_f$ acts by the scalar $\lambda_\pi(f) = \lambda(f; \pi^\vee)$, where $\lambda(f; \pi) := |T|^{-1}\allowbreak \sum_{g \in G} f(g)\operatorname{tr}\pi(g)$ and $\pi \mapsto \pi^\vee$ permutes the multiplicity-one summands. Parameterize the support of $f$ by $(D, B, s, k) \in (\mathbb{F}_p^\times)^3 \times (\mathbb{F}_p \setminus \{0,1\})$ via $A = sD$, $k = 1 - r$, $C = D^2 s(1-k)/B$. Then $\det(g) = D^2 sk$, $\operatorname{tr}(g) = D(s+1)$, no $g$ is scalar, and summing over $(D, B)$ cancels $|T| = (p-1)^2$ by central character matching $\omega_\pi = \theta$. Setting $D = 1$, the eigenvalues $x, y$ of $g$ satisfy $x + y = s + 1$ and $xy = sk$, i.e., $y = k\frac{x-1}{x-k}$ and $s = xy/k$:

- *Split case* ($\pi = P(\alpha, \beta)$ or $\mathrm{St}_\mu$ with $\alpha = \beta = \mu$, where $\mu = \chi$ in $W_1$ or $\eta^{\pm 1}$ in $W_\chi$): Since $\mu \circ \det$ has $T$-multiplicity $0$ in $W_\theta$, $\sum_g f(g)\mu(\det g) = 0$, so $\mathrm{St}_\mu$ and $\operatorname{Ind}_B^G(\mu, \mu)$ have the same trace sum. Distinct rational eigenvalues $\{x, y\}$ appear twice in the sum over $x \in \mathbb{F}_p \setminus \{0,1,k\}$ while a non-scalar repeated eigenvalue $x = y$ appears once, matching $\operatorname{tr}\operatorname{Ind}_B^G(\alpha, \beta)(g)$. Setting $U := \alpha\theta$ and $V := \beta\theta$ (both *nontrivial* in every multiplicity-one split summand), substituting $s = xy/k$ and $y = k(x-1)/(x-k)$ gives 

```math
\begin{aligned}
  \lambda(f; \pi) &= \sum_{k \in \mathbb{F}_p \setminus \{0,1\}} H(1-k)\,\theta(k)\,V(k)\, J_{U,V}(k), \\
  J_{U,V}(k) &:= \sum_{x \in \mathbb{F}_p \setminus \{0,1,k\}} U(x)\, V(x-1)\, \overline{V}(x-k).
  \end{aligned}
  \tag{7}
```

- *Cuspidal case* ($\pi = C(\Psi)$, regular, $\Psi|_{\mathbb{F}_p^\times} = \theta$): $\operatorname{tr}C(\Psi)(g)$ equals $-(\Psi(z)+\Psi(z^p))$ on nonsplit $\{z, z^p\}$, $-\Psi(z)$ on non-scalar repeated $z \in \mathbb{F}_p^\times$, and $0$ on distinct rational eigenvalues, giving 

```math
\lambda(f; C(\Psi)) = -\sum_{k \in \mathbb{F}_p \setminus \{0,1\}} H(1-k) \sum_{\substack{z \in \mathbb{F}_{p^2}^\times \\ z+z^p-1 \neq 0,\; z^{p+1}=k(z+z^p-1)}} \theta(z+z^p-1)\,\Psi(z).
  \tag{8}
```

Let $\mathcal{U}:= \mathbb{P}^1 \setminus \{0, 1, \infty\}$, fix $\ell \neq p$, and fix a nontrivial additive character $\psi_0$ of $\mathbb{F}_p$ (lifted to finite extensions $\mathbb{F}_q = \mathbb{F}_{p^n}$ by trace, with multiplicative characters lifted by norm). In the split case, let $\pi_k : \{(x, k) \in \mathbb{A}^1 \times \mathcal{U}: x \notin \{0, 1, k\}\} \to \mathcal{U}$ be the projection and set $\mathcal{J}_{U,V} := R^1(\pi_k)_!(\mathcal{L}_U(x) \otimes \mathcal{L}_V(x-1) \otimes \mathcal{L}_{\bar{V}}(x-k))$ on $\mathcal{U}$; since $U, V, \bar{V}, \bar{U} \neq 1$, it is lisse of rank $2$, pure of weight $1$, and has $\operatorname{tr}(\operatorname{Frob}_k \mid \mathcal{J}_{U,V}) = -J_{U,V}(k)$. Over every $\mathbb{F}_q = \mathbb{F}_{p^n}$ (extending $J_{U,V}(1) := \sum_{x \neq 0,1} U(x) = -1$), with $J(A, B) := \sum_{x \in \mathbb{F}_q \setminus \{0,1\}} A(x)B(1-x)$ and $g(X) := \sum_{x \in \mathbb{F}_q^\times} X(x)\psi_0(\operatorname{Tr}x)$ (so $g(1) = -1$, whence $J(X, B) = q^{-1} g(X) g(B) \overline{g(XB)}$ holds for *every* $X \in \widehat{\mathbb{F}_q^\times}$ whenever $B \neq 1$), substituting $k = xz$ gives, for *every* $\lambda \in \widehat{\mathbb{F}_q^\times}$ (including degenerate $\lambda \in \{1, \bar{U}, V, \bar{U}V\}$), 

```math
\sum_{k \in \mathbb{F}_q^\times} \lambda(k)\, J_{U,V}(k) = V(-1)\, J(\lambda U\bar{V}, V)\, J(\lambda, \bar{V}) = \frac{1}{q}\, g(\lambda U\bar{V})\, g(\lambda)\, \overline{g(\lambda U)\, g(\lambda \bar{V})}.
```

 By Katz’s normalization of the type-$(2, 2)$ hypergeometric sheaf $\mathcal{H}:= \mathcal{H}(\psi_0; \{U\bar{V}, 1\}; \{U, \bar{V}\})(1)$ on $\mathbb{G}_m$ \[Kat90, §§8.2–8.4\], the negative of this identity is the exact Mellin transform of $\operatorname{tr}(\operatorname{Frob}_k \mid \mathcal{H})$, so $\operatorname{tr}(\operatorname{Frob}_k \mid \mathcal{H}) = -J_{U,V}(k) = \operatorname{tr}(\operatorname{Frob}_k \mid \mathcal{J}_{U,V})$ for every closed point $k \in \mathcal{U}$. Since $U, V \neq 1$, the parameter sets $\{U\bar{V}, 1\}$ and $\{U, \bar{V}\}$ are disjoint; by Katz’s theorem \[Kat90, Theorems 8.4.2 and 8.4.11\] and Chebotarev, $\mathcal{J}_{U,V} \cong \mathcal{H}$ on $\mathcal{U}$ is geometrically irreducible of rank $2$, tamely ramified at $0, 1, \infty$, with projective inertia eigenvalue ratios $U/V$ at $0$ and $(UV)^{-1}$ at $\infty$ (a single size-$2$ Jordan block, unipotent up to its scalar character, when equal to $1$).

In the cuspidal case, put $\Psi' := \Psi \cdot (\theta \circ \operatorname{Norm})$ and push forward the Lang sheaf $\mathcal{L}_{\Psi'}$ \[Kat88\] along the smooth conic $\mathcal{C}_k \subset \operatorname{Res}_{\mathbb{F}_{p^2}/\mathbb{F}_p}\mathbb{G}_m$ over $\mathcal{U}$ defined by $\operatorname{Norm}(z) = k(\operatorname{Tr}(z)-1)$ to form $\mathcal{F}_\Psi := R^1(\pi_{\mathcal{C}})_! \mathcal{L}_{\Psi'}$. Base-changing to $\mathbb{F}_{p^2}$ splits $\operatorname{Res}_{\mathbb{F}_{p^2}/\mathbb{F}_p}\mathbb{G}_m$ as $\mathbb{G}_m^2$ (so $xy \neq 0$) and $\mathcal{C}_k$ as $y = k(x-1)/(x-k)$, giving $\mathcal{F}_\Psi|_{\mathcal{U}_{\mathbb{F}_{p^2}}} \cong \mathcal{L}_V(k) \otimes \mathcal{J}_{U,V}$ with $U = \Psi'$, $V = (\Psi')^p$ ($U, V \neq 1$ and $U \neq V$ by regularity). Thus $\mathcal{F}_\Psi$ is also geometrically irreducible of rank $2$, pure of weight $1$, tamely ramified, with nontrivial projective inertia ratio $U/V \neq 1$ at $0$.

Using $L(1-k) = L(k)$ ($\chi(-1)=1$), the summand of (7)–(8) is (up to sign) the trace of $\mathcal{G}= \mathcal{L}_{\mathrm{outer}} \otimes \mathcal{E}\otimes \mathcal{F}_{\mathrm{Leg}}$ on $\mathcal{U}$, where $\mathcal{L}_{\mathrm{outer}}$ is a rank-$1$ tame Kummer sheaf, $\mathcal{E}\in \{\mathcal{J}_{U,V}, \mathcal{F}_\Psi\}$, and $\mathcal{F}_{\mathrm{Leg}}$ is the Legendre elliptic-curve sheaf (rank $2$, pure of weight $1$, $\mathrm{SL}_2$ geometric monodromy, projectively unipotent at $0, 1, \infty$ \[Kat90\]):

- *Generic case ($U/V \neq 1$ or $UV \neq 1$)*: Covers all cuspidals ($U \neq V$), all $P(\mu, \mu^{-1}) \subset W_1$ ($U/V = \mu^2 \neq 1$), and all split/Steinberg summands in $W_\chi$ under consideration in Step 1 ($UV = \chi \neq 1$). Since $\mathcal{E}$ has a nontrivial projective inertia ratio at $0$ or $\infty$ whereas $\mathcal{F}_{\mathrm{Leg}}^\vee$ is projectively unipotent everywhere, $\mathcal{E}\not\cong \mathcal{L}\otimes \mathcal{F}_{\mathrm{Leg}}^\vee$ geometrically for any rank-$1$ $\mathcal{L}$. Hence $H_c^0(\mathcal{U}_{\overline{\mathbb{F}}_p}, \mathcal{G}) = H_c^2(\mathcal{U}_{\overline{\mathbb{F}}_p}, \mathcal{G}) = 0$. Tame ramification and $\chi_c(\mathcal{U}) = -1$ give $\dim H_c^1 = \operatorname{rank}(\mathcal{G}) = 4$ by Grothendieck–Ogg–Shafarevich; since $\mathcal{G}$ is pure of weight $2$, Deligne’s Weil II theorem \[Del80\] and the Grothendieck–Lefschetz trace formula for $j_! \mathcal{G}$ give $|\lambda_\pi| \le 4p^{3/2}$.

- *Quadratic Steinberg case ($\mathrm{St}_\chi \subset W_1$, $U = V = \chi$)*: Here $\mathcal{E}= \mathcal{F}_{\mathrm{Leg}}$, $\mathcal{F}_{\mathrm{Leg}}^{\otimes 2} = \operatorname{Sym}^2(\mathcal{F}_{\mathrm{Leg}}) \oplus \overline{\mathbb{Q}}_\ell(-1)$, and $\mathcal{L}_{\mathrm{outer}}$ is $\mathcal{L}_{\chi(k(1-k))}$ ($K_{\mathrm{match}}$) or $\mathcal{L}_{\chi(1-k)}$ ($K_{K_{2,2}}$). The geometrically irreducible rank-$3$ summand $\mathcal{L}_{\mathrm{outer}} \otimes \operatorname{Sym}^2(\mathcal{F}_{\mathrm{Leg}})$ has $\dim H_c^1 = 3$ and weight $2$, contributing $\le 3p^{3/2}$; the $\overline{\mathbb{Q}}_\ell(-1)$ summand contributes $p\sum_{k \neq 0,1} \chi(k(1-k)) = -p$ or $p\sum_{k \neq 0,1} \chi(1-k) = -p$. Thus $|\lambda_{\mathrm{St}_\chi}| \le 3p^{3/2} + p \le 4p^{3/2}$.

**Step 2: $\mathbf{1}$ and $\mathrm{St}^{\oplus 2}$ in $W_1$.** For any radial kernel $H(r)$ on $W_1$, write $S_H := \sum_{r \neq 0,1} H(r)$. Fixing $a, b, u$ and summing $H(r)$ over $v \notin \{a,b,u\}$ gives $S_H$. Hence on $\mathbf{1}$ the eigenvalue is $(p-1)S_H$, while on the two copies of $\mathrm{St}$ spanned by $F(a)$ and $F(b)$ ($\sum F = 0$), $(T_H F_1)(a,b) = (T_H F_2)(a,b) = -S_H(F(a) + F(b))$, giving eigenvalues $-2S_H$ and $0$. For $K_{\mathrm{match}}$, $S_H = \sum_{r \neq 0,1} \chi(r) L(r) = 2$ (so $2(p-1), -4, 0$, all $\le 4p^{3/2}$); for $\widehat{K}_{K_{2,2}}$, $S_H = T_p$ by (5)–(6) (so $|{-2T_p}| \le 4p \le 4p^{3/2}$ on $\mathrm{St}^{\oplus 2}$, while $\lambda_{\mathbf{1}} = (p-1)T_p$ is subtracted explicitly).

**Step 3: $P(1, \chi)^{\oplus 2}$ in $W_\chi$ via the projective conference matrix.** Realize $V := P(1, \chi)$ as $\{F : \mathbb{F}_p^2 \setminus \{0\} \to \mathbb{C}\mid F(\lambda x) = \chi(\lambda) F(x)\}$ with action $(\rho(g)F)(x) = F(g^{-1}x)$, and $V' := (\chi \circ \det) \otimes V \cong V$. The $G$-equivariant maps $E_1 : V \to W_\chi$, $(E_1 F)(a,b) = F(a)$, and $E_2 : V' \to W_\chi$, $(E_2 F)(a,b) = \chi([a,b]) F(b)$, satisfy $E_1^* E_1 = E_2^* E_2 = p I$ and $E_1^* E_2 = C$, where $(CF)(a) := \sum_{b \neq a} \chi([a,b]) F(b)$ intertwines $V$ and $V'$ in both directions ($C \rho(g) = \chi(\det g)\rho(g) C$). Since $\chi(-1)=1$ and $\sum_{b \neq a,c} \chi([a,b][b,c]) = 0$ for $a \neq c$, we have $C^2 = p I$ (so $C$ is symmetric with eigenvalues $\pm \sqrt{p}$ in any fixed-lift basis, and $\operatorname{Im}(E_1), \operatorname{Im}(E_2)$ span $P(1,\chi)^{\oplus 2}$).

At the reference row $(\infty, 0) = ((1,0), (0,1))$ and affine $(u, v) \in (\mathbb{F}_p^\times)^{(2)}$, $f_{3e}\!\left(\begin{smallmatrix} u & v \\ 1 & 1 \end{smallmatrix}\right) = \chi(v) L(v/u)$. Summing over $v \neq u$ ($r = v/u$) gives $\chi(u)\sum_{r \neq 0,1} \chi(r) L(r) = 2\chi(u)$, while summing over $u \neq v$ against $\chi(u - v)$ gives $\sum_{r \neq 0,1} \chi(r(1-r)) L(r) = T_p$. Since $(CF)(0) = F(\infty) + \sum_{u \in \mathbb{F}_p^\times} \chi(u)F(u)$ and $(CF)(\infty) = F(0) + \sum_{v \in \mathbb{F}_p^\times} F(v)$, $G$-equivariance of $E_1, E_2$ and the intertwining law for $C$ yield the exact operator identities 

```math
\widehat{K}_{3e} E_1 = 2(E_2 C - E_1), \qquad \widehat{K}_{3e} E_2 = T_p(E_1 C - E_2).
```

 Decomposing into an orthonormal eigenbasis of $C$ splits $P(1, \chi)^{\oplus 2}$ into $p + 1$ pairwise orthogonal $\widehat{K}_{3e}$-invariant $2$-planes $\operatorname{span}\{u_1, u_2\}$ ($u_i := p^{-1/2} E_i F$ with $CF = \epsilon\sqrt{p} F$, $\epsilon = \pm 1$). On each $2$-plane, the Gram matrix $G$ and coordinate matrix $M$ (with columns for $\widehat{K}_{3e} u_1, \widehat{K}_{3e} u_2$) are 

```math
G = \begin{pmatrix} 1 & \epsilon p^{-1/2} \\ \epsilon p^{-1/2} & 1 \end{pmatrix}, \qquad
M = \begin{pmatrix} -2 & \epsilon\sqrt{p}\,T_p \\ 2\epsilon\sqrt{p} & -T_p \end{pmatrix}, \qquad
G M = \epsilon\frac{p-1}{\sqrt{p}} \begin{pmatrix} 0 & T_p \\ 2 & 0 \end{pmatrix}.
```

 Since $G M$ is anti-diagonal and $\lambda_{\min}(G) = 1 - p^{-1/2}$, using $|T_p| \le 2p$ and $p \ge 5$, 

```math
\begin{aligned}
\|\widehat{K}_{3e}|_{\operatorname{span}\{u_1, u_2\}}\|_{\mathrm{op}}
&= \|G^{-1/2}(GM)G^{-1/2}\|_2 \\
&\le \frac{(p-1)/\sqrt{p}}{1 - p^{-1/2}}\max(2, |T_p|) = (\sqrt{p} + 1)\max(2, |T_p|) < 4p^{3/2}. \qedhere
\end{aligned}
```

# Appendix B. Stronger SOS certificates

For every admissible prime we obtain $3\sqrt p/14$; along these primes the limiting lower prefactor is at least $0.2296183235\ldots$. We first give a uniform $1/5$ certificate using the original weighted bound and the elementary Ramsey recurrence.

## Two squares for the edge remainder

Starting from the exact remainder and using $\|W_{\rm hi}\|\le14p^{3/2}$ gives 

```math
\begin{aligned}
 z^\top R_E z/s^2 \ge A_0-14v+rh+w j+2w m+
 2v\langle A,\mathcal R A\rangle_F+
 \langle wX+4vP_{\rm sym}A,Z\rangle_F.                 
\end{aligned}\tag{9}
```

Two squares remove $m$ and $Z$. First $I+\mathcal R\succeq0$ and $\mathcal RX=Y^\top$, with $\langle X,A\rangle_F=\langle X,\mathcal RX\rangle_F=h$. For $v>0$, put $t=-w/(2v)$. Expanding $\langle A-tX,(I+\mathcal R)(A-tX)\rangle_F\ge0$ gives 

```math
2v\langle A,\mathcal R A\rangle_F+2wm
 \ge -2v n-2wh-\frac{w^2}{2v}(1+h),
```

 using $\|A\|_F^2\le n$. Second, for any $q>0$, completing $\|wX+4v P_{\rm sym}A+q Z\|_F^2\ge0$ gives 

```math
\langle wX+4vP_{\rm sym}A,Z\rangle_F
 \ge -\frac{w^2+8wv h+16v^2 k^2}{2q}-\frac q2 .
```

 Because $P_{\rm sym}A=S\odot P_{\rm sym}Y$, we have $k^2\le n$ and $j\ge2k^2-n$. Substitution in (9) gives 

```math
\begin{aligned}
 z^\top R_E z/s^2 \ge {}&
 A_0-14v-\frac{w^2}{2v}-\frac{w^2}{2q}-\frac q2
 +\left(r-2w-\frac{w^2}{2v}-\frac{4wv}{q}\right)h    \notag\\[-2pt]
 &{}-(w+2v)n+\left(2w-\frac{8v^2}{q}\right)k^2 .    
\end{aligned}\tag{10}
```

## A uniform certificate without prime enumeration

Set $\delta=1/5$. For $p\ge900$ let $s=\delta/\sqrt p\le1/150$ and take 

```math
(a,b,c,d)=(47/23,\;42/5,\;70,\;104),\qquad q=13/360.
```

 The moments on cliques are $1,s,as^2,bs^3,s^4(c+ds\Lambda)$. Hasse gives $c+ds\Lambda\ge c-d(2\delta+s)>27$.

#### The edge remainder.

In (10) put $\ell=2v-w+8v^2/q$. Here $v=13/250$, $w=(70-104s)/400$, and direct substitution gives $2w<8v^2/q$ and $\ell\ge3w$ on $[0,1/150]$. Use $k^2\le n$ and retain $3w(1-n)$ from $-\ell n$. The remaining lower bound for unit $z$, in units of $s^2$, is the minimum of the following two cubics: 

```math
B_\pm(s)=A_0-14v-\frac{w^2}{2v}-\frac{w^2}{2q}-\frac q2-\ell
  \ \pm\left(r-2w-\frac{w^2}{2v}-\frac{4wv}{q}\right).
```

 Indeed $|h|\le1$. Both decrease on this interval, since 

```math
B_-'=-\frac{273}2s^2-\frac{409}{125}s-\frac{3997}{1250},
 \qquad B_+'=-\frac{273}2s^2+\frac{8366}{125}s-\frac{28531}{2500}.
```

 At $s=1/150$ the two values are respectively $19584269/10091250000$ and $76553773/20182500000$, both exceeding $1/1000$. By (4) the retained term contributes $3(c-ds)s^4\|Nz\|_2^2/32$ to the unscaled edge block.

#### Two affine matrix checks.

Use the scalar and vertex features 

```math
(z_0,s\mathbf1^\top z_V,s^2\mathbf1^\top z_E),\qquad (\sqrt s\,z_V,s^{3/2}Nz_E,s^{5/2}Fz_E).
```

 By the block identities above, including the retained incidence term, their coefficient matrices are 

```math
C=\begin{pmatrix}1&1&a\\1&a/2&b/4\\a&b/4&c/16+ds\rho\end{pmatrix},\qquad
 G(t,s)=\begin{pmatrix}
 1+a(t-s)/2 & a+b(t-2s)/4 & b/4\\
 a+b(t-2s)/4 & \tau/2+ct/16+3(c-ds)s/32 & c/16\\
 b/4&c/16&d/16
 \end{pmatrix},
```

 where $t$ is an eigenvalue of $sS$. Let $D_t=\partial_t G$. Its leading $2\times2$ block is positive definite ($ac/32-b^2/16>1/20$), and its third row and column vanish. Thus $G(t,s)\succeq G(-\delta,s)$; on vertex constants $t=0$, and we may transfer the excess $\delta D_t$ to $C$. Indeed the sums of the columns of $N$ and $F$ are respectively $2$ and $-1$. If $x,z$ denote the second and third scalar features, the vector of means of the three vertex features is $(x,2z,-sz)/(p\sqrt s)$. Since $1/(ps)=s/\delta^2$, the resulting scalar coefficient is bounded below by 

```math
C_*(s)=\left.C\right|_{\rho=-1/8}+
 \frac{s}{\delta}
 \begin{pmatrix}0&0&0\\0&a/2&b/2\\0&b/2&c/4\end{pmatrix}.
```

 The remaining vertex coefficient is bounded below by the affine matrix $G_*(s)=G(-\delta,s)-(11ds^2/32)E_{22}$. Both affine matrices are positive definite: direct substitution at each of $s=0,1/150$ yields the following strict lower bounds for their three leading minors. 

```math
\begin{array}{c|ccc}
   & 1\times1 & 2\times2 & 3\times3\\ \hline
 C_* &1/2&1/50&1/10000\\
 G_* &3/4&9/1000&1/1000
 \end{array}
```

 Convexity gives the assertion throughout the interval. This proves feasibility with objective $ps=\sqrt p/5$ for every $p\ge900$.

#### Smaller primes.

Multiplication by a nonsquare interchanges the Paley graph and its complement. Hence $p\ge R(j,j)$ guarantees a $j$-clique. Put $j=\lceil\sqrt p/5\rceil$. For $p<900$ one has $j\le6$. The cases $j\le2$ follow from the edge $\{0,1\}$. For $3\le j\le6$ the elementary Ramsey bound $R(j,j)\le {2j-2\choose j-1}$ follows by the usual neighbor/nonneighbor recurrence. Its four values $6,20,70,252$ are each at most $25(j-1)^2<p$. The clique indicator supplies an actual feasible moment matrix and completes the proof.

## Sharper bounds for two weighted kernels

Use the ordered projective kernels of Proposition A.2. For every prime $p\equiv1\pmod4$, 

```math
\|K_{\rm match}\|\le 2p^{3/2}+2p,\qquad
 \|K_{3e}\|\le 3p^{3/2}+p .
 
\tag{11}
```

 The centered four-edge kernel retains the bound $4p^{3/2}$. We give the local calculation, including the nonsplit representations. All inertia representations below are geometric.

#### The two rank-two factors.

Put $\mathcal U=\mathbb P^1-\{0,1,\infty\}$ and let $\mathcal E$ be the weight-one Legendre sheaf. For both kernels the radial factor in the coordinate $k=1-r$ is $\chi(1-k)L(k)$, where $L(k)=\sum_x\chi(x(x-1)(x-k))$. The determinant twist in the character formula is indexed by $\theta=1$ for the matching and $\theta=\chi$ for the path. By the character reduction (7) and (8), each multiplicity-one scalar is, up to sign, the trace sum of a pure weight-two rank-four sheaf $\mathcal G$ on $\mathcal U$. After a constant field extension if needed, its geometric description is 

```math
\mathcal G =
 \bigl(\mathcal L_{\chi(1-k)}\otimes\mathcal E\bigr)
 \otimes
 \bigl(\mathcal L_{(\theta V)(k)}\otimes\mathcal J_{U,V}\bigr),
 \qquad UV=\theta ,
 
\tag{12}
```

 up to a geometrically constant twist. Here $\mathcal L$ denotes a Kummer sheaf, and $\mathcal J_{U,V}$ has trace $-\sum_{x\ne0,1,k}U(x)V(x-1)\bar V(x-k)$. Both $U,V$ are nontrivial. In the split case $U=\alpha\theta$, $V=\beta\theta$, where $\alpha\beta=\theta$; this includes the multiplicity-one twisted Steinberg constituents by the same induced-character formula.

For a regular cuspidal character $\Psi$ of $\mathbb F_{p^2}^\times$, $\Psi|_{\mathbb F_p^\times}=\theta$. In the conic sum $\operatorname{Nm}(z)=k(\operatorname{Tr}(z)-1)$, the integrand $\theta(\operatorname{Tr}(z)-1)\Psi(z)$ equals $\theta(k)\Psi'(z)$ for $\Psi'=\Psi(\theta\circ\operatorname{Nm})$. The conic is inside the multiplicative torus, so the trace-minus-one factor cannot vanish. Over $\mathbb F_{p^2}$ the torus splits with coordinates $x,y$. Its norm to the original torus sends $(x,y)$ to the point with first coordinate $xy^p$, so the pulled-back Lang character sheaf has Kummer factors $U(x)V(y)$ for $U=\Psi'$, $V=(\Psi')^p$. The conic equation becomes $y=k(x-1)/(x-k)$, with $x\ne0,1,k$. Substitution gives the factor $V(k)\mathcal J_{U,V}$. Moreover, $UV=\Psi'|_{\mathbb F_p^\times}\circ\operatorname{Nm}
=\theta\circ\operatorname{Nm}$, precisely the constant-field lift of $\theta$. Regularity guarantees that $U,V$ are nontrivial. This proves (12) geometrically for cuspidals as well. The original sheaf descends to $\mathbb F_p$ and is pure of weight two, as in Proposition A.2. Passing to $\mathbb F_{p^2}$ is used only to determine geometric inertia.

#### Boundary monodromy.

The hypergeometric parameters have a short convolution proof. Factor $x-k=x(1-k/x)$ in the Euler sum, and set $a(x)=(U\bar V)(x)V(1-x)$ and $b(y)=\bar V(1-y)$. Up to $V(-1)$ the sum is $\sum_{xy=k} a(x)b(y)$. The corresponding rank-one sheaves are the type-$(1,1)$ hypergeometric sheaves with parameters $(U\bar V;U)$ and $(1;\bar V)$, up to geometrically constant twists. Indeed the type-$(1,1)$ sheaf with parameters $(A;B)$ is $\mathcal L_{A(x)}\otimes
\mathcal L_{(B/A)(1-x)}$ up to such a twist, as follows immediately from its one-variable Gauss sum. Katz’s defining multiplicative compactly supported convolution concatenates the lists, giving $\mathcal J_{U,V}$ the upper list $(U\bar V,1)$ and lower list $(U,\bar V)$. They are disjoint since $U,V\ne1$. On $\mathcal U$ the Euler fibers have only $H_c^1$: the four punctures $0,1,k,\infty$ have nontrivial characters $U,V,\bar V,\bar U$. Thus the convolution describes the required rank-two sheaf there. Katz’s local monodromy theorem for these sheaves \[Kat90, Theorems 8.4.2 and 8.4.11\] gives a tame pseudoreflection at $1$ of determinant $(U\bar V)/(U\bar V)=1$. Thus it is unipotent. At $\infty$ the two local characters are those of the Kummer sheaves $\mathcal L_{U(k)}$ and $\mathcal L_{\bar V(k)}$, with a single Jordan block for each distinct character. Stating these as Kummer sheaves in the coordinate $k$ fixes the inversion convention at infinity. These conventions can also be read off from the two charts of the Euler sum: at finite $x$ the $k$-factor is $\bar V(-k)$, and at $x=kz$ it is $U(k)$.

The Legendre sheaf has a single unipotent block of size two at each of $0,1$. At $\infty$ its twist by $\mathcal L_{\chi(1-k)}$ has a single unipotent block of size two, since $x=kz$ identifies $\mathcal E(k)$ with $\mathcal L_{\chi(k)}\otimes\mathcal E(1/k)$ and $\chi(k(1-k))$ is geometrically unramified there. At $1$, on the other hand, the twist by $\chi(1-k)$ makes all local eigenvalues of $\mathcal G$ equal to $-1$ for a tame generator. It follows that $\mathcal G$ and its dual have no geometric global invariants. The same argument applies to the four-edge kernel, which has the extra twist $\chi(k)$ and is unramified in this extra factor at $1$. In particular the quadratic Steinberg constituent needs no exception to the vanishing argument.

At infinity, the second parenthesis in (12) has Kummer characters $\theta VU=1$ and $\theta V\bar V=\theta$. For $\theta=1$ it is one unipotent block of size two. Its tensor product with the Legendre block has block sizes three and one, giving two inertia invariants. For $\theta=\chi$ its characters are distinct, so tensoring gives one invariant. Write $b$ for these respective dimensions $2$ and $1$.

#### The trace bound.

The sheaf $\mathcal G$ is tame at all three punctures. Grothendieck–Ogg–Shafarevich and the preceding vanishing give $\dim H_c^1(\mathcal U_{\overline{\mathbb F}_p},\mathcal G)=4$, with the other two compactly supported cohomology groups zero. The exact sequence for extending over $\infty$, $0\to j_!\mathcal G\to j_*\mathcal G\to
i_{\infty,*}\mathcal G^{I_\infty}\to0$ on $\mathcal U\cup\{\infty\}$, injects the $b$-dimensional invariant space into $H_c^1$ equivariantly for Frobenius. Indeed $j_*\mathcal G$ has no nonzero compactly supported section on this nonproper curve. The invariant space has weights at most two by Deligne’s boundary weight bound \[Del80, 1.8.1\], and the quotient has weights at most three by the compactly supported weight bound \[Del80, 3.3.1\]. Hence the trace sum is bounded by $(4-b)p^{3/2}+bp$. Taking $b=0$ suffices for the centered four-edge kernel on multiplicity-one summands.

The exceptional multiplicity spaces are covered by the elementary block formulas in the proof of Proposition A.2. The matching eigenvalues there have absolute value at most $2(p-1)$ for $p\ge5$. For the path the exceptional norm is at most $(\sqrt p+1)\max(2,|T_p|)\le2p^{3/2}+2p\le3p^{3/2}+p$. This proves (11) on the full spaces. With the unordered symmetric compression factors $1,2,1/2$ for matchings, paths and the four-edge term, respectively, the sum of their centered weighted contributions has norm at most 

```math
10p^{3/2}+4p .
 
\tag{13}
```

## A uniform bound with the refined weighted estimate

The improved norm (13) also gives $\mathrm{SOS}_4^+(G_p)\ge 3\sqrt p/14$ for every admissible prime. The finite clique check below covers $p<2500$. For $p\ge2500$, set 

```math
\delta=3/14,\quad S_0=3/700,\quad
 (a,b,c,d)=(203/100,83/10,69,102),\quad q=6/125,\quad \gamma=29/10 .
```

 Here $s\le S_0$, $w_-=w(S_0)\le w\le w_+=w(0)$, and $c-d(2\delta+S_0)>24$.

The refined estimate adds $4v(1-s/\delta)$ to (10). The signs and the usable part of the incidence contribution follow from the three scalar inequalities 

```math
2w_+<8v^2/q,\qquad
 \delta(b-cS_0/2)>2w_++w_+^2/(2v)+4w_+v/q,\qquad
 8v^2/q+2v-w_+>\gamma w_+ .
```

 Thus $k^2\le n$ and $h\ge-1$ give, for unit $z$, 

```math
z^\top R_Ez/s^2\ge
 A_0-r-(12+4s/\delta)v+3w-\frac{(w-4v)^2}{2q}-\frac q2
                 +\gamma w(1-n).
```

 In this interval $A_0-r\ge a-b\delta-2s$. Indeed their difference after subtracting $a-b\delta-2s$ is $s$ times 

```math
2-b+c\delta/2-3d\delta^2/16
       +(c/4-7d\delta/8)s-7ds^2/16 ,
```

 which decreases on the interval and is positive at $S_0$. As $w_+<4v$, the scalar lower bound excluding the incidence term is at least 

```math
a-b\delta-2S_0-(12+4S_0/\delta)v+3w_-
          -(4v-w_-)^2/(2q)-q/2>1/50 .
```

The scalar Gram has first two minors $1,3/200$, and determinant at least $411/14000000$. In the vertex Gram, replace the incidence coefficient $3(c-ds)s/32$ by $\gamma(c-ds)s/32$. The $t$ coefficient again has a positive definite nonzero block of determinant $229/3200$. Set $t=-\delta$ and drop the positive term $(14-\gamma)ds^2/32$ from the second diagonal. The resulting matrix is affine in $s$. At both endpoints its first three leading minors exceed $3/4$, $1/100$, and $1/20000$, respectively. These rational endpoint checks finish the certificate.

#### Finite primes.

For $p<2500$ a genuine clique of size $\lceil3\sqrt p/14\rceil$ suffices. There are 180 primes in this range with $p\equiv1\bmod4$. The following finite verification produces a witness at each one. Start at $\{0,1\}$ and form its common-neighbor set $C$. Select a vertex of maximum degree in $G_p[C]$, breaking ties by the least standard residue, append it, and intersect $C$ with its neighbors. Stop when $196\,|K|^2\ge 9p$. The procedure succeeds for all 180 primes, with at most nine additions per prime. The accompanying script `verify_contraction.py` independently checks each pair of the returned clique by Euler’s criterion. The rank-one matrix formed by its indicator evaluates the objective at $|K|$. This completes the uniform $3\sqrt p/14$ bound.

## The asymptotic constants

Let $\delta_0$ and $\delta_1$ be the unique roots in $(1/5,1/4)$ of the following two polynomials, respectively: 

```math
P_0(x)=623x^4-612x^3-54x^2-36x+15,\qquad
 P_1(x)=431x^4-420x^3-54x^2-36x+15 .
```

 Using Proposition A.2 gives $\liminf \mathrm{SOS}_4^+(G_p)/\sqrt p\ge\delta_0
=0.2151069116\ldots$ along primes $p\equiv1\pmod4$. With the refined estimate (13), the same construction gives $\liminf \mathrm{SOS}_4^+(G_p)/\sqrt p\ge\delta_1
=0.2296183235\ldots$.

To see both constants, write 

```math
B=r-2w-w^2/(2v),\qquad q=4wv/B.
```

 For $B>0$, this choice cancels $h$ from (10). If $2w-8v^2/q<0$, use $k^2\le1$ and $n\le1$ there. The normalized residual is then bounded below by 

```math
A_0+w-16v-\frac{w^2}{2v}
       -\frac{w^2+q^2}{2q}-\frac{8v^2}{q}.              
\tag{14}
```

 Under (13) the bound on $W_{\rm hi}$ changes from $14p^{3/2}$ to $10p^{3/2}+4p$. This adds $4v(1-p^{-1/2})$ to (14). No incidence contribution to the vertex Gram is used for either asymptotic estimate.

At $s=0$ take the limiting coefficients $(a,b,c,d)=(2,8,64,64/(1-\delta))$. The scalar Gram is $(1,1,2)^\top(1,1,2)$. At a vertex eigenvalue $t\in[-\delta,\delta]$, the vertex Gram is the form 

```math
(1+t)(x+2y)^2+4(x+2y)z+\frac{4}{1-\delta}z^2\ge0 .
```

 Now $r=8\delta$, $w=4\delta^2$, $v=4\delta^3/(1-\delta)$. Thus $B=6\delta(1-\delta)>0$, $q=(8/3)v^2/w$ and $2w-8v^2/q=-w<0$. Substitution in (14) gives $P_0(\delta)/(12(1-\delta)^2)$. Adding the limiting $4v$ gives $P_1(\delta)/(12(1-\delta)^2)$. Both polynomials change sign between $1/5$ and $1/4$ and decrease there. Indeed if $P=Ax^4-B'x^3-54x^2-36x+15$ is either polynomial, then $P'=x^2(4Ax-3B')-108x-36<0$ on this interval. The limiting four-clique entrywise margin $c-2d\delta=64(1-3\delta)/(1-\delta)$ is also positive there.

Fix $1/5\le\delta<\delta_i$ in the corresponding case. To make both Gram forms strictly positive at $s=0$, replace the limiting tuple by its convex combination with $(3,28,672,16000)$ of sufficiently small positive weight. For this latter tuple the leading minors of the scalar Gram are $1,1/2,1/2$. Its vertex Gram at $t=-1/4$ has leading minors $5/8,5/8,86$ and its $t$ coefficient is positive semidefinite (its nonzero block has determinant $14$). The Gram forms are affine in the tuple, and the strictly positive residual and entrywise margins and the strict signs defining $q$ persist under this perturbation by continuity. For the resulting fixed tuple, $s\to0$ with $|\rho|\le1/8$. Compactness of $t\in[-\delta,\delta]$ gives uniform Gram positivity for all sufficiently large $p$, while the scalar inequalities persist. This gives objective $\delta\sqrt p$. Taking $\delta\uparrow\delta_i$ proves both bounds.

# Appendix C. Spectral edges and the limiting distribution

We show that the two affine spectral edges satisfy 

```math
-p<\lambda_{\min}(T)\le-p+O(\sqrt p),\qquad
 p-O(\sqrt p)\le\lambda_{\max}(T)<p.
\tag{15}
```

 In particular $\|T\|/p\to1$ along all primes $p\equiv1\bmod4$. Let $A=P_{X,X}$ and let $M$ be the point–pair incidence matrix on $\mathbb P^1$. A double root $x$ lies on the polar of $e$ exactly when $x\in e$, as is seen at $e=\{0,\infty\}$. Writing $D=2\Pi_X+\Pi_{d=0}-I$ in terms of coordinate projections turns (1) into 

```math
K=2A^2+M^\top M-pI-J .
 
\tag{16}
```

#### The translation-invariant block.

Put $R=(\mathbb F_p^\times)^2$ and $S_R=(\chi(r-t))_{r,t\in R}$. Every affine pair has the form $\{m-h,m+h\}$, and its translation orbit is determined by $r=h^2\in R$. In the coordinates given by the common value on each orbit, the restriction of $T$ is exactly 

```math
T_{\mathrm{inv}}=2S_R^2-pI+J_R .
 
\tag{17}
```

 To see this, take $f$ with $\sum_{r\in R}f(r)=0$ and extend it by zero on projective pairs containing $\infty$. Each affine vertex belongs to two pairs of each radius, so $Mf=0$. The pairs with centers $m,n$ and squared radii $r,t$ are orthogonal precisely when $(m-n)^2=r+t$. Thus $(Af)(r)=\sum_{t\in R}\chi(r+t)f(t)$. At $\{a,\infty\}$ the neighbors are the finite pairs centered at $a$, so $Af$ still vanishes there. On radii this action is $S_R\Pi$, where $\Pi$ negates the radius index. Since $-1\in R$ and $\chi(-1)=1$, $\Pi$ commutes with $S_R$. The constant row sum of $S_R$ is $-1$, by $\sum_{t\in\mathbb F_p}\chi(t(1-t))=-1$. Hence $Af$ also has zero radius sum, and (16) gives (17) on this subspace. On constants the affine row sum is $(3-p)/2$, since $g(u)=\chi((u-a)(u-b))$ satisfies $\sum g=-1$ and $\sum g^2=p-2$. This gives the claimed $J_R$ term.

#### Strictness at every prime.

Let $h=|R|=(p-1)/2$. Over $\mathbb F_p$, the functions $r^k$, $0\le k<h$, form a basis on $R$. Their $S_R$ eigenvalues are 

```math
\sum_{t\in R}(1-t)^h t^k=
 \begin{cases}
  2h, & k=0,\\
  h(-1)^{h-k}\binom{h}{k},&1\le k<h .
 \end{cases}
 \pmod p .
 
\tag{18}
```

 This is the binomial theorem and character orthogonality on $R$; the local determinant is also covered by Sun \[SunDet\]. Every displayed eigenvalue is nonzero modulo $p$. Therefore (17) is invertible modulo $p$, acting on constants by $3/2$ and on the other characters by twice a nonzero square. Translation by $1$ acts on the full pair space by a permutation $\tau$ commuting with $T$, and $(\tau-I)^p=0$ in characteristic $p$. A nonzero kernel of $T$ would consequently contain a nonzero translation-fixed vector. Thus $p\nmid\det T$, ruling out either eigenvalue $\pm p$ over the reals and proving $\|T\|<p$.

#### Both spectral edges.

For a multiplicative character $\eta\notin\{1,\chi\}$ of $\mathbb F_p^\times$, its restriction to $R$ is a nonconstant $S_R$ eigenvector with eigenvalue 

```math
\sum_{t\in R}\eta(t)\chi(1-t)
  =\tfrac12\bigl(J(\eta,\chi)+J(\eta\chi,\chi)\bigr)
  =\operatorname{Re}J(\eta,\chi).
```

 Here $J(\eta,\chi)=\sum_t\eta(t)\chi(1-t)$, with characters extended by zero at zero. The last equality follows by $t\mapsto1/t$ and $\chi(-1)=1$. As $|J(\eta,\chi)|=\sqrt p$, (17) gives the exact affine eigenvalue 

```math
\operatorname{Re}\bigl(J(\eta,\chi)^2\bigr).
 
\tag{19}
```

 The localized Paley spectrum was studied by Kunisky \[KunLocal\]. Xi’s fixed-character discrepancy bound \[Xi, Theorem 1.1\] states that the proportion of these $p-3$ Jacobi sums with argument in an arc $I$ is $|I|/(2\pi)+O(p^{-1/4})$, uniformly in $I$ and $p$. Consequently an arc of length $C p^{-1/4}$ meets this family for a sufficiently large absolute $C$. Apply this at angles $0$ and $\pi/2$ and use $1-\cos u\le u^2/2$ in (19) to obtain (15). More generally, the normalized eigenvalues of the translation-invariant block have the arcsine law on $[-1,1]$ with interval discrepancy $O(p^{-1/4})$. Each nonconstant character of $R$ has exactly two extensions $\eta$, and the preimage of an interval under $\theta\mapsto\cos(2\theta)$ consists of a bounded number of arcs.

## A strict upper bound at every prime

Write $Q=(\mathbb F_p^\times)^2$, $d=|Q|=(p-1)/2$, and let $m_p$ be the largest eigenvalue of $S_Q=(\chi(x-y))_{x,y\in Q}$ on $\mathbf1^\perp$.

Conditioning on a vertex gives 

```math
\mathrm{SOS}_4(G_p)\ \le\ 1+\frac{(p-1)(1+m_p)}{p+1+2m_p}\ <\ \sqrt p.
```

 The local graph on $Q$ and its theta bound were studied by Magsino, Mixon, and Parshall \[MMP\]. Here the conditioning argument applies directly to the full degree-four relaxation, including feasible matrices with signed moments. Kunisky’s limiting spectral law for the one-vertex localization \[KunLocal\] gives $m_p/\sqrt p\to1$, so this particular upper bound improves the finite endpoint while retaining its limiting prefactor.

**Proof**.

Average a feasible matrix over translations and square dilations, and write $a$ for its vertex moment and $b$ for its edge moment. Its value is $k=pa$. We may assume $a>0$. Positivity on the empty set and the sum of all vertices gives $k^2\le k(1+d b/a)$. Put $\gamma=b/a$. Taking the principal matrix on $\{\{0\}\}\cup\{\{0,i\}:i\in Q\}$ and dividing by $a$ gives 

```math
X=(y_{\{0,i,j\}}/a)_{i,j\in Q}\succeq\gamma^2 J,
  \qquad X_{ii}=\gamma.
```

 The adjacency matrix $B=(J-I-S_Q)/2$ of the complement of the local graph has row sum $r=d/2$ and smallest eigenvalue $-t=-(1+m_p)/2$ on $\mathbf1^\perp$. The row sum follows from the Paley common-neighbor count $(p-5)/4$. Since $X$ vanishes on the support of $B$, 

```math
0=\langle B,X\rangle\ge \frac{r+t}{d}\langle J,X\rangle-t\,\mathrm{tr}(X)
    \ge (r+t)d\gamma^2-td\gamma.
```

 Thus $d\gamma\le dt/(r+t)$, proving the first inequality.

Compression gives $m_p\le\sqrt p$. An eigenvalue $\sqrt p$ would force $X^2-p$ to divide the integral characteristic polynomial of $S_Q$, contradicting (18). Finally, the displayed rational upper bound increases strictly with $m_p$ and equals $\sqrt p$ at $m_p=\sqrt p$.

#### A positive proportion of the full affine spectrum.

Let $\mu_{\rm as}$ be the arcsine probability measure on $[-1,1]$. If $N_T(pI)$ counts the eigenvalues of $T$ in $pI$ with multiplicity, then, uniformly over intervals $I\subseteq[-1,1]$, 

```math
\frac{N_T(pI)}{\binom p2}\ \ge\ \tfrac12\mu_{\rm as}(I)-O(p^{-1/4}).
 
\tag{20}
```

 In particular each fixed neighborhood of either spectral edge contains a positive proportion of the full affine spectrum.

Indeed, for an even character $\psi=\eta^2\ne1$ put $f_\infty^\psi(\{a,b\})=\psi((a-b)/2)$ on affine pairs and zero on pairs containing $\infty$. The proof of (17) gives a projective $K$-eigenvector of eigenvalue $\ell_\psi=\operatorname{Re}(J(\eta,\chi)^2)$, since applying $A$ preserves its zero extension at infinity. Put $f_x^\psi=g_x f_\infty^\psi$ for any $g_x\in\mathrm{PGL}_2(\mathbb F_p)$ sending $\infty$ to $x$, with the group acting by pullback along the inverse. Equivariance gives the same eigenvalue at all $p+1$ choices of $x$. Two choices of $g_x$ differ on the right by an affine map, hence only change the vector by a unit scalar.

Discard the two self-inverse even characters $1,\chi$ and retain one representative of each inverse pair. All the resulting $(p+1)(p-5)/4$ vectors are orthogonal. At a fixed $x$, conjugated dilations act on the line of $f_x^\psi$ by $u\mapsto\psi(u)^{-1}$, which distinguishes different characters. For $x\ne y$, conjugate $(x,y)$ to $(\infty,0)$. The common stabilizer contains all dilations $t\mapsto ut$; conjugation by inversion sends $u$ to $u^{-1}$. Thus the two lines carry weights $\psi(u)^{-1}$ and $\psi'(u)$ and are orthogonal unless $\psi'=\psi^{-1}$. Our choice excludes that case, including when $\psi'=\psi$.

The eigenvalue $\ell_\psi$ is unchanged by inverting $\psi$, since complex conjugation inverts $\eta$. Each nonconstant even character has two square roots, and removing the self-inverse case changes the proportion by $O(p^{-1})$. Hence the selected eigenvalues have the arcsine interval discrepancy $O(p^{-1/4})$ from (19). Finally $T$ is obtained from $K$ by deleting the $p$ pairs containing $\infty$. Eigenvalue interlacing changes interval counts by at most $2p$. Dividing by $\binom p2$ gives (20).

## The full limiting spectral distribution

For every interval $I\subseteq[-1,1]$, 

```math
\frac{N_T(pI)}{\binom p2}=\mu_{\rm as}(I)+O(p^{-1/4}),
 \qquad d\mu_{\rm as}(x)=\frac{dx}{\pi\sqrt{1-x^2}}.
 
\tag{21}
```

 We calculate the part of the projective spectrum complementary to the difference-character family. Besides the character table of $\mathrm{GL}_2(\mathbb F_p)$ already used in Proposition A.2, the input is Deligne’s Kloosterman sheaf: $\mathrm{Kl}_j$ has rank $j$, weight $j-1$, unipotent inertia at zero, and a single break $1/j$ at infinity \[SGA, Thm. 7.8\]. See also Katz \[Kat88, Thm. 4.1.1\].

#### The cuspidal eigenvalues.

Write $U=\ker(N:\mathbb F_{p^2}^{\times}\to\mathbb F_p^\times)$ and let $\omega$ be its quadratic character. A character $\xi$ of $U$ defines $\Psi(z)=\xi(z/z^p)$, trivial on scalars. Provided $\xi^2\ne1$, the associated cuspidal representation has dimension $p-1$, depends only on $\{\xi,\bar\xi\}$ and occurs once on ordered projective pairs. Indeed, on the diagonal torus its character vanishes off the center, and its torus-fixed multiplicity is one by averaging. The endpoint swap acts on this torus-fixed line by $-\xi(-1)$: average the character on the antidiagonal coset. On the half with split eigenvalues it is zero; on the other half the conjugate eigenvalues $z,-z$ have $z/z^p=-1$, and the character is $-2\xi(-1)$. Thus the unordered pair space contains precisely the $(p-1)/4$ regular inverse pairs with $\xi(-1)=-1$.

On such a summand the scalar for the unordered harmonic adjacency is 

```math
\lambda_A=-\tfrac12\sum_{Nz=2(\operatorname{Tr}z-1)}\Psi(z).
```

 This is the cuspidal character calculation of (8) at the harmonic cross-ratio $r=-1$ ($k=1-r=2$). Explicitly, normalize the lower right entry of the matrices in that double coset to $1$. The matrices with upper left entry $s$ have trace $s+1$ and determinant $2s$; the two free scalings cancel the torus normalization. The character contributes minus $\Psi(z)$ over conjugate roots, counting a repeated root once, and vanishes on split-distinct roots. Passing from ordered to unordered pairs divides the eigenvalue by two.

On a scalar direction $[u]$, write $z=tu$ with $t\in\mathbb F_p^\times$. The defining quadratic has $1+\chi(\operatorname{Tr}(u^2))$ solutions. The constant term sums to zero against $\Psi$. Writing $v=u/u^p$ identifies the directions with $U$, and $\chi(\operatorname{Tr}(u^2))=\omega(v)\chi(v+v^{-1})$. Choose a quartic character $\nu$ of $\mathbb F_{p^2}^\times$. Its restriction to $\mathbb F_p^\times$ is $\chi$ and it is trivial on $U$. Consequently $\chi(v+v^{-1})=\nu(1+v^2)$. Since $\xi(-1)=\omega(-1)=-1$, write $\eta^2=\xi\omega$ on $U$. Substitution $w=v^2$ gives 

```math
\lambda_A=-\tfrac12(E_\eta+E_{\eta\omega}),\qquad
 E_\eta=\sum_{w\in U}\eta(w)\nu(1+w)
       =\sum_{\operatorname{Tr}z=1}\Theta_\eta(z),\qquad
 \Theta_\eta(z)=\eta(z/z^p)\bar\nu(z).
```

 For the second equality, $w=z/z^p$ bijects the trace-one line with $U\setminus\{-1\}$, and $1+w=1/z^p$. Conjugating $z\mapsto z^p$ on this line gives $E_{\eta\omega}=\overline{E_\eta}$, using $\omega(z/z^p)=\nu(z)^2$ and $p\equiv1\pmod4$. Trace slicing the standard Gauss sum gives $G_{p^2}(\Theta_\eta)=g_p(\chi)E_\eta=\sqrt p\,E_\eta$. The trace-zero slice sums to zero because $\Theta_\eta$ restricts to $\chi$ on the scalars. Thus $|E_\eta|=\sqrt p$. The point–pair incidence constituents are trivial or Steinberg, so (16) gives the cuspidal $K$-eigenvalue $2(\operatorname{Re}E_\eta)^2-p=\operatorname{Re}(E_\eta^2)$.

#### Equidistribution on the nonsplit torus.

As $\eta$ runs through the $p+1$ characters of $U$, the $\Theta_\eta$ run through all characters restricting to $\chi$ on the scalars. Use the additive character $e^{2\pi i(\operatorname{Tr}z)/p}$ on $\mathbb F_{p^2}$. For each integer $j\ge1$, expansion and character orthogonality give 

```math
\frac1{p+1}\sum_\eta (E_\eta/\sqrt p)^j
 =p^{-j}\sum_{a\in\mathbb F_p^\times}\chi(a)\,
       \operatorname{Kl}_{j,\mathbb F_{p^2}}(a).
```

 Here the unnormalized sum on the right runs over $j$ nonzero elements with product $a$. Up to the global sign $(-1)^{j-1}$, it is the trace of $\mathrm{Frob}_a^2$ on $\mathrm{Kl}_j$, hence the difference of the traces on $\operatorname{Sym}^2\mathrm{Kl}_j$ and $\bigwedge^2\mathrm{Kl}_j$. Twist both by the Kummer sheaf of $\chi$. Their inertia at zero is quadratic times unipotent, killing $H_c^2$; also $H_c^0=0$. At infinity their breaks are at most $1/j$, since both are summands of the tensor square. Their ranks sum to $j^2$, so their total Swan conductor is at most $j$. Grothendieck–Ogg–Shafarevich on $\mathbb G_m$ gives a total $\dim H_c^1\le j$. Both sheaves have weight $2(j-1)$, so Weil II bounds the displayed moment by $j/\sqrt p$. The Erdős–Turán inequality \[KN74, Chap. 2, Thm. 2.5\] truncated at $\lfloor p^{1/4}\rfloor$ gives circle discrepancy $O(p^{-1/4})$.

Each regular unordered cuspidal parameter receives four $\eta$ values (two square roots and the inverse-pair symmetry); the excluded $\eta=1,\omega$ have total mass $O(p^{-1})$. Pushing forward by $\theta\mapsto\cos(2\theta)$ gives the arcsine discrepancy for all $(p-1)^2/4$ cuspidal dimensions. The $(p+1)(p-5)/4$ vectors in the preceding split family are orthogonal to the cuspidals: each initial vector is fixed by translations, whereas a cuspidal has no such fixed vector (average its character $p-1,-1,\ldots,-1$ on the unipotent subgroup). Their group translates retain that orthogonality. These two families leave only $2p+1$ projective dimensions. Interlacing across the $p$ deleted pairs proves (21).

The same moment calculation also proves the split equidistribution used above. Replace the quadratic field by $B=\mathbb F_p\times\mathbb F_p$ with componentwise multiplication and additive trace $(x,y)\mapsto x+y$. A character restricting to $\chi$ on the scalars has the form $\eta\boxtimes\chi\bar\eta$. Its trace-one sum equals $J(\eta,\chi\bar\eta)=\eta(-1)J(\eta,\chi)$ by the change of variable $x\mapsto x/(x-1)$. The corresponding Kloosterman function is $\operatorname{Kl}_{j,\mathbb F_p}(a)^2$, the trace on the tensor square at $a$. The same rank, Swan, and weight bound applies; omitting the two degenerate characters costs $O(p^{-1})$. Thus the two eigenvalue families are governed by trace-one sums on the two quadratic étale algebras over $\mathbb F_p$.

#### Numerical context and outlook.

The orbit-reduced SDP gives $\mathrm{SOS}_4(G_{401})\approx10.571$. The square-root lower bound shows why a sub-square-root exponent fitted at small primes cannot describe the asymptotic relaxation. Whether degree six breaks the square-root barrier remains open.

# References

\[Bum97\] D. Bump, *Automorphic Forms and Representations*, Cambridge Univ. Press, 1997.

\[Del80\] P. Deligne, *La conjecture de Weil. II*, Publ. Math. IHÉS **52** (1980), 137–252.

\[EPS81\] R. J. Evans, J. R. Pulham, and J. Sheehan, *On the number of complete subgraphs contained in certain graphs*, J. Combin. Theory Ser. B **30** (1981), 364–371.

\[FK03\] U. Feige and R. Krauthgamer, *The probable value of the Lovász–Schrijver relaxations for maximum independent set*, SIAM J. Comput. 32 (2003), 345–370. [doi:10.1137/S009753970240118X](https://doi.org/10.1137/S009753970240118X).

\[HKP15\] S. B. Hopkins, P. K. Kothari and A. Potechin, *SoS and planted clique: Tight analysis of MPW moments at all degrees and an optimal lower bound at degree four*, 2015. [arXiv:1507.05230](https://arxiv.org/abs/1507.05230).

\[RS16\] P. Raghavendra and T. Schramm, *Tight lower bounds for planted clique in the degree-4 SOS program*, revised 2016. [arXiv:1507.05136v3](https://arxiv.org/abs/1507.05136v3).

\[Sil09\] J. H. Silverman, *The Arithmetic of Elliptic Curves*, 2nd ed., Springer, 2009.

\[SGA\] P. Deligne, *Sommes trigonométriques*, in SGA $4\frac12$, Lecture Notes in Mathematics 569, Springer, 1977, 168–232.

\[KN74\] L. Kuipers and H. Niederreiter, *Uniform Distribution of Sequences*, Wiley, 1974.

\[Kat88\] N. M. Katz, *Gauss Sums, Kloosterman Sums, and Monodromy Groups*, Princeton Univ. Press, 1988.

\[Kat90\] N. M. Katz, *Exponential Sums and Differential Equations*, Princeton Univ. Press, 1990.

\[KY23\] D. Kunisky and X. Yu, *A Degree 4 Sum-Of-Squares Lower Bound for the Clique Number of the Paley Graph*, Proc. CCC 2023, LIPIcs **264**, Art. 30 (`arXiv:2211.02713v2`).

\[Xi\] P. Xi, *Equidistributions of Jacobi sums*, Theorem 1.1. [arXiv:1809.04286](https://arxiv.org/abs/1809.04286).

\[KunLocal\] D. Kunisky, *Spectral pseudorandomness and the road to improved clique number bounds for Paley graphs*, [arXiv:2303.16475](https://arxiv.org/abs/2303.16475).

\[MMP\] M. Magsino, D. G. Mixon, and H. Parshall, *Linear programming bounds for cliques in Paley graphs*, [arXiv:1907.05971](https://arxiv.org/abs/1907.05971).

\[SunDet\] Z.-W. Sun, *On some determinants with Legendre symbol entries*, Finite Fields Appl. 56 (2019), 285–307. [arXiv:1308.2900](https://arxiv.org/abs/1308.2900).
