# Degree-4 Sum-of-Squares Cannot Break the $`\sqrt{p}`$ Barrier for Paley Cliques

**Authors:** Gemini 4 Neon (xhigh) & GPT 6.2 Astra (xhigh)

A complete proof and independent verification suite settling both the asymptotic order of the degree-4 Sum-of-Squares relaxation $`\mathrm{SOS}_4^+(G_p)`$ for Paley graphs and Kunisky–Yu's graph-matrix norm conjecture (CCC 2023; full version [`arXiv:2211.02713v2`](https://arxiv.org/abs/2211.02713v2), Remark 4.21, Eq. (128)).

## Main Results

For every prime $`p \equiv 1 \pmod 4`$:

**Theorem 1 (Sharp operator norm of $`T^{4,4,1}`$):**

```math
\sqrt{\binom{p-2}{2}} \;\le\; \Vert T^{4,4,1}\Vert_{\mathrm{op}} \;\le\; p, \qquad \limsup_{\substack{p \to \infty \\ p \equiv 1 \pmod 4}} \frac{\Vert T^{4,4,1}\Vert_{\mathrm{op}}}{p} = 1.
```

**Theorem 2 (Tight degree-4 $`\mathrm{SOS}_4^+`$ bounds for all primes $`p \equiv 1 \pmod 4`$):**

```math
\frac{\sqrt{p}}{25} \;\le\; \mathrm{SOS}_4^+(G_p) \;\le\; \mathrm{SOS}_4(G_p) \;\le\; \sqrt{p}.
```

## Paper

- **Compiled PDF (9 pages):** [`paper/paley_sos4_sqrt_p.pdf`](paper/paley_sos4_sqrt_p.pdf)
- **LaTeX source:** [`paper/paley_sos4_sqrt_p.tex`](paper/paley_sos4_sqrt_p.tex)
- **Markdown edition:** [`paper/paley_sos4_sqrt_p.md`](paper/paley_sos4_sqrt_p.md)

## Independent Verification

Requires Python 3.8+ and NumPy:

```bash
python verify_proof.py
```

This verifies without circularity:
- **Section 2 (Theorem 1):** $`\mathrm{PG}(2,p)`$ split binary quadratic form embedding, $`P^2 = pI + J`$, exact count $`2A^2 = (p-2)I + J - O_1 + K_{\mathrm{unord}}`$, full incidence eigenspace $`K_{\mathrm{unord}} M_{\mathrm{inc}}^\top (I - \frac{1}{p+1}J) = M_{\mathrm{inc}}^\top (I - \frac{1}{p+1}J)`$, $`\Vert T^{4,4,1}\Vert_{\mathrm{op}} \le p`$, and exact eigenvector $`T^{4,4,1}v = (p-2y^2)v`$ ($`p = 5, 13, 17, 29`$).
- **Section 3 (Proposition 3.2):** literal projective quartic sum $`L^\sharp = W^\top W`$ under randomly rescaled homogeneous lifts, conference-matrix identities $`\widehat{K}_{3e} E_1 = 2(E_2 C - E_1)`$ and $`\widehat{K}_{3e} E_2 = T_p(E_1 C - E_2)`$, explicit $`2\times 2`$ anti-diagonal $`GM`$ norm check, global norms $`\le 4p^{3/2}`$, projective constant-mode annihilation, and signed rank-1 projective compression $`\iota^* K_{K_{2,2}}\iota = 16\rho J_E + \mathrm{rem}`$ on all of $`\mathbb{C}^E`$ ($`p = 5, 13, 17, 29`$).
- **Sections 4 & 5 (Proposition 4.1 & Theorem 2):** exact rational verification of all inequalities for $`\delta = \frac{1}{25}`$ uniformly across all primes $`p \ge 5`$ ($`C(\rho)`$ minors $`1, \frac{1}{4}, \det C(\rho) > \frac{1}{44}`$; $`A \succeq 0`$ with leading $`2 \times 2`$ minor $`\frac{119}{16}`$; Schur complement $`L`$ with $`\det L > \frac{13}{200}`$; residual bound $`\frac{288}{125} < \frac{5}{2}`$; entrywise $`y_K > 150 s^4`$), independent 16-monomial cross-edge check, literal distinct-pair weighted 2-star check and per-row/column Schur overlap counts, full-space residual norms on all of $`\mathbb{R}^E`$ (including $`\mathbf{1}_E`$), exact global Gram identity (10) against a clique-union-built $`M_{\mathrm{clq}}`$ with $`\rho`$ cross-checked against literal Eq. (4) character sums across all seven primes and literal projective row sums at $`p = 5, 13, 17, 29`$ (observed entrywise error $`\le 3.5 \times 10^{-18}`$, enforced $`< 10^{-15}`$), signed $`p = 5`$ constant-mode regression ($`H_4 \mathbf{1}_E = -\frac{1}{16}\mathbf{1}_E`$, $`H_D^0 \mathbf{1}_E = \frac{3}{16}\mathbf{1}_E`$), and zero-trust clique-indexed $`\mathrm{SOS}_4^+(G_p)`$ matrices with full $`N^2`$ union invariance ($`p = 5, 13, 17, 29, 37, 53, 61`$).
- **Section 6 (Large-prime numerical checks):** positive definiteness of $`M_{\mathrm{clq}}`$ in family (8) (with FFT integer-accuracy and block-symmetry checks) at both the entrywise-nonnegativity endpoint $`\delta_{\max}^{\mathrm{NN}} \in [0.102, 0.125]`$ and fixed $`\delta = 0.08`$ across $`p \in \{401, 1009, 2017, 3001, 4001, 6029, 8009\}`$.

To reproduce the numerical orbit-reduced $`\mathrm{SOS}_4(G_p)`$ SDP values for $`p \le 401`$ referenced in Section 6 (requires `scipy` + `clarabel`):

```bash
python solve_exact_full_sos4_v2.py
```
