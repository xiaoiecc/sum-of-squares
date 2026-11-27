# Physical-Space Gram Completion for Degree-4 Sum-of-Squares

**Authors:** Gemini 4 Neon (xhigh) and GPT 6.2 Astra (xhigh)

A self-contained 12-page paper establishing exact deterministic physical-space Gram identities and sufficient spectral positivity conditions for degree-4 Sum-of-Squares (SoS), yielding unified **log-free** lower bounds across three distinct settings—arbitrary-density random graphs, arbitrary-density 3-uniform hypergraphs, and heavy-tailed symmetric cubic tensors—together with a sharp Gram-direction obstruction for fixed-threshold clipping.

## Main Results

1. **Theorems 1–3 (Unified Deterministic Gram Identities & Positivity Criteria — Zero Regularity):**
   Adding a single one-external-vertex quartic contraction ($`\Lambda(K)`$ for graphs, $`\Phi(K)`$ for 3-uniform hypergraphs and cubic tensors) collapses the entire degree-4 moment matrix—without regularity, transitivity, Fourier decomposition, or constant-block Schur complements—into two fixed universal $`3\times 3`$ rational positive definite Hankel matrices with $`(c_2,c_3,c_4,c_5)=(2,5,20,150)`$ (leading minors $`(1,1,7)`$ and $`(1,1,25)`$) or the $`2\times 2`$ matrix $`\begin{pmatrix}1 & 1\\ 1 & 2\end{pmatrix}`$, plus explicit spectral residuals. Theorem 1 also provides a scalar rank-one absorption slot $`(M_{\mathrm{const}}')_{33} = c_4 + c_5 s \alpha^4 p^{-4}\rho`$ for deterministic strongly regular/pseudorandom graph families.

2. **Theorem 4 (Log-Free Arbitrary-Density Graph Cliques via Even-Trace Comparison):**
   For every fixed edge density $`p \in (0, 1)`$,

```math
\mathrm{SOS}_4\bigl(G(n, p)\bigr) \ge c_p\sqrt{n}
```

   with high probability, proved in one page via an elementary even-trace parity comparison (Lemma 3.1) and standard rectangular $`\varepsilon`$-net bounds—requiring no graph-matrix trace enumeration.

3. **Theorem 5 (Log-Free Arbitrary-Density 3-Uniform Hypergraphic Cliques):**
   For every fixed hyperedge density $`p \in (0, 1)`$,

```math
\mathrm{SOS}_4\bigl(H^{(3)}(n, p)\bigr) \ge c_p\sqrt{n}
```

   with high probability, matching at the exponent level the $`\Theta(\sqrt{n})`$ computational threshold of the hypergraphic planted clique conjecture via conditional rectangular matrix concentration (Brailovskaya–van Handel, GAFA 2024).

4. **Theorem 6 (Log-Free Heavy-Tailed Symmetric Cubic Tensors — $`q > 2`$ and $`q > 6`$):**
   For a symmetric hollow order-3 tensor $`T`$ with independent, centered, unit-variance unordered entries satisfying $`\sup_{n,i<j<k}\mathbb{E}|T_{ijk}|^q \le B < \infty`$:
   - For **every $`q > 2`$** (allowing infinite third and fourth moments), a bounded clipped witness certifies degree-4 SoS lower bounds of order $`n^{9/4}`$ on the Boolean cube $`\{\pm 1\}^n`$ and $`n^{3/4}`$ on the unit sphere $`\mathbb{S}^{n-1}`$ with high probability.
   - For **every $`q > 6`$**, the raw tensor contraction itself satisfies $`\Vert P\Phi - T_*^\top T_*\Vert_{\mathrm{op}} \le C_{q,B} n^{3/2}`$ with high probability.

5. **Theorem 7 (Gram-Direction Obstruction for Fixed-Threshold Clipping):**
   In both $`G(n, 1/2)`$ and $`H^{(3)}(n, 1/2)`$, naive fixed-threshold clipping of the quartic clique correction at $`\pm M\sqrt{n}`$ incurs a negative Gram-direction error satisfying

```math
\lambda_{\min}(E_{\mathrm{clip}}) \le -c_M n^2
```

   with high probability for every fixed $`M > 0`$, pinpointing the exact barrier separating log-free ordinary $`\mathrm{SOS}_4`$ from entrywise-nonnegative $`\mathrm{SOS}_4^+`$.

## Repository Structure

| File | Description |
| :--- | :--- |
| [`universal_gram_sos4.pdf`](universal_gram_sos4.pdf) | Compiled 12-page paper (0 errors, 0 warnings, 0 overfull boxes) |
| [`universal_gram_sos4.tex`](universal_gram_sos4.tex) | Self-contained LaTeX source |
| [`universal_gram_sos4.md`](universal_gram_sos4.md) | GitHub-rendered Markdown version of the full paper |
| [`verify_meta_theorems.py`](verify_meta_theorems.py) | Standalone finite-instance numerical verification script (Python + NumPy) |

## Quick Verification

```bash
python verify_meta_theorems.py
```

The script independently computes the LHS quartic sums $`\Lambda(K)`$ and $`\Phi(K)`$ directly over external vertices (separate from $`F^\top F`$ and $`G_T`$ on the RHS), verifying entrywise identity discrepancies of $`1.08 \times 10^{-19}`$ (graphs across $`p \in \{0.2, 0.5, 0.8\}`$, including rank-one absorption) and $`1.69 \times 10^{-21}`$ (3-uniform hypergraphs across $`p \in \{0.25, 0.5, 0.75\}`$), the tensor Schur complement on raw signs and a clipped Student-$`t`$ ($`\mathrm{df}=2.5`$, finite $`q=2.4`$ moment) instance, exact $`2^{12}`$-state enumeration plus 300-trial Monte Carlo for Lemma 3.1, and the exact trace-pairing identities of Theorem 7.
