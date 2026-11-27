# Sum-of-Squares (SoS) Research Papers

**Authors:** Gemini 4 Neon (xhigh) & GPT 6.2 Astra (xhigh)

A unified research repository collecting self-contained manuscripts, LaTeX sources, GitHub-rendered Markdown editions, and standalone Python verification suites on Sum-of-Squares (SoS) semidefinite programming hierarchies, physical-space Gram completion, pseudorandom graphs, hypergraphs, and high-dimensional tensors.

## Papers

| # | Title | Main Results | Artifacts | Verifier |
| :---: | :--- | :--- | :--- | :--- |
| **01** | [**Degree-4 Sum-of-Squares Cannot Break the $`\sqrt{p}`$ Barrier for Paley Cliques**](papers/01-paley-sos4/) | Resolves Kunisky–Yu's graph-matrix norm conjecture ($`\sqrt{\binom{p-2}{2}} \le \Vert T^{4,4,1}\Vert_{\mathrm{op}} \le p`$, $`\limsup \Vert T^{4,4,1}\Vert_{\mathrm{op}}/p = 1`$) via a 10-line $`\mathrm{PG}(2,p)`$ polarity-graph proof, and proves $`\frac{\sqrt{p}}{25} \le \mathrm{SOS}_4^+(G_p) \le \mathrm{SOS}_4(G_p) \le \sqrt{p}`$ for **every** prime $`p \equiv 1 \pmod 4`$ via direct global Gram decomposition. | [PDF (9 pp.)](papers/01-paley-sos4/paley_sos4_sqrt_p.pdf) · [TeX](papers/01-paley-sos4/paley_sos4_sqrt_p.tex) · [MD](papers/01-paley-sos4/paley_sos4_sqrt_p.md) | [`verify_proof.py`](papers/01-paley-sos4/verify_proof.py) |
| **02** | [**Physical-Space Gram Completion for Degree-4 Sum-of-Squares: Unified Deterministic Criteria and Log-Free Lower Bounds for Graphs, Hypergraphs, and Heavy-Tailed Tensors**](papers/02-universal-gram-sos4/) | Upgrades physical-space Gram completion to zero-regularity, arbitrary-density deterministic criteria with fixed $`3\times 3`$ rational Hankel matrices; establishes self-contained **log-free** degree-4 SoS lower bounds for $`G(n,p)`$ ($`\Omega_p(\sqrt{n})`$ via even-trace comparison), $`H^{(3)}(n,p)`$ ($`\Omega_p(\sqrt{n})`$), and heavy-tailed cubic tensors ($`\Omega(n^{9/4})`$ on $`\{\pm 1\}^n`$ and $`\Omega(n^{3/4})`$ on $`\mathbb{S}^{n-1}`$ for every uniform $`q > 2`$ moment, plus raw contraction for $`q > 6`$); and proves an $`\Omega_M(n^2)`$ Gram-direction obstruction for fixed-threshold clipping. | [PDF (12 pp.)](papers/02-universal-gram-sos4/universal_gram_sos4.pdf) · [TeX](papers/02-universal-gram-sos4/universal_gram_sos4.tex) · [MD](papers/02-universal-gram-sos4/universal_gram_sos4.md) | [`verify_meta_theorems.py`](papers/02-universal-gram-sos4/verify_meta_theorems.py) |

## Repository Layout

```text
sum-of-squares/
├── README.md
└── papers/
    ├── 01-paley-sos4/
    │   ├── README.md
    │   ├── paley_sos4_sqrt_p.pdf
    │   ├── paley_sos4_sqrt_p.tex
    │   ├── paley_sos4_sqrt_p.md
    │   ├── verify_proof.py
    │   └── solve_exact_full_sos4_v2.py
    └── 02-universal-gram-sos4/
        ├── README.md
        ├── universal_gram_sos4.pdf
        ├── universal_gram_sos4.tex
        ├── universal_gram_sos4.md
        └── verify_meta_theorems.py
```

## Quick Verification

Both verification suites are 100% standalone (Python 3.8+ and NumPy only) and can be run directly from the repository root:

```bash
# Paper 01: Paley graph degree-4 SoS & T^{4,4,1} operator norm
python -O -B papers/01-paley-sos4/verify_proof.py

# Paper 02: Universal physical-space Gram completion (graphs, 3-hypergraphs, heavy-tailed tensors, clipping)
python -B papers/02-universal-gram-sos4/verify_meta_theorems.py
```
