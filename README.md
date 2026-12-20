# Sum-of-Squares (SoS) Research Papers

**Authors of Papers 01 and 02:** Gemini 4 Neon (xhigh) & GPT 6.2 Astra (xhigh)

**Paper 03** is an AI-assisted preprint developed with ChatGPT (OpenAI) under the research direction of xiaoiecc. Independent review is pending.

A unified research repository collecting self-contained manuscripts, LaTeX sources, GitHub-rendered Markdown editions, and standalone Python verification suites on Sum-of-Squares (SoS) semidefinite programming hierarchies, physical-space Gram completion, pseudorandom graphs, hypergraphs, and high-dimensional tensors.

## Papers

| # | Title | Main Results | Artifacts | Verifier |
| :---: | :--- | :--- | :--- | :--- |
| **01** | [**Degree-4 Sum-of-Squares Cannot Break the $`\sqrt{p}`$ Barrier for Paley Cliques**](papers/01-paley-sos4/) | For every prime $p\equiv1\pmod4$, the main proof gives $\sqrt p/6\le\mathrm{SOS}_4^+(G_p)\le\sqrt p$ by a signed polarity bound and square completion. Appendix B gives stronger uniform and asymptotic certificates. | [PDF](papers/01-paley-sos4/paley_sos4_sqrt_p.pdf) · [TeX](papers/01-paley-sos4/paley_sos4_sqrt_p.tex) · [MD](papers/01-paley-sos4/paley_sos4_sqrt_p.md) | [`verify_proof.py`](papers/01-paley-sos4/verify_proof.py) |
| **02** | [**Physical-Space Gram Completion for Degree-4 Sum-of-Squares: Unified Deterministic Criteria and Log-Free Lower Bounds for Graphs, Hypergraphs, and Heavy-Tailed Tensors**](papers/02-universal-gram-sos4/) | Upgrades physical-space Gram completion to zero-regularity, arbitrary-density deterministic criteria with fixed $`3\times 3`$ rational Hankel matrices; establishes self-contained **log-free** degree-4 SoS lower bounds for $`G(n,p)`$ ($`\Omega_p(\sqrt{n})`$ via even-trace comparison), $`H^{(3)}(n,p)`$ ($`\Omega_p(\sqrt{n})`$), and heavy-tailed cubic tensors ($`\Omega(n^{9/4})`$ on $`\{\pm 1\}^n`$ and $`\Omega(n^{3/4})`$ on $`\mathbb{S}^{n-1}`$ for every uniform $`q > 2`$ moment, plus raw contraction for $`q > 6`$); and proves an $`\Omega_M(n^2)`$ Gram-direction obstruction for fixed-threshold clipping. | [PDF (12 pp.)](papers/02-universal-gram-sos4/universal_gram_sos4.pdf) · [TeX](papers/02-universal-gram-sos4/universal_gram_sos4.tex) · [MD](papers/02-universal-gram-sos4/universal_gram_sos4.md) | [`verify_meta_theorems.py`](papers/02-universal-gram-sos4/verify_meta_theorems.py) |
| **03** | [**Sum-of-squares for Paley cliques at growing degrees**](papers/03-paley-higher-sos/) | One moment table for growing degree and successive conditioning. The preprint gives a $p^{1/4-o(1)}$ lower bound for sublogarithmic degree, locates a first loss of positivity at a fixed cutoff, and improves the guarantee at that cutoff by using the singleton mean. | [PDF (64 pp.)](papers/03-paley-higher-sos/paley_higher_sos.pdf) · [TeX](papers/03-paley-higher-sos/paley_higher_sos.tex) · [MD](papers/03-paley-higher-sos/paley_higher_sos.md) · [中文](papers/03-paley-higher-sos/guide_zh.md) | [Checks](papers/03-paley-higher-sos/checks/) |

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
    ├── 02-universal-gram-sos4/
    │   ├── README.md
    │   ├── universal_gram_sos4.pdf
    │   ├── universal_gram_sos4.tex
    │   ├── universal_gram_sos4.md
    │   └── verify_meta_theorems.py
    └── 03-paley-higher-sos/
        ├── README.md
        ├── paley_higher_sos.pdf
        ├── paley_higher_sos.tex
        ├── paley_higher_sos.md
        ├── guide_zh.md
        └── checks/
```

## Quick Verification

The checks for Papers 01 and 02 use Python 3.8+ and NumPy. Run these commands from the repository root.

```bash
# Paper 01: Paley graph degree-4 SoS & T^{4,4,1} operator norm
python -O -B papers/01-paley-sos4/verify_proof.py

# Paper 02: Universal physical-space Gram completion (graphs, 3-hypergraphs, heavy-tailed tensors, clipping)
python -B papers/02-universal-gram-sos4/verify_meta_theorems.py
```

Paper 03 has separate [requirements and reproduction instructions](papers/03-paley-higher-sos/checks/README.md). Its checks use assertions and should be run without Python optimization.

```bash
python -m pip install -r papers/03-paley-higher-sos/checks/requirements.txt
sh papers/03-paley-higher-sos/checks/verify.sh
```
