# Sum-of-squares for Paley cliques at growing degrees

**Preprint 03 · 20 December 2026**  
Research direction by xiaoiecc. Derivation and drafting with ChatGPT (OpenAI). Independent review and formal verification are pending.

[PDF, 64 pages](paley_higher_sos.pdf) · [Full text](paley_higher_sos.md) · [LaTeX](paley_higher_sos.tex) · [中文导读](guide_zh.md) · [Reproducibility](checks/README.md)

## What is bounded

Let $p$ be a prime congruent to one modulo four. We maximize the sum of the singleton moments for the Paley graph subject to nonnegative moments, the Boolean clique relations and a positive semidefinite moment matrix with row degrees up to $D$. A lower bound on this optimum restricts what that relaxation can certify as an upper bound on clique size. There is no fixed-size constraint on the witness.

## Results and their scope

| Result | PDF | Scope |
| --- | --- | --- |
| Theorem 1 | [p. 5](paley_higher_sos.pdf#page=5) | A common table gives $p^{1/4-o(1)}$ at all degrees through $2D$ when $D+R=o(\log p)$. Its moments also support up to $R$ successive legal inclusions or exclusions. |
| Theorem 7 | [pp. 22–32](paley_higher_sos.pdf#page=22) | Re-expansion in the singleton mean improves the exponent at a fixed Taylor budget. A relative operator bound controls the full matrix and the change of its discrepancy from a longer path. This result is for the original graph. |
| Theorem 8 | [pp. 33–36](paley_higher_sos.pdf#page=33) | At common cutoff $8D-1$, the original path has a rank-one defect at the $p^{2/9}$ scale. The first-loss formula assumes $D=o(\sqrt{\log p})$ and prime angles bounded away from the zero of the leading coefficient. |
| Finite comparisons | [pp. 37–38](paley_higher_sos.pdf#page=37) | Exact leading minors at two small primes and a degree-six spectral grid show reversals in both directions. |
| Arithmetic input | [pp. 47–56](paley_higher_sos.pdf#page=47) | A matching bound for a mod-two complex, followed by a recursive cut for unmatched graphs, gives the character estimate. |
| Limits of the construction | [pp. 57–63](paley_higher_sos.pdf#page=57) | A sharp fourth coefficient and a negative variance example explain two obstructions. |

With $n=H+1\ge D\ge3$, the power in the sufficient objective bound changes from

```math
 \frac{n}{4(n+D)}\quad\text{to}\quad\frac{n+1}{4(n+D-1)}.
```

Both bounds have exponential prefactors detailed in the paper. At $D=3,H=23$ these powers are $2/9$ and $25/104$. For growing degree the proof still uses a comparison at exponent $1/4$. No claim of a larger uniform exponent, of an actual clique of the displayed size, or of priority is made.

## Reproduction

From this directory, with the dependencies listed in [checks](checks/README.md), run

```sh
sh checks/verify.sh
pdflatex -halt-on-error paley_higher_sos.tex
pdflatex -halt-on-error paley_higher_sos.tex
```

The main text is self-contained with respect to the other two manuscripts in the repository. See page 64 for the mathematical references and [validation.log](checks/validation.log) for the finite checks.
