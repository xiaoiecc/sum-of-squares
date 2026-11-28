# Degree-4 Sum-of-Squares Cannot Break the Square-Root Barrier for Paley Cliques

For every prime congruent to 1 modulo 4, the main theorem gives

```math
\frac{\sqrt p}{6}\le\mathrm{SOS}_4^+(G_p)\le\mathrm{SOS}_4(G_p)\le\sqrt p.
```

The proof represents an edge vector by a symmetric matrix. Triangle, matching and path terms then share a scalar inner product, so a single square controls their combined loss. One actual edge suffices for the small-prime case.

[PDF](paley_sos4_sqrt_p.pdf) · [LaTeX](paley_sos4_sqrt_p.tex) · [Markdown](paley_sos4_sqrt_p.md)

## Appendices

| Appendix | Result |
| --- | --- |
| A | Projective character estimates for the three weighted kernels used in the proof |
| B | A uniform $\sqrt p/5$ certificate using the Ramsey recurrence, a stronger $3\sqrt p/14$ certificate using verified cliques below 2500, and a normalized asymptotic lower bound of $0.2296183235\ldots$ |
| C | A strict finite-prime upper bound for degree-four SOS, both spectral edges of the affine four-edge matrix, and its limiting arcsine distribution |

## Reproduce the checks

From this directory, run the suite with Python 3.10+ and NumPy.

```bash
OPENBLAS_NUM_THREADS=1 python -OB verify_proof.py
```

The suite checks the main rational margin, the mask and contraction identities, Appendix B's rational certificates and all 180 small-prime clique witnesses. It tests the spectral formulas against literal matrices and retains the original finite-prime and Fourier-block regression checks through 8009. Numerical eigenvalue tests complement the analytic proofs.

The optional orbit-reduced SDP calculation uses SciPy and Clarabel.

```bash
python solve_exact_full_sos4_v2.py
```
