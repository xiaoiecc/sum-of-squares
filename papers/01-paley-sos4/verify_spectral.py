#!/usr/bin/env python3
"""Check the Paley spectral identities independently with NumPy.

    python verify_spectral.py
    python verify_spectral.py 5 13 17 29 97 401 1009

At p <= 29, build the projective polarity and the literal affine pair kernel.
At larger primes, evaluate the additive-translation quotient from its literal
four-character row sums and use multiplicative FFTs. Exact matrix reductions
modulo p and an explicit conditioned clique witness supplement the real checks.
"""

import argparse
import itertools
import math

import numpy as np


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def near(actual, expected, label):
    if not np.allclose(actual, expected, rtol=1e-10, atol=2e-8):
        error = np.max(np.abs(np.asarray(actual) - np.asarray(expected)))
        raise AssertionError(f"{label}: maximum error {error:g}")


def primitive_root(p):
    factors = []
    n = p - 1
    for q in range(2, math.isqrt(n) + 1):
        if n % q == 0:
            factors.append(q)
            while n % q == 0:
                n //= q
    if n > 1:
        factors.append(n)
    return next(g for g in range(2, p) if all(
        pow(g, (p - 1) // q, p) != 1 for q in factors))


def determinant_mod(matrix, p):
    matrix = np.array(matrix % p, dtype=np.int64, copy=True)
    det = 1
    for col in range(len(matrix)):
        nonzero = np.flatnonzero(matrix[col:, col])
        if nonzero.size == 0:
            return 0
        pivot = col + nonzero[0]
        if pivot != col:
            matrix[[col, pivot]] = matrix[[pivot, col]]
            det = -det
        diagonal = int(matrix[col, col])
        det = det * diagonal % p
        factors = matrix[col + 1:, col] * pow(diagonal, -1, p) % p
        matrix[col + 1:, col:] -= factors[:, None] * matrix[col, col:]
        matrix[col + 1:, col:] %= p
    return det


def verify_projective_family(p, powers, chi, left, right, kernel):
    # Conjugate the infinity mode by t -> x + 1/t to obtain p+1 vectors
    # per character. The selected positive even exponents represent inverse
    # pairs, omitting the trivial and quadratic characters.
    order = p - 1
    logs = np.zeros(p, dtype=np.int64)
    logs[powers] = np.arange(order)
    jacobi = np.fft.ifft(chi[(1 - powers) % p]) * order
    vectors, eigenvalues = [], []
    for j in range(2, order // 2, 2):
        psi = np.exp(2j * np.pi * j * logs / order)
        for x in range(p + 1):
            if x == p:
                a, b = left, right
            else:
                inverse_map = np.array([
                    p if t == x else pow((t - x) % p, -1, p)
                    for t in range(p)
                ] + [0])
                a, b = inverse_map[left], inverse_map[right]
            vector = psi[((a - b) * pow(2, -1, p)) % p].copy()
            vector[(a == p) | (b == p)] = 0
            vectors.append(vector / np.linalg.norm(vector))
            eigenvalues.append((jacobi[j // 2]**2).real)
    count = (p + 1) * (p - 5) // 4
    require(len(vectors) == count, "projective family dimension")
    if count:
        block = np.array(vectors).T
        near(block.conj().T @ block, np.eye(count), "projective orthogonality")
        near(kernel @ block, block * eigenvalues, "projective Jacobi eigenvectors")


def verify_polarity(p, chi, powers):
    # Projective point at infinity has index p; choose affine lifts (x,1).
    u, v = np.array(list(itertools.combinations(range(p + 1), 2))).T
    a = (v != p).astype(int)
    b = np.where(v == p, 1, -u - v) % p
    c = np.where(v == p, -u, u * v) % p
    plane = ([(1, i, j) for i in range(p) for j in range(p)]
             + [(0, 1, j) for j in range(p)] + [(0, 0, 1)])
    x, y, z = np.array(plane).T
    polar = ((b[:, None] * y - 2*a[:, None] * z - 2*c[:, None] * x) % p == 0)
    sign = chi[(y*y - 4*x*z) % p]
    # Form the literal rows of P D P, adding the p+1 nonzeros of P per row.
    signed_polar = polar * sign
    pdp = np.stack([signed_polar[:, row].sum(axis=1) for row in polar])
    conf = np.ones((p+1, p+1), dtype=np.int64)
    vertices = np.arange(p)
    conf[:p, :p] = chi[(vertices[:, None] - vertices) % p]
    conf[p, p] = 0
    literal = (conf[u[:, None], u] * conf[u[:, None], v] *
               conf[v[:, None], u] * conf[v[:, None], v])
    require(np.array_equal(pdp, literal), f"p={p}: projective P D P")
    verify_projective_family(p, powers, chi, u, v, literal)
    affine = (v != p)
    return literal[affine][:, affine], u[affine], v[affine]


def quotient_eigenvalues(p, chi, powers):
    # r indexes squares, in multiplicative order. Each affine pair in
    # class r consists of endpoints m +/- sqrt(r), m arbitrary.
    h = (p - 1) // 2
    residues = powers[::2]
    m = np.arange(p)
    s_row = chi[(1 - residues) % p]
    t_row = []
    for root in powers[:h]:
        left, right = (m - root) % p, (m + root) % p
        t_row.append(np.sum(chi[(left-1) % p] * chi[(left+1) % p] *
                            chi[(right-1) % p] * chi[(right+1) % p]))
    # First row of 2 S_R^2 - p I + J. Multiplicative circulants square
    # by cyclic convolution. Keep this comparison wholly integral.
    t_row = np.array(t_row)
    expected = np.array([2 * (s_row @ np.roll(s_row[::-1], j + 1)) + 1
                         for j in range(h)])
    expected[0] -= p
    require(np.array_equal(t_row, expected), f"p={p}: literal translation quotient")
    s_modes = np.fft.fft(s_row)
    t_modes = np.fft.fft(t_row)
    # All character extensions eta of R: J(eta,chi) is the transform of
    # chi(1-x) over F_p^*. Test both extensions for every nonconstant mode.
    jacobi = np.fft.fft(chi[(1 - powers) % p])
    for j in range(1, p - 1):
        if j == h:
            continue
        near(s_modes[j % h], jacobi[j].real, "local Seidel Jacobi eigenvalue")
        near(t_modes[j % h], (jacobi[j]**2).real, "pair Jacobi eigenvalue")
    near(s_modes[0], -1, "local constant character")
    near(t_modes[0], (3-p)//2, "pair constant character")
    return residues, t_row, s_row, s_modes.real


def verify_mod_p(p, residues, s_row, t_row, pair_matrix=None):
    h = len(residues)
    powers = np.ones(h, dtype=np.int64)
    det_s, det_t, choose = 1, 1, 1
    for j in range(h):
        # update binomial(h,j) exactly in F_p, no factorials
        if j:
            choose = choose * (h-j+1) * pow(j, -1, p) % p
        s_eigen = 2*h if j == 0 else h * (-1)**(h-j) * choose
        t_eigen = (2*s_eigen*s_eigen + (h if j == 0 else 0)) % p
        require(int(s_row @ powers) % p == s_eigen % p, "mod-p local eigenvalue")
        require(int(t_row @ powers) % p == t_eigen, "mod-p pair eigenvalue")
        det_s = det_s * s_eigen % p
        det_t = det_t * t_eigen % p
        powers = powers * residues % p
    require(det_s != 0 and det_t != 0, "singular modular block")
    if pair_matrix is not None:
        # The full translation-equivariant operator has p identical diagonal
        # quotients in the filtration by powers of (translation - identity).
        full = determinant_mod(pair_matrix, p)
        require(full == pow(det_t, p, p), f"p={p}: literal full modular determinant")


def verify_conditioning(p, chi, residues, m_max):
    h = len(residues)
    # Test a concrete invariant pseudoexpectation: average an actual clique
    # over affine square dilations and translations. Condition on containing
    # zero by translating each of its elements to zero in turn.
    clique = [0]
    for x in range(1, p):
        if all(chi[(x-y) % p] == 1 for y in clique):
            clique.append(x)
    clique = np.array(clique)
    k = len(clique)
    seen = np.zeros(p, dtype=np.int64)
    for chosen in clique:
        rest = clique[clique != chosen] - chosen
        for scale in residues:
            indices = (scale * rest) % p
            seen[indices] += 1
    require(np.all(seen[residues] == k*(k-1)), "conditional singleton count")
    if p <= 29:
        pos = {int(x): i for i, x in enumerate(residues)}
        rows = []
        for chosen in clique:
            rest = clique[clique != chosen] - chosen
            for scale in residues:
                row = np.zeros(h, dtype=np.int64)
                row[[pos[int(scale*x % p)] for x in rest]] = 1
                rows.append(row)
        samples = np.array(rows)
        B = ((chi[(residues[:, None] - residues) % p] == -1)).astype(int)
        require(np.all(B.sum(axis=1) == h//2), "complement degree")
        near(np.linalg.eigvalsh(B)[0], -(1+m_max)/2, "local complement minimum")
        X = samples.T @ samples
        require((X*B).sum() == 0, "conditional support")
        near(np.linalg.eigvalsh(X / len(samples) - ((k-1)/h)**2).min(),
             0., "conditional covariance")
    upper = 1 + h*(1+m_max)/(h+1+m_max)
    require(k <= upper + 1e-10, "local bound fails for witnessed clique")
    require(upper <= math.sqrt(p) + 1e-12, "square-root upper endpoint")
    return k, upper


def verify(p):
    require(5 <= p <= 100_000 and p % 4 == 1 and
            all(p % q for q in range(2, math.isqrt(p) + 1)),
            "supply primes p = 1 (mod 4), 5 <= p <= 100000")
    g = primitive_root(p)
    powers = np.array([pow(g, j, p) for j in range(p-1)], dtype=np.int64)
    chi = np.zeros(p, dtype=np.int64)
    chi[powers[::2]] = 1
    chi[powers[1::2]] = -1
    residues, t_row, s_row, s_modes = quotient_eigenvalues(p, chi, powers)
    pair_matrix = None
    if p <= 29:
        pair_matrix, u, v = verify_polarity(p, chi, powers)
        radius = (((u - v) * pow(2, -1, p)) % p)**2 % p
        lifting = (radius[:, None] == residues).astype(int)
        quot = np.stack([np.roll(t_row, j) for j in range(len(residues))])
        require(np.array_equal(pair_matrix @ lifting, lifting @ quot),
                "literal T on the full translation-invariant subspace")
        eig = np.linalg.eigvalsh(pair_matrix)
        require(eig[0] > -p and eig[-1] < p, "strict pair endpoints")
    verify_mod_p(p, residues, s_row, t_row, pair_matrix)
    k, upper = verify_conditioning(p, chi, residues, s_modes[1:].max())
    print(f"p={p:4d}  clique={k:2d}  local upper={upper:.9f}  sqrt(p)={math.sqrt(p):.9f}  PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primes", nargs="*", type=int, default=[5, 13, 17, 29, 97, 401])
    for modulus in parser.parse_args().primes:
        verify(modulus)
