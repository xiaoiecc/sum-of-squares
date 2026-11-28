"""Check the Paley edge contractions and the finite true-clique certificates.

Run with Python 3.10+ and NumPy. All mask and clique checks use integer
arithmetic. Dense eigenvalues at small primes are numerical experiments.
"""
from fractions import Fraction
from itertools import combinations
from math import isqrt, sqrt

import numpy as np


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def paley_signs(p):
    residues = {(i * i) % p for i in range(1, p)}
    character = np.array([0 if i == 0 else 1 if i in residues else -1 for i in range(p)])
    points = np.arange(p)
    return character[(points[:, None] - points) % p]


def check_masks_and_contractions(p):
    signs = paley_signs(p)
    first, second = np.where(np.triu(signs == 1, 1))
    edges = len(first)
    a, b = first[:, None], second[:, None]
    u, v = first[None, :], second[None, :]
    A, B, C, D = signs[a, u], signs[a, v], signs[b, u], signs[b, v]
    identity = np.eye(edges, dtype=int)
    disjoint = (a != u) & (a != v) & (b != u) & (b != v)
    mask = (1 + A) * (1 + B) * (1 + C) * (1 + D)
    triangles = ((~disjoint) & (identity == 0) & (mask == 8)).astype(int)
    four_cliques = disjoint & (A == 1) & (B == 1) & (C == 1) & (D == 1)

    stars_at_center = signs[:, first] * signs[:, second]
    quartic = stars_at_center.T @ stars_at_center
    one = A + B + C + D
    stars = A * B + A * C + D * B + D * C
    match = A * D + B * C
    paths = A * B * C + A * B * D + A * C * D + B * C * D
    bare = A * B * C * D
    high = match + paths + bare
    weighted = quartic * (one + stars) + (quartic + 1) * disjoint * high
    first_identity = 1 + one + stars + high - 8 * triangles - 4 * identity
    second_identity = quartic + weighted - high + 14 * triangles - (3 * p - 7) * identity
    require(np.array_equal(first_identity, 16 * four_cliques), f"bare overlaps, p={p}")
    require(np.array_equal(second_identity, 16 * quartic * four_cliques), f"weighted overlaps, p={p}")

    # Each integer vector on unordered edges has the symmetric isometric lift X.
    # The division by sqrt(2) can be deferred to the quadratic forms, so every
    # contraction below is verified exactly, with no floating-point tolerance.
    overlap_sign = np.zeros((edges, edges), dtype=int)
    for row, (i, j) in enumerate(zip(first, second)):
        for shared, other in [(i, j), (j, i)]:
            outgoing = (first == shared) & (second != other)
            incoming = (second == shared) & (first != other)
            overlap_sign[row, outgoing] = signs[other, second[outgoing]]
            overlap_sign[row, incoming] = signs[other, first[incoming]]
    rng = np.random.default_rng(1979 + p)
    for vector in [np.ones(edges, dtype=int), *rng.integers(-3, 4, size=(6, edges))]:
        X = np.zeros((p, p), dtype=int)
        X[first, second] = X[second, first] = vector
        H = X @ signs
        Y = signs * H
        # K on ordered pairs, summed over both orientations of input edges.
        KX = np.einsum("au,av,bu,bv,uv->ab", signs, signs, signs, signs, X, optimize=True)
        # H3 has entries sign/2 on single overlaps. X above is sqrt(2) times the lift.
        require(vector @ overlap_sign @ vector == np.sum(X * H), f"triangle contraction, p={p}")
        require(2 * (vector @ (match + paths) @ vector) == np.sum(H * H.T * (1 + 2 * signs)),
                f"bare path/matching contraction, p={p}")
        require(vector @ (quartic * one) @ vector == np.sum(Y * (signs @ Y)),
                f"weighted one-edge contraction, p={p}")
        require(vector @ (quartic * stars) @ vector == np.sum(Y * KX),
                f"weighted two-star contraction, p={p}")
        require(4 * (vector @ bare @ vector) == np.sum(X * KX), f"bare K22 contraction, p={p}")


def clique_moment_experiment(p):
    signs = paley_signs(p)
    indices = [()] + [(i,) for i in range(p)]
    indices += [(i, j) for i, j in combinations(range(p), 2) if signs[i, j] == 1]
    s = 1.0 / (6 * sqrt(p))
    profile = signs[0] * signs[1]
    trace_parameter = int(profile @ signs @ profile)
    rho = (p - 1) * trace_parameter / (16 * p * (p + 1))
    a, b, c, d = 2, 8, 64 - 16 * 96 * rho * s, 96
    values = {(): 1.0}
    M = np.empty((len(indices), len(indices)))
    for row, left in enumerate(indices):
        for col in range(row + 1):
            union = tuple(sorted(set(left).union(indices[col])))
            if union not in values:
                degree = len(union)
                if any(signs[i, j] != 1 for i, j in combinations(union, 2)):
                    values[union] = 0.0
                elif degree <= 3:
                    values[union] = (1., s, a * s**2, b * s**3)[degree]
                else:
                    trace = np.prod(signs[:, union], axis=1).sum()
                    values[union] = s**4 * (c + d * s * trace)
            M[row, col] = M[col, row] = values[union]
    scale = np.sqrt(np.diag(M))
    normalized_min = np.linalg.eigvalsh(M / scale[:, None] / scale)[0]
    return len(M), min(values.values()), normalized_min


def true_clique(p):
    size = 1 + isqrt(9 * p - 1) // 14
    residue_set = {(x * x) % p for x in range(1, p)}
    clique = [0, 1]
    candidates = {u for u in residue_set if (u - 1) % p in residue_set}
    # Repeatedly retain a common neighbor of greatest induced degree.
    # Smallest residue breaks ties so the certificates can be reproduced.
    while len(clique) < size:
        require(candidates, f"greedy clique search stopped at {p}")
        chosen = max(candidates, key=lambda u: (sum((u - v) % p in residue_set for v in candidates), -u))
        clique.append(chosen)
        candidates = {v for v in candidates if (v - chosen) % p in residue_set}
    # Euler's criterion independently validates every returned edge.
    require(len(set(clique)) == len(clique), f"repeated clique vertex, p={p}")
    require(196 * len(clique)**2 >= 9 * p and 25 * len(clique)**2 >= p, f"clique size, p={p}")
    require(all(pow((a - b) % p, (p - 1) // 2, p) == 1 for a, b in combinations(clique, 2)),
            f"nonedge in clique, p={p}")
    return clique


def main():
    # Compare the edge margin and the vertex Schur loss at the uniform endpoints.
    F = Fraction
    margin = F(15, 8) - 4 * F(49, 432) - F(4, 3)**2 / (24 * F(5, 48)) - F(20, 36)
    loss = (24 + F(2592, 11)) * F(1, 6)**2 / 72
    require(margin == F(167, 1080) and loss == F(1, 108) + F(1, 11) < margin,
            "uniform sqrt(p)/6 Schur margin")
    finite = [p for p in range(5, 2500, 4) if all(p % k for k in range(2, isqrt(p) + 1))]
    largest = max(len(true_clique(p)) for p in finite)
    print(f"Greedy 3/14 and 1/5 certificates verified by Euler's criterion for all {len(finite)} primes below 2500. "
          f"Largest certificate has {largest} vertices.")
    print("p    dimension    min(entry)    min eigenvalue after diagonal normalization")
    for p in (5, 13, 17, 29, 37, 53):
        check_masks_and_contractions(p)
        dimension, entry, eigenvalue = clique_moment_experiment(p)
        print(f"{p:2d}   {dimension:6d}      {entry:.2e}        {eigenvalue:.9f}")
    print("The six small-prime matrix spectra above are experimental. The finite bound follows from true cliques.")


if __name__ == "__main__":
    main()
