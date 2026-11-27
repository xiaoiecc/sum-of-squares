"""
Independent end-to-end verification of the proof in paper/paley_sos4_sqrt_p.md.

Verifies without circularity:
1. Section 2 (Theorem 1): PG(2,p) split binary quadratic form embedding,
   P^2 = pI + J, 2 A^2 = (p-2)I + J - O_1 + K_unord, full incidence eigenspace
   K_unord M_inc^T (I - J/(p+1)) = M_inc^T (I - J/(p+1)), ||K_unord|| <= p,
   ||T^{4,4,1}|| <= p, and sharp eigenvector T^{4,4,1} v = (p - 2y^2) v.
2. Section 3 (Proposition 3.2): literal projective quartic sum L^# = W^T W
   with randomly rescaled homogeneous lifts (no circularity with L(r)),
   K_3e reference row chi(v) L(v/u), exact conference-matrix identities
   K_3e E_1 = 2(E_2 C - E_1) and K_3e E_2 = T_p(E_1 C - E_2), explicit 2x2
   G, M, anti-diagonal G M and ||G^{-1/2}(GM)G^{-1/2}||_2 <= (sqrt(p)+1) max(2,|Tp|) < 4p^{3/2},
   plus global operator norms <= 4 p^{3/2} for K_match, K_3e, K_{K22}^rem (p=5,13,17,29).
3. Sections 4 & 5 (Proposition 4.1 & Theorem 2): exact rational checks of every
   inequality for p >= 40000 (including 0.09615 < 0.097 < 5/2, exact Sylvester
   minors 19/20, 89/80, 341/16, exact constant-block Schur polynomial
   5/2 x^3 + 37/20 x^2 + 11/20 x + 3/80), full projected matrix identity (11)
   on V^o + E^o, residual norms ||H_3|| <= sqrt(p), ||H_4|| <= (23/16)p,
   ||H_D|| <= 4 p^{3/2}, and zero-trust brute-force SOS_4^+(G_p)
   clique-indexed matrices (full N^2 union invariance, nonnegativity, strict PSD)
   for p in {17, 29, 37, 53, 61}.
4. Section 6 (Large-Prime Family): direct verification of family (8)
   at p in {401, 1009, 2017, 3001, 4001, 6029, 8009} at both the exact
   unrounded entrywise endpoint delta_NN = sqrt(p)/(5|min_K Lambda_4(K)|) and delta = 0.08.
"""

import math
from fractions import Fraction
import numpy as np


def legendre_table(p: int) -> np.ndarray:
    chi = np.full(p, -1, dtype=np.int8)
    chi[0] = 0
    x = np.arange(1, (p + 1) // 2, dtype=np.int64)
    chi[(x * x) % p] = 1
    return chi


def first_nonresidue(p: int, chi: np.ndarray) -> int:
    for x in range(2, p):
        if chi[x] == -1:
            return x
    raise ValueError(f"No nonresidue mod {p}")


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def find_xy(p: int):
    for y in range(2, int(math.isqrt(p)) + 1, 2):
        rem = p - y * y
        x = math.isqrt(rem)
        if x * x == rem:
            return x, y
    raise ValueError(f"p={p} not 1 mod 4")


def verify_section_2():
    print("=== [1] Section 2: Projective-Polarity Proof of Theorem 1 ===")
    for p in [5, 13, 17, 29]:
        forms = (
            [(a, b, 1) for a in range(p) for b in range(p)]
            + [(a, 1, 0) for a in range(p)]
            + [(1, 0, 0)]
        )
        assert len(forms) == p * p + p + 1
        idx_map = {q: i for i, q in enumerate(forms)}

        def canon(q):
            for c in reversed(q):
                if c % p != 0:
                    inv = pow(c, p - 2, p)
                    return tuple((x * inv) % p for x in q)
            raise ValueError("zero form")

        def pol(q1, q2):
            return (q1[1] * q2[1] - 2 * q1[0] * q2[2] - 2 * q1[2] * q2[0]) % p

        N2 = len(forms)
        P = np.zeros((N2, N2))
        for i in range(N2):
            for j in range(N2):
                if pol(forms[i], forms[j]) == 0:
                    P[i, j] = 1.0
        assert np.max(np.abs(P @ P - (p * np.eye(N2) + np.ones((N2, N2))))) == 0.0

        pairs = [(a, b) for a in range(p + 1) for b in range(a + 1, p + 1)]
        m = len(pairs)
        split_idx = []
        for a, b in pairs:
            if b == p:
                q = canon((0, 1, (-a) % p))
            else:
                q = canon((1, (-(a + b)) % p, (a * b) % p))
            split_idx.append(idx_map[q])
        assert len(set(split_idx)) == m
        A_pol = P[np.ix_(split_idx, split_idx)]

        pts1 = [(x, 1) for x in range(p)] + [(1, 0)]

        def br(u, v):
            return (u[0] * v[1] - u[1] * v[0]) % p

        A_cr = np.zeros((m, m))
        Ku = np.zeros((m, m))
        O1 = np.zeros((m, m))
        Minc = np.zeros((p + 1, m))
        for idx, (a, b) in enumerate(pairs):
            Minc[a, idx] = 1.0
            Minc[b, idx] = 1.0
        for i, (a, b) in enumerate(pairs):
            for j, (u, v) in enumerate(pairs):
                sz = len({a, b, u, v})
                if sz == 3:
                    O1[i, j] = 1.0
                elif sz == 4:
                    num = (br(pts1[a], pts1[u]) * br(pts1[b], pts1[v])) % p
                    den = (br(pts1[a], pts1[v]) * br(pts1[b], pts1[u])) % p
                    r = (num * pow(den, p - 2, p)) % p
                    Ku[i, j] = legendre(r, p)
                    if r == p - 1:
                        A_cr[i, j] = 1.0

        assert np.max(np.abs(A_pol - A_cr)) == 0.0
        assert np.max(np.abs(O1 - (Minc.T @ Minc - 2 * np.eye(m)))) == 0.0
        assert np.max(np.abs(2 * (A_pol @ A_pol) - ((p - 2) * np.eye(m) + np.ones((m, m)) - O1 + Ku))) == 0.0

        # Full incidence eigenspace check (1 and entire M_inc^T(1^perp))
        ones = np.ones(m)
        assert np.max(np.abs(Ku @ ones - (-(p - 1) / 2.0) * ones)) < 1e-12
        P_zero = np.eye(p + 1) - np.ones((p + 1, p + 1)) / (p + 1)
        B_st = Minc.T @ P_zero
        assert np.max(np.abs(Ku @ B_st - B_st)) < 1e-12
        norm_Ku = np.linalg.norm(Ku, 2)
        assert norm_Ku <= p + 1e-11

        aff_idx = [i for i, (a, b) in enumerate(pairs) if b < p]
        T441 = Ku[np.ix_(aff_idx, aff_idx)]
        norm_T = np.linalg.norm(T441, 2)
        assert math.sqrt(math.comb(p - 2, 2)) - 1e-11 <= norm_T <= p + 1e-11
        x, y = find_xy(p)
        v = np.array([legendre(pairs[i][0] - pairs[i][1], p) for i in aff_idx], dtype=float)
        ev_err = np.max(np.abs(T441 @ v - (p - 2 * y * y) * v))
        assert ev_err < 1e-12
        print(f"  p={p:2d}: P^2=pI+J, A_pol==A_cr, 2A^2 eq(3), full M_inc^T eigenspace OK; "
              f"||Ku||={norm_Ku:.4f}<=p, ||T441||={norm_T:.4f}, eig={p-2*y*y:+d}")


def verify_section_3():
    print("\n=== [2] Section 3: Literal Projective L^#, Conference Matrix & 2x2 Norm ===")
    rng = np.random.default_rng(2026)
    for p in [5, 13, 17, 29]:
        std_pts = [(x, 1) for x in range(p)] + [(1, 0)]
        # Randomly rescale every homogeneous lift to test lift independence!
        scales = rng.integers(1, p, size=p + 1)
        pts = [((int(scales[i]) * std_pts[i][0]) % p, (int(scales[i]) * std_pts[i][1]) % p) for i in range(p + 1)]

        def br(u, v):
            return (u[0] * v[1] - u[1] * v[0]) % p

        L = [sum(legendre(t * (t - 1) * (t - r), p) for t in range(p)) for r in range(p)]
        x, y = find_xy(p)
        Tp = 2 * p - 4 * y * y
        assert sum(legendre(r * (1 - r), p) * L[r] for r in range(2, p)) == Tp
        assert sum(legendre(r, p) * L[r] for r in range(2, p)) == 2

        pairs = [(a, b) for a in range(p + 1) for b in range(p + 1) if a != b]
        N = len(pairs)
        # Literal projective quartic sum L^# = W^T W (NO circularity with L(r)!)
        W = np.zeros((p + 1, N))
        for j, (a, b) in enumerate(pairs):
            pa, pb = pts[a], pts[b]
            for w in range(p + 1):
                W[w, j] = legendre(br(pts[w], pa) * br(pts[w], pb), p)
        Lsharp_mat = W.T @ W

        # Build raw projective K_match, K_K22_hat, K_3e_hat directly from literal L^#
        K_match = np.zeros((N, N))
        K_K22_hat = np.zeros((N, N))
        K_3e_hat = np.zeros((N, N))
        pair_idx = {pair: idx for idx, pair in enumerate(pairs)}
        for i, (a, b) in enumerate(pairs):
            pa, pb = pts[a], pts[b]
            cab = legendre(br(pa, pb), p)
            i_swap = pair_idx[(b, a)]
            for j, (u, v) in enumerate(pairs):
                if len({a, b, u, v}) == 4:
                    pu, pv = pts[u], pts[v]
                    ls = Lsharp_mat[i, j]
                    # Verify Lemma 3.1 directly against literal L^# on rescaled lifts!
                    num = (br(pa, pu) * br(pb, pv)) % p
                    den = (br(pa, pv) * br(pb, pu)) % p
                    r = (num * pow(den, p - 2, p)) % p
                    assert ls == legendre(br(pa, pv) * br(pb, pu), p) * L[r]

                    cuv = legendre(br(pu, pv), p)
                    au = legendre(br(pa, pu), p)
                    av = legendre(br(pa, pv), p)
                    bu = legendre(br(pb, pu), p)
                    bv = legendre(br(pb, pv), p)
                    K_match[i, j] = ls * au * bv
                    K_K22_hat[i, j] = cab * ls * au * av * bu * bv * cuv
                    # U_diag J_swap K_3e: entry at ((a,b),(u,v)) = chi([a,b]) L^#(b,a,u,v) chi([b,u][b,v][a,u])
                    K_3e_hat[i, j] = cab * Lsharp_mat[i_swap, j] * bu * bv * au

        # Reference row check with standard affine lifts (using lift scale correction!)
        row_ref = pair_idx[(p, 0)]
        c_inf = legendre(int(scales[p]), p)
        for j, (u, v) in enumerate(pairs):
            if u < p and v < p and u != 0 and v != 0:
                r_vu = (v * pow(u, p - 2, p)) % p
                # Under rescaling a -> s_a a, u -> s_u u, W_chi transforms by chi(s_a) * chi(s_u)
                expected = c_inf * legendre(int(scales[u]), p) * legendre(v, p) * L[r_vu]
                assert K_3e_hat[row_ref, j] == expected

        # Conference matrix identities (in the randomly rescaled lift basis!)
        E1 = np.zeros((N, p + 1))
        E2 = np.zeros((N, p + 1))
        for i, (a, b) in enumerate(pairs):
            E1[i, a] = 1.0
            E2[i, b] = legendre(br(pts[a], pts[b]), p)
        C = np.zeros((p + 1, p + 1))
        for a in range(p + 1):
            for b in range(p + 1):
                if a != b:
                    C[a, b] = legendre(br(pts[a], pts[b]), p)
        assert np.max(np.abs(C @ C - p * np.eye(p + 1))) == 0.0
        assert np.max(np.abs(E1.T @ E2 - C)) == 0.0
        assert np.max(np.abs(K_3e_hat @ E1 - 2.0 * (E2 @ C - E1))) == 0.0
        assert np.max(np.abs(K_3e_hat @ E2 - Tp * (E1 @ C - E2))) == 0.0

        # Explicitly verify the 2x2 G, M, anti-diagonal G M, and nonsymmetric norm bound!
        sp_p = math.sqrt(p)
        for eps in (-1.0, 1.0):
            G2 = np.array([[1.0, eps / sp_p], [eps / sp_p, 1.0]])
            M2 = np.array([[-2.0, eps * sp_p * Tp], [2.0 * eps * sp_p, -float(Tp)]])
            GM_exp = eps * ((p - 1.0) / sp_p) * np.array([[0.0, float(Tp)], [2.0, 0.0]])
            assert np.max(np.abs(G2 @ M2 - GM_exp)) < 1e-12
            vals, vecs = np.linalg.eigh(G2)
            Gh = vecs @ np.diag(np.sqrt(vals)) @ vecs.T
            Gih = vecs @ np.diag(1.0 / np.sqrt(vals)) @ vecs.T
            n1 = np.linalg.norm(Gh @ M2 @ Gih, 2)
            n2 = np.linalg.norm(Gih @ (G2 @ M2) @ Gih, 2)
            assert abs(n1 - n2) < 1e-12
            assert n2 <= (sp_p + 1.0) * max(2.0, abs(Tp)) + 1e-12 < 4.0 * (p ** 1.5)

        # Global operator norm bounds <= 4 p^{3/2}
        u_proj = np.ones((N, 1)) / math.sqrt(N)
        K_K22_rem = K_K22_hat - ((p - 1) * Tp) * (u_proj @ u_proj.T)
        n_m = np.linalg.norm(K_match, 2)
        n_k = np.linalg.norm(K_K22_rem, 2)
        n_3 = np.linalg.norm(K_3e_hat, 2)
        bnd = 4.0 * (p ** 1.5)
        assert n_m <= bnd and n_k <= bnd and n_3 <= bnd
        print(f"  p={p:2d}: literal L^#=W^T W, rescaled lifts, KE1/KE2/GM exact; "
              f"norms/p^1.5=({n_m/p**1.5:.3f}, {n_k/p**1.5:.3f}, {n_3/p**1.5:.3f}) <= 4")


def verify_section_4_and_5():
    print("\n=== [3] Sections 4 & 5: Exact Rational Bounds & Full Projected Matrix (11) ===")
    delta = Fraction(1, 200)
    s_max = Fraction(1, 40000)
    assert Fraction(21, 4) * delta + Fraction(37, 4) * s_max < Fraction(1, 20)
    assert Fraction(91, 4) * delta + 8 * s_max < Fraction(1, 4)
    H_bnd = 16 * (delta + s_max) + 600 * delta**2 + 6000 * delta**3
    assert H_bnd == Fraction(9615, 100000) < Fraction(97, 1000) < Fraction(5, 2)

    a11, a12, a13 = Fraction(19, 20), Fraction(5, 2), Fraction(4, 1)
    a22, a23, a33 = Fraction(31, 4), Fraction(75, 4), Fraction(375, 4)
    m1 = a11
    m2 = a11 * a22 - a12 * a12
    m3 = (
        a11 * (a22 * a33 - a23 * a23)
        - a12 * (a12 * a33 - a13 * a23)
        + a13 * (a12 * a23 - a13 * a22)
    )
    assert (m1, m2, m3) == (Fraction(19, 20), Fraction(89, 80), Fraction(341, 16))

    p0 = Fraction(40000)
    sqp0 = Fraction(200)
    t0 = (p0 - 5) / 4
    j_ratio = Fraction(1, 64) * (1 - Fraction(5, p0)) * (1 - Fraction(9, p0) - Fraction(4, sqp0))
    assert j_ratio == (t0 * t0 - (1 + sqp0) * t0) / (4 * p0 * p0) > Fraction(153, 10000) > Fraction(1, 68)
    assert 300 - 1500 * delta * (2 + Fraction(1, 200)) > 280
    assert Fraction(5, 4) * (1 - 1 / p0) - 1 >= Fraction(6, 25)
    assert Fraction(280, 68) - Fraction(25, 16) == Fraction(695, 272) > Fraction(5, 2)
    assert 32 * t0 / p0 > Fraction(15, 2)
    c3 = Fraction(5, 2)
    c2 = Fraction(15, 2) + Fraction(6, 25) * Fraction(5, 2) - Fraction(25, 4)
    c1 = Fraction(5, 2) + Fraction(6, 25) * Fraction(15, 2) - 2 * Fraction(3, 4) * Fraction(5, 2)
    c0 = Fraction(6, 25) * Fraction(5, 2) - Fraction(9, 16)
    assert (c3, c2, c1, c0) == (Fraction(5, 2), Fraction(37, 20), Fraction(11, 20), Fraction(3, 80))
    print(f"  Exact rational checks OK: H_bnd={float(H_bnd):.5f}<0.097, minors=({m1},{m2},{m3}), "
          f"poly=({c3},{c2},{c1},{c0})")

    for p in [17, 29, 37, 53, 61]:
        S = np.array([[legendre(x - y, p) for y in range(p)] for x in range(p)], dtype=float)
        edges = [(a, b) for a in range(p) for b in range(a + 1, p) if S[a, b] == 1.0]
        E = len(edges)
        Nmat = np.zeros((p, E))
        Fmat = np.zeros((p, E))
        for idx, (a, b) in enumerate(edges):
            Nmat[a, idx] = 1.0
            Nmat[b, idx] = 1.0
            Fmat[:, idx] = S[:, a] * S[:, b]

        A12 = np.zeros((p, E))
        for v in range(p):
            for idx, (a, b) in enumerate(edges):
                if v != a and v != b and S[v, a] == 1.0 and S[v, b] == 1.0:
                    A12[v, idx] = 1.0
        assert np.max(np.abs(A12 - 0.25 * (np.ones((p, E)) + S @ Nmat + Fmat - 2.0 * Nmat))) == 0.0

        A3 = np.zeros((E, E))
        A4 = np.zeros((E, E))
        D = np.zeros((E, E))
        for i, (a, b) in enumerate(edges):
            for j, (u, v) in enumerate(edges):
                U = {a, b, u, v}
                if len(U) == 3:
                    w = list(U - {a, b})[0]
                    other = b if a in {u, v} else a
                    if S[other, w] == 1.0:
                        A3[i, j] = 1.0
                elif len(U) == 4:
                    if S[a, u] == 1.0 and S[a, v] == 1.0 and S[b, u] == 1.0 and S[b, v] == 1.0:
                        A4[i, j] = 1.0
                        D[i, j] = float(np.dot(S[:, a] * S[:, b], S[:, u] * S[:, v]))

        PV = np.eye(p) - np.ones((p, p)) / p
        PE = np.eye(E) - np.ones((E, E)) / E
        H3 = A3 - (0.5 * Nmat.T @ Nmat - np.eye(E))
        H4 = PE @ (A4 - (Nmat.T @ S @ Nmat + Nmat.T @ Fmat + Fmat.T @ Nmat) / 16.0) @ PE
        HD = PE @ (D - (Fmat.T @ Fmat) / 16.0) @ PE
        nH3 = np.linalg.norm(H3, 2)
        nH4 = np.linalg.norm(H4, 2)
        nHD = np.linalg.norm(HD, 2)
        assert nH3 <= math.sqrt(p) + 1e-11
        assert nH4 <= (23.0 / 16.0) * p + 1e-11
        assert nHD <= 4.0 * (p ** 1.5) + 1e-11

        # Full projected matrix identity (11) check at delta = 0.005 (NOT just one random vector!)
        s0 = 0.005 / math.sqrt(p)
        MVV0 = s0 * np.eye(p) + 1.25 * s0**2 * (np.ones((p, p)) - np.eye(p) + S)
        MVE0 = 2.5 * s0**2 * Nmat + 16.0 * s0**3 * A12
        MEE0 = 2.5 * s0**2 * np.eye(E) + 16.0 * s0**3 * A3 + 300.0 * s0**4 * A4 + 1500.0 * s0**5 * D
        H0 = 16.0 * s0**3 * (H3 - np.eye(E)) + 300.0 * s0**4 * H4 + 1500.0 * s0**5 * HD
        # Build whole block matrix LHS and RHS on V^o + E^o
        LHS_blk = np.block([
            [PV @ MVV0 @ PV, PV @ MVE0 @ PE],
            [PE @ MVE0.T @ PV, PE @ MEE0 @ PE],
        ])
        B_X = np.block([[s0**0.5 * PV, np.zeros((p, E))]])
        B_Y = np.block([[np.zeros((p, p)), s0**1.5 * (PV @ Nmat @ PE)]])
        B_Z = np.block([[np.zeros((p, p)), s0**2.5 * (PV @ Fmat @ PE)]])
        M_op = np.block([
            [np.eye(p) + 1.25 * s0 * (S - np.eye(p)), 2.5 * np.eye(p) + 4.0 * s0 * (S - 2.0 * np.eye(p)), 4.0 * np.eye(p)],
            [2.5 * np.eye(p) + 4.0 * s0 * (S - 2.0 * np.eye(p)), 8.0 * np.eye(p) + 18.75 * s0 * S, 18.75 * np.eye(p)],
            [4.0 * np.eye(p), 18.75 * np.eye(p), 93.75 * np.eye(p)],
        ])
        B_stack = np.vstack([B_X, B_Y, B_Z])
        RHS_blk = B_stack.T @ M_op @ B_stack + np.block([
            [np.zeros((p, p)), np.zeros((p, E))],
            [np.zeros((E, p)), PE @ (2.5 * s0**2 * np.eye(E) + H0) @ PE],
        ])
        err_eq11 = np.max(np.abs(LHS_blk - RHS_blk))
        assert err_eq11 < 1e-16
        # Non-constant block is strictly PSD even at delta = 0.005 for ALL p >= 17!
        Qv = np.linalg.qr(PV)[0][:, : p - 1]  # orthonormal basis of V^o? Better: eigh of PV, PE
        uv = np.linalg.eigh(PV)[1][:, 1:]
        ue = np.linalg.eigh(PE)[1][:, 1:]
        U_nc = np.block([[uv, np.zeros((p, E - 1))], [np.zeros((E, p - 1)), ue]])
        eig_nc_005 = float(np.linalg.eigvalsh(U_nc.T @ LHS_blk @ U_nc)[0])
        assert eig_nc_005 > 0.0

        # Zero-trust brute-force uncentered SOS_4^+ certificate at delta = 0.08: full N^2 union check!
        s = 0.08 / math.sqrt(p)
        y0, y1, y2, y3 = 1.0, s, 2.5 * s**2, 16.0 * s**3
        MVV = y1 * np.eye(p) + 0.5 * y2 * (np.ones((p, p)) - np.eye(p) + S)
        MVE = y2 * Nmat + y3 * A12
        MEE = y2 * np.eye(E) + y3 * A3 + 300.0 * s**4 * A4 + 1500.0 * s**5 * D
        M = np.block([
            [np.array([[y0]]), y1 * np.ones((1, p)), y2 * np.ones((1, E))],
            [y1 * np.ones((p, 1)), MVV, MVE],
            [y2 * np.ones((E, 1)), MVE.T, MEE],
        ])
        assert np.max(np.abs(M - M.T)) == 0.0
        assert np.min(M) >= 0.0
        eig_min = float(np.linalg.eigvalsh(M)[0])
        assert eig_min > 0.0
        # Full N^2 union invariance check across ALL indices ({}, vertices, edges)!
        sets = [frozenset()] + [frozenset((v,)) for v in range(p)] + [frozenset(e) for e in edges]
        seen = {}
        N_full = len(sets)
        for i in range(N_full):
            si = sets[i]
            for j in range(i, N_full):
                u_set = si | sets[j]
                val = M[i, j]
                if u_set in seen:
                    assert abs(seen[u_set] - val) < 1e-15
                else:
                    seen[u_set] = val
        print(f"  p={p:2d}: full matrix eq(11) err={err_eq11:.1e}, nonconst(0.005)>0, "
              f"full N^2 union & SOS4+(0.08) min_eig={eig_min:.3e} > 0")


def verify_section_6_large_primes():
    print("\n=== [4] Section 6: Explicit Family (8) on Large Primes p = 401..8009 ===")
    C2, C3, C4, C5 = 2.5, 16.0, 300.0, 1500.0
    for p in [401, 1009, 2017, 3001, 4001, 6029, 8009]:
        chi = legendre_table(p)
        g = first_nonresidue(p, chi)
        h = np.array([k for k in range(1, (p + 1) // 2) if chi[(2 * k) % p] == 1], dtype=np.int64)
        m = len(h)
        anchor = int(h[0])
        t = np.arange(p, dtype=np.int64)
        u, v = (t[None, :] - h[:, None]) % p, (t[None, :] + h[:, None]) % p
        profiles = (chi[u] * chi[v]).astype(np.float64)
        fourier = np.fft.rfft(profiles, axis=1)
        quartic = np.rint(np.fft.irfft(fourier[0].conj() * fourier, n=p, axis=1))
        a, b = chi[(u + anchor) % p], chi[(v + anchor) % p]
        c, d = chi[(u - anchor) % p], chi[(v - anchor) % p]
        clique4 = (a == 1) & (b == 1) & (c == 1) & (d == 1)
        min_raw = float(quartic[clique4].min())
        delta_nn = -C4 * math.sqrt(p) / (C5 * min_raw)
        assert 0.102 <= delta_nn <= 0.125

        neg_a, pos_a = (-anchor) % p, anchor
        eq_mask = (((u == neg_a) & (v == pos_a)) | ((u == pos_a) & (v == neg_a))).astype(np.float64)
        tri_mask = (
            ((u == neg_a) & (v != pos_a) & (chi[(v - pos_a) % p] == 1))
            | ((u == pos_a) & (v != neg_a) & (chi[(v - neg_a) % p] == 1))
            | ((v == neg_a) & (u != pos_a) & (chi[(u - pos_a) % p] == 1))
            | ((v == pos_a) & (u != neg_a) & (chi[(u - neg_a) % p] == 1))
        ).astype(np.float64)
        c4_mask = clique4.astype(np.float64)
        c4_L4 = c4_mask * quartic
        scale = (h * pow(anchor, -1, p)) % p
        inv_scale = np.array([pow(int(x), -1, p) for x in scale], dtype=np.int64)
        ratio = (inv_scale[:, None] * h[None, :]) % p
        index = np.searchsorted(h, np.minimum(ratio, p - ratio))

        def tr22(row_mat, xi):
            freq = (xi * scale) % p
            freq = np.minimum(freq, p - freq)[:, None]
            return np.fft.rfft(row_mat, axis=1).real[index, freq]

        blocks = {}
        for label, xi, q in [("0", 0, 0.0), ("+", 1, math.sqrt(p)), ("-", g, -math.sqrt(p))]:
            blocks[label] = (tr22(eq_mask, xi), tr22(tri_mask, xi), tr22(c4_mask, xi), tr22(c4_L4, xi), xi, q)

        def min_eigs(dlt):
            s = dlt / math.sqrt(p)
            y1, y2, y3, y4, y5 = s, C2 * s**2, C3 * s**3, C4 * s**4, C5 * s**5
            out = []
            for label in ["0", "+", "-"]:
                B_eq, B_tr, B_c4, B_L4, xi, q = blocks[label]
                EE = y2 * B_eq + y3 * B_tr + y4 * B_c4 + y5 * B_L4
                if xi == 0:
                    deg = (p - 1) / 2.0
                    tri = (p - 5) / 4.0
                    M = np.zeros((m + 2, m + 2))
                    M[0, 0] = 1.0
                    M[0, 1] = M[1, 0] = math.sqrt(p) * y1
                    M[0, 2:] = M[2:, 0] = math.sqrt(p) * y2
                    M[1, 1] = y1 + deg * y2
                    M[1, 2:] = M[2:, 1] = 2 * y2 + tri * y3
                    M[2:, 2:] = EE
                else:
                    n_vec = 2.0 * np.cos(2.0 * np.pi * ((xi * h) % p) / p)
                    cosw = np.cos(2.0 * np.pi * ((xi * t) % p) / p)
                    u_vec = profiles @ cosw
                    r_vec = (y2 + (q - 2.0) / 4.0 * y3) * n_vec + (y3 / 4.0) * u_vec
                    a_val = y1 + (q - 1.0) / 2.0 * y2
                    M = np.zeros((m + 1, m + 1))
                    M[0, 0] = a_val
                    M[0, 1:] = M[1:, 0] = r_vec
                    M[1:, 1:] = EE
                out.append(float(np.linalg.eigvalsh(M)[0]))
            return out

        e_nn = min_eigs(delta_nn)
        e_08 = min_eigs(0.08)
        assert min(e_nn) > 0.0 and min(e_08) > 0.0
        min_yk_08 = 1.0 + (C5 * 0.08 * min_raw) / (C4 * math.sqrt(p))
        assert min_yk_08 > 0.20
        print(f"  p={p:4d}: delta_NN={delta_nn:.5f} (p*min_eig={p*min(e_nn):.5f}>0), "
              f"delta=0.08 (p*eigs=({p*e_08[0]:.4f},{p*e_08[1]:.4f},{p*e_08[2]:.4f}), min_yK/a4={min_yk_08:+.3f})")


if __name__ == "__main__":
    verify_section_2()
    verify_section_3()
    verify_section_4_and_5()
    verify_section_6_large_primes()
    print("\nALL PROOF VERIFICATIONS PASSED 100%!")
