"""
Standalone finite-instance numerical verification script for:
  "Physical-Space Gram Completion for Degree-4 Sum-of-Squares:
   Unified Deterministic Criteria and Log-Free Lower Bounds for
   Graphs, Hypergraphs, and Heavy-Tailed Tensors"

Scope (finite-instance floating-point checks; all asymptotic theorems are proved analytically):
  0. Universal rational Hankel matrices (c2, c3, c4, c5) = (2, 5, 20, 150) leading minors.
  1. Theorem 1: Entrywise graph global identity at p in {0.20, 0.50, 0.80} (including rank-1
                slot rho*J_E), computing Lambda_4(K) on the LHS independently by direct
                external-vertex summation (not shared with F^T F on the RHS), plus ||Q(S)|| <= 2||S||.
  2. Theorem 2: Entrywise 3-uniform hypergraph global identity at p in {0.25, 0.50, 0.75},
                computing Phi_4(K) on the LHS independently by direct external-vertex summation
                (not shared with G_T on the RHS), plus ||Q_T|| <= 2 max_a ||T_a||.
  3. Theorems 3 & 6: Boolean distinctness-masked tensor Schur complement and full-matrix
                positivity (lambda_min >= 0.5 - 1e-12) on raw Rademacher signs and a clipped
                Student-t(df=2.5) sample (which has finite q=2.4 moment and infinite 2.5th moment).
  4. Lemma 3.1 (Even-Trace Comparison): Exact enumeration over all sign assignments on a tiny
                instance (m=1, 2, 3) plus empirical 300-trial Monte Carlo on d=5 classes.
  5. Theorem 7: Exact Gram trace-pairing identities (coefficients 6 for graphs, 2 for 3-hypergraphs).
"""

import math
import itertools
import numpy as np


def check_hankel_constants():
    print("============================================================")
    print("CHECK 0: Universal Rational Hankel Matrices (c2,c3,c4,c5) = (2,5,20,150)")
    print("============================================================")
    c2, c3, c4, c5 = 2.0, 5.0, 20.0, 150.0
    M_const = np.array([[1.0, 1.0, c2], [1.0, c2, c3], [c2, c3, c4]])
    M_rat = np.array([[1.0, c2, c3], [c2, c3, c4], [c3, c4, c5]])
    mc_minors = [float(np.linalg.det(M_const[:k, :k])) for k in (1, 2, 3)]
    mr_minors = [float(np.linalg.det(M_rat[:k, :k])) for k in (1, 2, 3)]
    print(f"  M_const leading minors: {[round(x, 6) for x in mc_minors]} (expected [1, 1, 7])")
    print(f"  M_rat   leading minors: {[round(x, 6) for x in mr_minors]} (expected [1, 1, 25])")
    assert all(abs(a - b) < 1e-12 for a, b in zip(mc_minors, [1.0, 1.0, 7.0]))
    assert all(abs(a - b) < 1e-12 for a, b in zip(mr_minors, [1.0, 1.0, 25.0]))
    print(f"  lambda_min(M_const) = {np.linalg.eigvalsh(M_const)[0]:.6f} > 0")
    print(f"  lambda_min(M_rat)   = {np.linalg.eigvalsh(M_rat)[0]:.6f} > 0")


def check_theorem_1_graph():
    print("\n============================================================")
    print("CHECK 1: Theorem 1 — Independent LHS vs RHS Graph Identity (Zero Regularity)")
    print("============================================================")
    rng = np.random.default_rng(1001)
    c2, c3, c4, c5 = 2.0, 5.0, 20.0, 150.0
    M_const = np.array([[1.0, 1.0, c2], [1.0, c2, c3], [c2, c3, c4]])
    M_rat = np.array([[1.0, c2, c3], [c2, c3, c4], [c3, c4, c5]])

    for p in [0.20, 0.50, 0.80]:
        alpha = math.sqrt((1.0 - p) / p)
        n = 36
        U = (rng.random((n, n)) < p).astype(float)
        A = np.triu(U, 1)
        A = A + A.T
        S = (A - p) / math.sqrt(p * (1.0 - p))
        np.fill_diagonal(S, 0.0)
        edges = [(a, b) for a in range(n) for b in range(a + 1, n) if A[a, b] == 1.0]
        E = len(edges)
        ea = np.array([e[0] for e in edges])
        eb = np.array([e[1] for e in edges])
        Nmat = np.zeros((n, E))
        Fmat = np.zeros((n, E))
        for idx, (a, b) in enumerate(edges):
            Nmat[a, idx] = 1.0
            Nmat[b, idx] = 1.0
            Fmat[:, idx] = S[:, a] * S[:, b]

        # Build LHS moment matrix M_full directly from graph cliques & direct Lambda_4 vertex sums!
        s = 0.005 / math.sqrt(n)
        y1 = s
        y2 = c2 * s**2 / p
        y3 = c3 * s**3 / (p**3)
        y4_base = c4 * s**4 / (p**6)
        y5_coeff = c5 * s**5 * (alpha**4) / (p**6)

        A12 = np.zeros((n, E))
        for v in range(n):
            for idx, (a, b) in enumerate(edges):
                if v != a and v != b and A[v, a] == 1.0 and A[v, b] == 1.0:
                    A12[v, idx] = 1.0
        disj = (
            (ea[:, None] != ea[None, :])
            & (ea[:, None] != eb[None, :])
            & (eb[:, None] != ea[None, :])
            & (eb[:, None] != eb[None, :])
        )
        Aa_u = A[ea[:, None], ea[None, :]]
        Aa_v = A[ea[:, None], eb[None, :]]
        Ab_u = A[eb[:, None], ea[None, :]]
        Ab_v = A[eb[:, None], eb[None, :]]
        A4 = (disj & (Aa_u == 1) & (Aa_v == 1) & (Ab_u == 1) & (Ab_v == 1)).astype(float)

        # Compute D_raw_lhs directly via explicit sum_{w not in K} S_{wa}S_{wb}S_{wu}S_{wv} (independent of F^T F!)
        D_raw_lhs = np.zeros((E, E))
        ci, cj = np.where(A4 == 1.0)
        for i, j in zip(ci, cj):
            if i <= j:
                a, b = edges[i]
                u, v = edges[j]
                val = 0.0
                for w in range(n):
                    if w != a and w != b and w != u and w != v:
                        val += S[w, a] * S[w, b] * S[w, u] * S[w, v]
                D_raw_lhs[i, j] = D_raw_lhs[j, i] = val

        ov = (Nmat.T @ Nmat == 1.0)
        A3 = np.zeros((E, E))
        QS = np.zeros((E, E))
        oi, oj = np.where(ov)
        for i, j in zip(oi, oj):
            rem = list({edges[i][0], edges[i][1]} ^ {edges[j][0], edges[j][1]})
            QS[i, j] = S[rem[0], rem[1]]
            if A[rem[0], rem[1]] == 1.0:
                A3[i, j] = 1.0

        nS = np.linalg.norm(S, 2)
        nQS = np.linalg.norm(QS, 2)
        assert nQS <= 2.0 * nS + 1e-10

        MVV = y1 * np.eye(n) + y2 * A
        MVE = y2 * Nmat + y3 * A12
        MEE = y2 * np.eye(E) + y3 * A3 + y4_base * A4 + y5_coeff * D_raw_lhs
        M_full = np.block([
            [np.array([[1.0]]), y1 * np.ones((1, n)), y2 * np.ones((1, E))],
            [y1 * np.ones((n, 1)), MVV, MVE],
            [y2 * np.ones((E, 1)), MVE.T, MEE],
        ])

        # Build RHS independently from F^T F and product L = prod(1 + alpha S_ij)!
        G_F = Fmat.T @ Fmat
        Sa_u = S[ea[:, None], ea[None, :]]
        Sa_v = S[ea[:, None], eb[None, :]]
        Sb_u = S[eb[:, None], ea[None, :]]
        Sb_v = S[eb[:, None], eb[None, :]]
        PL = disj * (1 + alpha * Sa_u) * (1 + alpha * Sa_v) * (1 + alpha * Sb_u) * (1 + alpha * Sb_v)
        H4 = PL - np.ones((E, E)) - alpha * (Nmat.T @ S @ Nmat) - (alpha**2) * (Nmat.T @ Fmat + Fmat.T @ Nmat)
        HD = (PL * G_F) - G_F

        U_const = np.zeros((3, 1 + n + E))
        U_const[0, 0] = 1.0
        U_const[1, 1:1+n] = s
        U_const[2, 1+n:] = (s**2) / p

        B1 = np.block([[np.zeros((n, 1)), (s**0.5) * np.eye(n), np.zeros((n, E))]])
        B2 = np.block([[np.zeros((n, 1)), np.zeros((n, n)), (s**1.5 / p) * Nmat]])
        B3 = np.block([[np.zeros((n, 1)), np.zeros((n, n)), (s**2.5 * alpha**2 / p) * Fmat]])
        B_stack = np.vstack([B1, B2, B3])

        D11 = c2 * (alpha * S - np.eye(n))
        D12 = c3 * (alpha * S - (1.0 / p) * np.eye(n))
        D22 = c4 * alpha * S
        Z_n = np.zeros((n, n))
        Delta = np.block([
            [D11, D12, Z_n],
            [D12, D22, Z_n],
            [Z_n, Z_n, Z_n],
        ])
        M_op = np.kron(M_rat, np.eye(n)) + s * Delta
        D_E = (
            y2 * np.eye(E)
            + (c3 * s**3 / (p**2)) * (alpha * QS - 2.0 * np.eye(E))
            + (c4 * s**4 / (p**2)) * H4
            + (c5 * s**5 * alpha**4 / (p**2)) * HD
        )
        RHS = U_const.T @ M_const @ U_const + B_stack.T @ M_op @ B_stack
        RHS[1+n:, 1+n:] += D_E
        err_id = float(np.max(np.abs(M_full - RHS)))

        # Rank-1 absorption slot check: D_raw = p^4 G_F + rho J_E + H_D^0
        rho = 0.07
        M_const_rho = M_const.copy()
        M_const_rho[2, 2] += (c5 * s * alpha**4 / (p**4)) * rho
        H_D0 = (p**4) * (PL * G_F) - (p**4) * G_F - rho * np.ones((E, E))
        D_E_rho = (
            y2 * np.eye(E)
            + (c3 * s**3 / (p**2)) * (alpha * QS - 2.0 * np.eye(E))
            + (c4 * s**4 / (p**2)) * H4
            + (c5 * s**5 * alpha**4 / (p**6)) * H_D0
        )
        RHS_rho = U_const.T @ M_const_rho @ U_const + B_stack.T @ M_op @ B_stack
        RHS_rho[1+n:, 1+n:] += D_E_rho
        err_rho = float(np.max(np.abs(M_full - RHS_rho)))

        eig0 = float(np.linalg.eigvalsh(M_full)[0])
        assert err_id < 1e-15 and err_rho < 1e-15 and eig0 > 0
        print(f"  p={p:.2f} (n={n}, E={E:3d}): ID_err={err_id:.2e}, rho_slot_err={err_rho:.2e} | "
              f"||Q(S)||/(2||S||)={nQS/(2*nS):.3f} (checked ||Q(S)|| <= 2||S|| + 1e-10) | M_full min_eig={eig0:+.2e} > 0")


def check_theorem_2_hypergraph():
    print("\n============================================================")
    print("CHECK 2: Theorem 2 — Independent LHS vs RHS 3-Uniform Hypergraph Identity")
    print("============================================================")
    rng = np.random.default_rng(2002)
    c2, c3, c4, c5 = 2.0, 5.0, 20.0, 150.0
    M_const = np.array([[1.0, 1.0, c2], [1.0, c2, c3], [c2, c3, c4]])
    M_rat = np.array([[1.0, c2, c3], [c2, c3, c4], [c3, c4, c5]])

    for p in [0.25, 0.50, 0.75]:
        alpha = math.sqrt((1.0 - p) / p)
        n = 20
        H = np.zeros((n, n, n))
        for a in range(n):
            for b in range(a + 1, n):
                for c in range(b + 1, n):
                    val = 1.0 if rng.random() < p else 0.0
                    H[a, b, c] = H[a, c, b] = H[b, a, c] = H[b, c, a] = H[c, a, b] = H[c, b, a] = val
        T = np.zeros((n, n, n))
        for a in range(n):
            for b in range(a + 1, n):
                for c in range(b + 1, n):
                    val = (H[a, b, c] - p) / math.sqrt(p * (1.0 - p))
                    T[a, b, c] = T[a, c, b] = T[b, a, c] = T[b, c, a] = T[c, a, b] = T[c, b, a] = val

        pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
        E = len(pairs)
        pa = np.array([q[0] for q in pairs])
        pb = np.array([q[1] for q in pairs])
        Nmat = np.zeros((n, E))
        Tmat = np.zeros((n, E))
        pair_idx = np.full((n, n), -1, dtype=int)
        for idx, (a, b) in enumerate(pairs):
            Nmat[a, idx] = 1.0
            Nmat[b, idx] = 1.0
            Tmat[:, idx] = T[:, a, b]
            pair_idx[a, b] = pair_idx[b, a] = idx

        A12 = np.zeros((n, E))
        for v in range(n):
            for idx, (a, b) in enumerate(pairs):
                if v != a and v != b and H[v, a, b] == 1.0:
                    A12[v, idx] = 1.0
        disj = (
            (pa[:, None] != pa[None, :])
            & (pa[:, None] != pb[None, :])
            & (pb[:, None] != pa[None, :])
            & (pb[:, None] != pb[None, :])
        )
        H_abu = H[pa[:, None], pb[:, None], pa[None, :]]
        H_abv = H[pa[:, None], pb[:, None], pb[None, :]]
        H_auv = H[pa[:, None], pa[None, :], pb[None, :]]
        H_buv = H[pb[:, None], pa[None, :], pb[None, :]]
        A4 = (disj & (H_abu == 1) & (H_abv == 1) & (H_auv == 1) & (H_buv == 1)).astype(float)

        # Compute D_phi_lhs directly via explicit external-vertex sum (independent of G_T on RHS!)
        D_phi_lhs = np.zeros((E, E))
        ci, cj = np.where(A4 == 1.0)
        for i, j in zip(ci, cj):
            if i <= j:
                a, b = pairs[i]
                u, v = pairs[j]
                val = 0.0
                for w in range(n):
                    if w != a and w != b and w != u and w != v:
                        val += T[w, a, b] * T[w, u, v] + T[w, a, u] * T[w, b, v] + T[w, a, v] * T[w, b, u]
                D_phi_lhs[i, j] = D_phi_lhs[j, i] = val

        ov = (Nmat.T @ Nmat == 1.0)
        A3 = np.zeros((E, E))
        QT = np.zeros((E, E))
        oi, oj = np.where(ov)
        for i, j in zip(oi, oj):
            pts = list({pairs[i][0], pairs[i][1], pairs[j][0], pairs[j][1]})
            QT[i, j] = T[pts[0], pts[1], pts[2]]
            if H[pts[0], pts[1], pts[2]] == 1.0:
                A3[i, j] = 1.0

        max_Ta = max(np.linalg.norm(T[a], 2) for a in range(n))
        nQT = np.linalg.norm(QT, 2)
        assert nQT <= 2.0 * max_Ta + 1e-10

        s = 0.01 / math.sqrt(n)
        y1 = s
        y2 = c2 * s**2
        y3 = c3 * s**3 / p
        y4_base = c4 * s**4 / (p**4)
        y5_coeff = c5 * s**5 * (alpha**2) / (p**4)

        MVV = y1 * np.eye(n) + y2 * (np.ones((n, n)) - np.eye(n))
        MVE = y2 * Nmat + y3 * A12
        MEE = y2 * np.eye(E) + y3 * A3 + y4_base * A4 + y5_coeff * D_phi_lhs
        M_full = np.block([
            [np.array([[1.0]]), y1 * np.ones((1, n)), y2 * np.ones((1, E))],
            [y1 * np.ones((n, 1)), MVV, MVE],
            [y2 * np.ones((E, 1)), MVE.T, MEE],
        ])

        # Build RHS independently from G_T = Tmat^T Tmat and L = prod(1 + alpha T_e)!
        G_T = Tmat.T @ Tmat
        p_au = pair_idx[pa[:, None], pa[None, :]]
        p_bv = pair_idx[pb[:, None], pb[None, :]]
        p_av = pair_idx[pa[:, None], pb[None, :]]
        p_bu = pair_idx[pb[:, None], pa[None, :]]
        Phi4_rhs = np.zeros((E, E))
        di, dj = np.where(disj)
        Phi4_rhs[di, dj] = G_T[di, dj] + G_T[p_au[di, dj], p_bv[di, dj]] + G_T[p_av[di, dj], p_bu[di, dj]]

        T_abu = T[pa[:, None], pb[:, None], pa[None, :]]
        T_abv = T[pa[:, None], pb[:, None], pb[None, :]]
        T_auv = T[pa[:, None], pa[None, :], pb[None, :]]
        T_buv = T[pb[:, None], pa[None, :], pb[None, :]]
        PL = disj * (1 + alpha * T_abu) * (1 + alpha * T_abv) * (1 + alpha * T_auv) * (1 + alpha * T_buv)
        H4 = PL - np.ones((E, E)) - alpha * (Nmat.T @ Tmat + Tmat.T @ Nmat)
        HD = (PL * Phi4_rhs) - G_T

        U_const = np.zeros((3, 1 + n + E))
        U_const[0, 0] = 1.0
        U_const[1, 1:1+n] = s
        U_const[2, 1+n:] = s**2

        B1 = np.block([[np.zeros((n, 1)), (s**0.5) * np.eye(n), np.zeros((n, E))]])
        B2 = np.block([[np.zeros((n, 1)), np.zeros((n, n)), (s**1.5) * Nmat]])
        B3 = np.block([[np.zeros((n, 1)), np.zeros((n, n)), (s**2.5 * alpha) * Tmat]])
        B_stack = np.vstack([B1, B2, B3])

        Z_n = np.zeros((n, n))
        Delta = np.block([
            [-c2 * np.eye(n), -c3 * np.eye(n), Z_n],
            [-c3 * np.eye(n), Z_n, Z_n],
            [Z_n, Z_n, Z_n],
        ])
        M_op = np.kron(M_rat, np.eye(n)) + s * Delta
        D_E = (
            y2 * np.eye(E)
            + c3 * s**3 * (alpha * QT - 2.0 * np.eye(E))
            + c4 * s**4 * H4
            + c5 * s**5 * (alpha**2) * HD
        )
        RHS = U_const.T @ M_const @ U_const + B_stack.T @ M_op @ B_stack
        RHS[1+n:, 1+n:] += D_E
        err_id = float(np.max(np.abs(M_full - RHS)))
        eig0 = float(np.linalg.eigvalsh(M_full)[0])
        assert err_id < 1e-15 and eig0 > 0
        print(f"  p={p:.2f} (n={n}, E={E:3d}): ID_err={err_id:.2e} | "
              f"||Q_T||/(2 max||T_a||)={nQT/(2*max_Ta):.3f} (checked ||Q_T|| <= 2 max||T_a|| + 1e-10) | M_full min_eig={eig0:+.2e} > 0")


def check_theorem_3_and_6_tensor():
    print("\n============================================================")
    print("CHECK 3: Theorems 3 & 6 — Raw Signs & Clipped Student-t(df=2.5, q=2.4) Witness")
    print("============================================================")
    rng = np.random.default_rng(3003)
    # Student-t(df=2.5) has finite absolute moments for q < 2.5 (e.g. q=2.4) and infinite 2.5th/3rd/4th moments.
    # Normalized to unit variance: Var(t_2.5) = 2.5 / 0.5 = 5.0 -> divide by sqrt(5).
    for mode in ["Rademacher_raw", "StudentT_df2.5_q2.4_clip"]:
        for n in [20, 30]:
            T = np.zeros((n, n, n))
            for a in range(n):
                for b in range(a + 1, n):
                    for c in range(b + 1, n):
                        if mode == "Rademacher_raw":
                            val = 1.0 if rng.random() < 0.5 else -1.0
                        else:
                            val = rng.standard_t(2.5) / math.sqrt(5.0)
                        T[a, b, c] = T[a, c, b] = T[b, a, c] = T[b, c, a] = T[c, a, b] = T[c, b, a] = val
            if mode == "StudentT_df2.5_q2.4_clip":
                # Symmetric distribution => E[clip_L(T)] = 0; L = 3.0 instance test
                Y = np.clip(T, -3.0, 3.0)
            else:
                Y = T
            pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
            E = len(pairs)
            pa = np.array([q[0] for q in pairs])
            pb = np.array([q[1] for q in pairs])
            Ymat = np.zeros((n, E))
            pair_idx = np.full((n, n), -1, dtype=int)
            for idx, (a, b) in enumerate(pairs):
                Ymat[:, idx] = Y[:, a, b]
                pair_idx[a, b] = pair_idx[b, a] = idx
            G = Ymat.T @ Ymat
            disj = (
                (pa[:, None] != pa[None, :])
                & (pa[:, None] != pb[None, :])
                & (pb[:, None] != pa[None, :])
                & (pb[:, None] != pb[None, :])
            )
            p_au = pair_idx[pa[:, None], pa[None, :]]
            p_bv = pair_idx[pb[:, None], pb[None, :]]
            p_av = pair_idx[pa[:, None], pb[None, :]]
            p_bu = pair_idx[pb[:, None], pa[None, :]]
            Phi_circ = np.zeros((E, E))
            di, dj = np.where(disj)
            Phi_circ[di, dj] = G[di, dj] + G[p_au[di, dj], p_bv[di, dj]] + G[p_av[di, dj], p_bu[di, dj]]
            H = Phi_circ - G
            K = float(np.linalg.norm(H, 2)) / (n**1.5)
            tau = 1.0 / (2.0 * math.sqrt(max(K, 1e-9)) * (n**0.75))

            assert np.all(np.diag(Phi_circ) == 0.0)
            M_VE = tau * Ymat
            M_EE = np.eye(E) + (2.0 * tau**2) * Phi_circ
            schur = M_EE - M_VE.T @ M_VE
            schur_formula = np.eye(E) + (tau**2) * G + (2.0 * tau**2) * H
            schur_err = float(np.max(np.abs(schur - schur_formula)))
            assert schur_err < 1e-14
            M_full = np.block([
                [np.array([[1.0]]), np.zeros((1, n)), np.zeros((1, E))],
                [np.zeros((n, 1)), np.eye(n), M_VE],
                [np.zeros((E, 1)), M_VE.T, M_EE],
            ])
            eig0 = float(np.linalg.eigvalsh(M_full)[0])
            # Exact theoretical bound: M_full >= (1/2) I (Schur complement of M - (1/2)I is I/2 + 2 tau^2 H >= 0)
            assert eig0 >= 0.5 - 1e-12
            obj_cube = tau * float(np.sum(T * Y))
            obj_sphere = obj_cube / (n**1.5)
            print(f"  {mode:26s} (n={n:2d}): schur_err={schur_err:.1e}, K={K:.2f} | "
                  f"min_eig={eig0:.6f} (>= 0.5 - 1e-12) | cube/n^2.25={obj_cube/n**2.25:.3f}, sphere/n^0.75={obj_sphere/n**0.75:.3f}")


def check_lemma_3_1_even_trace():
    print("\n============================================================")
    print("CHECK 4: Lemma 3.1 — Exact Enumeration (Tiny) + Empirical Monte Carlo (d=5)")
    print("============================================================")
    # Part A: EXACT enumeration over all 2^12 = 4096 Rademacher sign assignments for K_{2,2}
    # on |A|=2, |B|=1, |U|=2, |V|=2: SAU (2x2), SAV (2x2), SBU (1x2), SBV (1x2) => 12 independent signs.
    exact_K = np.zeros(3)
    exact_K0 = np.zeros(3)
    count = 0
    for bits in itertools.product([-1.0, 1.0], repeat=12):
        SAU = np.array(bits[0:4]).reshape(2, 2)
        SAV = np.array(bits[4:8]).reshape(2, 2)
        SBU = np.array(bits[8:10]).reshape(1, 2)
        SBV = np.array(bits[10:12]).reshape(1, 2)
        K = np.einsum("au,av,bu,bv->abuv", SAU, SAV, SBU, SBV).reshape(2, 4)
        K0 = np.kron(SAU, SBV)
        G = K @ K.T
        G0 = K0 @ K0.T
        P, P0 = G, G0
        for idx in range(3):
            exact_K[idx] += np.trace(P)
            exact_K0[idx] += np.trace(P0)
            P = P @ G
            P0 = P0 @ G0
        count += 1
    exact_K /= count
    exact_K0 /= count
    for idx, m in enumerate([1, 2, 3]):
        assert exact_K[idx] <= exact_K0[idx] + 1e-12
        print(f"  [EXACT 2^12 enum, m={m}] E tr((K K^T)^m)={exact_K[idx]:.2f} <= "
              f"E tr((K0 K0^T)^m)={exact_K0[idx]:.2f} (ratio={exact_K[idx]/exact_K0[idx]:.4f})")

    # Part B: Empirical Monte Carlo (300 trials, d=5, acceptance tolerance 1.05)
    rng = np.random.default_rng(4004)
    d = 5
    trials = 300
    t_K22 = np.zeros(3)
    t_K0_22 = np.zeros(3)
    t_HD = np.zeros(3)
    t_K0_HD = np.zeros(3)
    for _ in range(trials):
        SAU = rng.choice([-1.0, 1.0], (d, d))
        SAV = rng.choice([-1.0, 1.0], (d, d))
        SBU = rng.choice([-1.0, 1.0], (d, d))
        SBV = rng.choice([-1.0, 1.0], (d, d))
        SWA = rng.choice([-1.0, 1.0], (d, d))
        SWB = rng.choice([-1.0, 1.0], (d, d))
        SWU = rng.choice([-1.0, 1.0], (d, d))
        SWV = rng.choice([-1.0, 1.0], (d, d))
        K22 = np.einsum("au,av,bu,bv->abuv", SAU, SAV, SBU, SBV).reshape(d*d, d*d)
        K0_22 = np.kron(SAU, SBV)
        Lam = np.einsum("wa,wb,wu,wv->abuv", SWA, SWB, SWU, SWV).reshape(d*d, d*d)
        HD_4 = K22 * Lam
        K0_HD = np.kron(SAU, SWB.T @ SWV)
        G1, G2 = K22 @ K22.T, K0_22 @ K0_22.T
        G3, G4 = HD_4 @ HD_4.T, K0_HD @ K0_HD.T
        P1, P2, P3, P4 = G1, G2, G3, G4
        for idx in range(3):
            t_K22[idx] += np.trace(P1)
            t_K0_22[idx] += np.trace(P2)
            t_HD[idx] += np.trace(P3)
            t_K0_HD[idx] += np.trace(P4)
            P1 = P1 @ G1
            P2 = P2 @ G2
            P3 = P3 @ G3
            P4 = P4 @ G4
    t_K22 /= trials
    t_K0_22 /= trials
    t_HD /= trials
    t_K0_HD /= trials
    for idx, m in enumerate([1, 2, 3]):
        r22 = t_K22[idx] / t_K0_22[idx]
        rhd = t_HD[idx] / t_K0_HD[idx]
        assert r22 <= 1.05 and rhd <= 1.05
        print(f"  [Empirical MC 300 trials, d=5, m={m}] K_{{2,2}} ratio={r22:.4f}, H_D(4e) ratio={rhd:.4f} (tol <= 1.05)")


def check_theorem_7_clipping_obstruction():
    print("\n============================================================")
    print("CHECK 5: Theorem 7 — Exact Clipping Gram Trace-Pairing Identities")
    print("============================================================")
    rng = np.random.default_rng(5005)
    # 1. Graph: -<E_clip, G_F> == 6 * sum_{K 4-clique} |Lambda_4(K)| (|Lambda_4(K)| - M sqrt(n))_+
    n = 30
    M = 1.5
    thr = M * math.sqrt(n)
    U = rng.choice([-1.0, 1.0], (n, n))
    S = np.triu(U, 1)
    S = S + S.T
    edges = [(a, b) for a in range(n) for b in range(a + 1, n) if S[a, b] == 1.0]
    E = len(edges)
    F = np.zeros((n, E))
    ea = np.array([e[0] for e in edges])
    eb = np.array([e[1] for e in edges])
    for idx, (a, b) in enumerate(edges):
        F[:, idx] = S[:, a] * S[:, b]
    G_F = F.T @ F
    disj = (ea[:, None]!=ea[None, :])&(ea[:, None]!=eb[None, :])&(eb[:, None]!=ea[None, :])&(eb[:, None]!=eb[None, :])
    A4 = (disj & (S[ea[:,None],ea[None,:]]==1) & (S[ea[:,None],eb[None,:]]==1)
          & (S[eb[:,None],ea[None,:]]==1) & (S[eb[:,None],eb[None,:]]==1)).astype(float)
    E_clip_g = A4 * (np.clip(G_F, -thr, thr) - G_F)
    lhs_g = -float(np.sum(E_clip_g * G_F))
    rhs_g = 0.0
    for a in range(n):
        for b in range(a + 1, n):
            if S[a, b] != 1.0:
                continue
            for c in range(b + 1, n):
                if S[a, c] != 1.0 or S[b, c] != 1.0:
                    continue
                for d in range(c + 1, n):
                    if S[a, d] == 1.0 and S[b, d] == 1.0 and S[c, d] == 1.0:
                        lam = float(np.sum(S[:, a] * S[:, b] * S[:, c] * S[:, d]))
                        rhs_g += 6.0 * abs(lam) * max(0.0, abs(lam) - thr)
    err_g = abs(lhs_g - rhs_g) / max(1.0, abs(rhs_g))
    assert err_g < 1e-12
    lb_g = (lhs_g / np.trace(G_F)) / (n**2)
    print(f"  Graph (n={n}, M={M}):     -<E_clip, G_F>={lhs_g:.2f}, 6*sum_K={rhs_g:.2f}, rel_err={err_g:.2e}, "
          f"trace lower bound -lmin(E_clip)/n^2 >= {math.floor(lb_g * 1e5) / 1e5:.5f} (quotient ~ {lb_g:.6f})")

    # 2. 3-Hypergraph: -<E_clip, G_T> == 2 * sum_{K 4-clique} |Phi_4(K)| (|Phi_4(K)| - M sqrt(n))_+
    n = 20
    thr = M * math.sqrt(n)
    T = np.zeros((n, n, n))
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(b + 1, n):
                val = 1.0 if rng.random() < 0.5 else -1.0
                T[a, b, c] = T[a, c, b] = T[b, a, c] = T[b, c, a] = T[c, a, b] = T[c, b, a] = val
    pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
    E = len(pairs)
    pa = np.array([q[0] for q in pairs])
    pb = np.array([q[1] for q in pairs])
    Tmat = np.zeros((n, E))
    pair_idx = np.full((n, n), -1, dtype=int)
    for idx, (a, b) in enumerate(pairs):
        Tmat[:, idx] = T[:, a, b]
        pair_idx[a, b] = pair_idx[b, a] = idx
    G_T = Tmat.T @ Tmat
    disj = (pa[:, None]!=pa[None, :])&(pa[:, None]!=pb[None, :])&(pb[:, None]!=pa[None, :])&(pb[:, None]!=pb[None, :])
    A4 = (disj & (T[pa[:,None],pb[:,None],pa[None,:]]==1) & (T[pa[:,None],pb[:,None],pb[None,:]]==1)
          & (T[pa[:,None],pa[None,:],pb[None,:]]==1) & (T[pb[:,None],pa[None,:],pb[None,:]]==1)).astype(float)
    p_au = pair_idx[pa[:, None], pa[None, :]]
    p_bv = pair_idx[pb[:, None], pb[None, :]]
    p_av = pair_idx[pa[:, None], pb[None, :]]
    p_bu = pair_idx[pb[:, None], pa[None, :]]
    Phi4 = np.zeros((E, E))
    di, dj = np.where(disj)
    Phi4[di, dj] = G_T[di, dj] + G_T[p_au[di, dj], p_bv[di, dj]] + G_T[p_av[di, dj], p_bu[di, dj]]
    E_clip_h = A4 * (np.clip(Phi4, -thr, thr) - Phi4)
    lhs_h = -float(np.sum(E_clip_h * G_T))
    rhs_h = 0.0
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(b + 1, n):
                if T[a, b, c] != 1.0:
                    continue
                for d in range(c + 1, n):
                    if T[a, b, d] == 1.0 and T[a, c, d] == 1.0 and T[b, c, d] == 1.0:
                        phi = float(np.sum(
                            T[:, a, b] * T[:, c, d] + T[:, a, c] * T[:, b, d] + T[:, a, d] * T[:, b, c]
                        ))
                        rhs_h += 2.0 * abs(phi) * max(0.0, abs(phi) - thr)
    err_h = abs(lhs_h - rhs_h) / max(1.0, abs(rhs_h))
    assert err_h < 1e-12
    lb_h = (lhs_h / np.trace(G_T)) / (n**2)
    print(f"  3-Hyp (n={n}, M={M}):     -<E_clip, G_T>={lhs_h:.2f}, 2*sum_K={rhs_h:.2f}, rel_err={err_h:.2e}, "
          f"trace lower bound -lmin(E_clip)/n^2 >= {math.floor(lb_h * 1e5) / 1e5:.5f} (quotient ~ {lb_h:.6f})")


if __name__ == "__main__":
    check_hankel_constants()
    check_theorem_1_graph()
    check_theorem_2_hypergraph()
    check_theorem_3_and_6_tensor()
    check_lemma_3_1_even_trace()
    check_theorem_7_clipping_obstruction()
    print("\nALL FINITE-INSTANCE CHECKS PASSED 100%!")
