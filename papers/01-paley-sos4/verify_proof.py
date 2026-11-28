"""
Verification of the current manuscript and regression checks for its original certificate.

The historical section numbers below refer to revision f9d2660.
Regression checks (active even under `python -O`):
1. Section 2 (Theorem 1): PG(2,p) split binary quadratic form embedding,
   P^2 = pI + J, 2 A^2 = (p-2)I + J - O_1 + K_unord, full incidence eigenspace
   K_unord M_inc^T (I - J/(p+1)) = M_inc^T (I - J/(p+1)), ||K_unord|| <= p,
   ||T^{4,4,1}|| <= p, and sharp eigenvector T^{4,4,1} v = (p - 2y^2) v.
2. Section 3 (Proposition 3.2): literal projective quartic sum L^# = W^T W
   with randomly rescaled homogeneous lifts (no circularity with L(r)),
   K_3e_hat reference row chi(v) L(v/u), exact conference-matrix identities
   K_3e_hat E_1 = 2(E_2 C - E_1) and K_3e_hat E_2 = T_p(E_1 C - E_2), explicit
   2x2 G, M, anti-diagonal G M and ||G^{-1/2}(GM)G^{-1/2}||_2 <= (sqrt(p)+1) max(2,|Tp|) < 4p^{3/2},
   global operator norms <= 4 p^{3/2} for K_match, K_3e_hat, K_{K22}^rem,
   projective constant-mode annihilation K_{K22}^rem 1 = 0, AND signed projective
   rank-1 extraction rho = (row_sum(K_K22_hat))/(16 p(p+1)) matching
   iota^* K_{K22} iota = 16 rho J_E + rem on ALL of C^E (p=5,13,17,29).
3. Sections 4 & 5 (Proposition 4.1 & Theorem 2): exact rational checks of every
   inequality for delta = 1/25 uniformly for all primes p >= 5 (C(rho) minors
   1, 1/4, > 1/44; A PSD with leading 2x2 minor 119/16; Schur complement L with
   det L > 13/200; residual bound 288/125 < 5/2; entrywise y_K > 150 s^4;
   9/(4*sqrt(5)) < 1.01 < 3/2), independent 16-monomial cross-edge check against
   direct 4-clique evaluations, literal distinct-pair K_bare^aff weighted 2-star
   factorization & per-row/column overlap bounds, full-space residual norms
   (including nontrivial 1_E action) ||H_3|| <= sqrt(p), ||H_4|| <= (11/8)p,
   ||H_D^0|| <= (5/2)p^{3/2} + (9/4)p <= 4p^{3/2}, exact global Gram identity (10)
   using rho cross-checked against literal Eq. (4) character sums at all seven primes
   (and literal projective row sums at p in {5,13,17,29}) against a clique-union-built
   M_clq (entrywise error < 1e-15), signed p=5 constant-mode regression, and zero-trust
   clique-indexed SOS_4^+(G_p) matrices with exact clique-positivity / non-clique-zero
   support and full N^2 union invariance (p in {5,13,17,29,37,53,61}).
4. Section 6 (Large-Prime Numerical Checks): positive definiteness of M_clq in
   family (8) (with FFT pre-rounding accuracy and Fourier-block symmetry checks)
   at p in {401, 1009, 2017, 3001, 4001, 6029, 8009} at both the entrywise
   endpoint delta_NN = sqrt(p)/(5|min_K Lambda_4(K)|) and delta = 0.08.
"""

import math
from fractions import Fraction
import numpy as np


def require(cond: bool, msg: str = "Verification check failed") -> None:
    if not cond:
        raise AssertionError(msg)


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


def compute_rho(p: int) -> float:
    """Shared exact formula rho = (p - 1) * T_p / (16 * p * (p + 1))."""
    _, y = find_xy(p)
    Tp = 2 * p - 4 * y * y
    return ((p - 1) * Tp) / (16.0 * p * (p + 1))


def verify_section_2():
    print("=== [1] Section 2: Projective-Polarity Proof of Theorem 1 ===")
    for p in [5, 13, 17, 29]:
        forms = (
            [(a, b, 1) for a in range(p) for b in range(p)]
            + [(a, 1, 0) for a in range(p)]
            + [(1, 0, 0)]
        )
        require(len(forms) == p * p + p + 1)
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
        require(np.max(np.abs(P @ P - (p * np.eye(N2) + np.ones((N2, N2))))) == 0.0)

        pairs = [(a, b) for a in range(p + 1) for b in range(a + 1, p + 1)]
        m = len(pairs)
        split_idx = []
        for a, b in pairs:
            if b == p:
                q = canon((0, 1, (-a) % p))
            else:
                q = canon((1, (-(a + b)) % p, (a * b) % p))
            split_idx.append(idx_map[q])
        require(len(set(split_idx)) == m)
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

        require(np.max(np.abs(A_pol - A_cr)) == 0.0)
        require(np.max(np.abs(O1 - (Minc.T @ Minc - 2 * np.eye(m)))) == 0.0)
        require(np.max(np.abs(2 * (A_pol @ A_pol) - ((p - 2) * np.eye(m) + np.ones((m, m)) - O1 + Ku))) == 0.0)

        # Full incidence eigenspace check (1 and entire M_inc^T(1^perp))
        ones = np.ones(m)
        require(np.max(np.abs(Ku @ ones - (-(p - 1) / 2.0) * ones)) < 1e-12)
        P_zero = np.eye(p + 1) - np.ones((p + 1, p + 1)) / (p + 1)
        B_st = Minc.T @ P_zero
        require(np.max(np.abs(Ku @ B_st - B_st)) < 1e-12)
        norm_Ku = np.linalg.norm(Ku, 2)
        require(norm_Ku <= p + 1e-11)

        aff_idx = [i for i, (a, b) in enumerate(pairs) if b < p]
        T441 = Ku[np.ix_(aff_idx, aff_idx)]
        norm_T = np.linalg.norm(T441, 2)
        require(math.sqrt(math.comb(p - 2, 2)) - 1e-11 <= norm_T <= p + 1e-11)
        x, y = find_xy(p)
        v = np.array([legendre(pairs[i][0] - pairs[i][1], p) for i in aff_idx], dtype=float)
        ev_err = np.max(np.abs(T441 @ v - (p - 2 * y * y) * v))
        require(ev_err < 1e-12)
        print(f"  p={p:2d}: P^2=pI+J, A_pol==A_cr, 2A^2 eq(3), full M_inc^T eigenspace OK; "
              f"||Ku||={norm_Ku:.4f}<=p, ||T441||={norm_T:.4f}, eig={p-2*y*y:+d}")


def verify_section_3():
    print("\n=== [2] Section 3: Literal Projective L^#, Conference Matrix & Signed Compression ===")
    rng = np.random.default_rng(2026)
    verified_rho = {}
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
        require(sum(legendre(r * (1 - r), p) * L[r] for r in range(2, p)) == Tp)
        require(sum(legendre(r, p) * L[r] for r in range(2, p)) == 2)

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
                    require(ls == legendre(br(pa, pv) * br(pb, pu), p) * L[r])

                    cuv = legendre(br(pu, pv), p)
                    au = legendre(br(pa, pu), p)
                    av = legendre(br(pa, pv), p)
                    bu = legendre(br(pb, pu), p)
                    bv = legendre(br(pb, pv), p)
                    K_match[i, j] = ls * au * bv
                    K_K22_hat[i, j] = cab * ls * au * av * bu * bv * cuv
                    K_3e_hat[i, j] = cab * Lsharp_mat[i_swap, j] * bu * bv * au

        # Reference row check with standard affine lifts (using lift scale correction!)
        row_ref = pair_idx[(p, 0)]
        c_inf = legendre(int(scales[p]), p)
        for j, (u, v) in enumerate(pairs):
            if u < p and v < p and u != 0 and v != 0:
                r_vu = (v * pow(u, p - 2, p)) % p
                expected = c_inf * legendre(int(scales[u]), p) * legendre(v, p) * L[r_vu]
                require(K_3e_hat[row_ref, j] == expected)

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
        require(np.max(np.abs(C @ C - p * np.eye(p + 1))) == 0.0)
        require(np.max(np.abs(E1.T @ E2 - C)) == 0.0)
        require(np.max(np.abs(K_3e_hat @ E1 - 2.0 * (E2 @ C - E1))) == 0.0)
        require(np.max(np.abs(K_3e_hat @ E2 - Tp * (E1 @ C - E2))) == 0.0)

        # Explicitly verify the 2x2 G, M, anti-diagonal G M, and nonsymmetric norm bound!
        sp_p = math.sqrt(p)
        for eps in (-1.0, 1.0):
            G2 = np.array([[1.0, eps / sp_p], [eps / sp_p, 1.0]])
            M2 = np.array([[-2.0, eps * sp_p * Tp], [2.0 * eps * sp_p, -float(Tp)]])
            GM_exp = eps * ((p - 1.0) / sp_p) * np.array([[0.0, float(Tp)], [2.0, 0.0]])
            require(np.max(np.abs(G2 @ M2 - GM_exp)) < 1e-12)
            vals, vecs = np.linalg.eigh(G2)
            Gh = vecs @ np.diag(np.sqrt(vals)) @ vecs.T
            Gih = vecs @ np.diag(1.0 / np.sqrt(vals)) @ vecs.T
            n1 = np.linalg.norm(Gh @ M2 @ Gih, 2)
            n2 = np.linalg.norm(Gih @ (G2 @ M2) @ Gih, 2)
            require(abs(n1 - n2) < 1e-12)
            require(n2 <= (sp_p + 1.0) * max(2.0, abs(Tp)) + 1e-12 < 4.0 * (p ** 1.5))

        # Global operator norm bounds <= 4 p^{3/2} AND direct constant-mode annihilation
        u_proj = np.ones((N, 1)) / math.sqrt(N)
        K_K22_rem = K_K22_hat - ((p - 1) * Tp) * (u_proj @ u_proj.T)
        require(np.max(np.abs(K_K22_rem @ np.ones(N))) < 1e-11)
        n_m = np.linalg.norm(K_match, 2)
        n_k = np.linalg.norm(K_K22_rem, 2)
        n_3 = np.linalg.norm(K_3e_hat, 2)
        bnd = 4.0 * (p ** 1.5)
        require(n_m <= 2 * p**1.5 + 2*p and n_k <= bnd and n_3 <= 3 * p**1.5 + p)

        # Anti-circularity signed projective-compression check using standard affine lifts
        # with mixed edge orientations: derive rho_proj directly from the literal projective row sum!
        W_std = np.zeros((p + 1, N))
        for j, (a, b) in enumerate(pairs):
            pa, pb = std_pts[a], std_pts[b]
            for w in range(p + 1):
                W_std[w, j] = legendre(br(std_pts[w], pa) * br(std_pts[w], pb), p)
        Lsharp_std = W_std.T @ W_std
        K_K22_hat_std = np.zeros((N, N))
        for i, (a, b) in enumerate(pairs):
            pa, pb = std_pts[a], std_pts[b]
            cab = legendre(br(pa, pb), p)
            for j, (u, v) in enumerate(pairs):
                if len({a, b, u, v}) == 4:
                    pu, pv = std_pts[u], std_pts[v]
                    cuv = legendre(br(pu, pv), p)
                    prod4 = (
                        legendre(br(pa, pu), p) * legendre(br(pa, pv), p)
                        * legendre(br(pb, pu), p) * legendre(br(pb, pv), p)
                    )
                    K_K22_hat_std[i, j] = cab * Lsharp_std[i, j] * prod4 * cuv

        # Measure lambda_1 directly from literal projective row sums (every row must match!)
        row_sums = K_K22_hat_std.sum(axis=1)
        require(np.max(np.abs(row_sums - row_sums[0])) < 1e-11)
        rho_proj = float(row_sums[0]) / (16.0 * p * (p + 1))
        rho_formula = compute_rho(p)
        require(abs(rho_proj - rho_formula) < 1e-14, f"rho mismatch at p={p}")
        if p == 5:
            require(abs(rho_proj - (-1.0 / 20.0)) < 1e-15)
        verified_rho[p] = rho_proj

        # Verify K_K22_rem_std kills 1 and its compression matches literal iota^* K_{K22} iota - 16*rho*J_E
        K_K22_rem_std = K_K22_hat_std - float(row_sums[0]) * (u_proj @ u_proj.T)
        require(np.max(np.abs(K_K22_rem_std @ np.ones(N))) < 1e-11)

        S = np.array([[legendre(a - b, p) for b in range(p)] for a in range(p)], dtype=float)
        oriented_edges = [
            (a, b) if ((7 * a + 3 * b) % 5 < 2) else (b, a)
            for a in range(p) for b in range(a + 1, p) if S[a, b] == 1.0
        ]
        E_cnt = len(oriented_edges)
        e_idx = [pair_idx[e] for e in oriented_edges]
        K22_comp = np.zeros((E_cnt, E_cnt))
        T441_E = np.zeros((E_cnt, E_cnt))
        W_K22_aff = np.zeros((E_cnt, E_cnt))
        for i, (a, b) in enumerate(oriented_edges):
            require(legendre(br(std_pts[a], std_pts[b]), p) == 1)
            for j, (u, v) in enumerate(oriented_edges):
                if len({a, b, u, v}) == 4:
                    prod4 = S[a, u] * S[a, v] * S[b, u] * S[b, v]
                    T441_E[i, j] = prod4
                    K22_comp[i, j] = Lsharp_std[e_idx[i], e_idx[j]] * prod4
                    L4_val = float(np.dot(S[:, a] * S[:, b], S[:, u] * S[:, v]))
                    W_K22_aff[i, j] = L4_val * prod4
        require(np.max(np.abs((K22_comp - T441_E) - W_K22_aff)) == 0.0)
        comp_rem = K22_comp - (16.0 * rho_proj) * np.ones((E_cnt, E_cnt))
        require(np.max(np.abs(K_K22_rem_std[np.ix_(e_idx, e_idx)] - comp_rem)) < 1e-12)
        require(np.linalg.norm(comp_rem, 2) <= bnd + 1e-11)

        print(f"  p={p:2d}: literal L^#=W^T W, rescaled lifts, KE1/KE2/GM, rem@1=0 & signed 16*rho*J_E (rho={rho_proj:+.4f}) OK; "
              f"norms/p^1.5=({n_m/p**1.5:.3f}, {n_k/p**1.5:.3f}, {n_3/p**1.5:.3f}) <= 4")
    return verified_rho


def verify_section_4_and_5(verified_rho=None):
    print("\n=== [3] Sections 4 & 5: Exact Rational Bounds & Global Gram Identity (10) ===")
    # 1. Exact rational verification of every inequality in Proposition 4.1 and Section 5 (delta = 1/25, all p >= 5)
    delta = Fraction(1, 25)
    require(11 * 11 < 5 * 5 * 5)  # sqrt(5) > 11/5 => s = 1/(25*sqrt(p)) < 1/55 < 1/50 = delta/2
    s_55 = Fraction(1, 55)
    s_50 = Fraction(1, 50)
    require(s_55 < s_50 == delta / 2)

    # Proposition 4.1 exact totals: ||H_4|| <= 22/16 p = 11/8 p < 2p; ||H_D^0|| <= 5/2 p^{3/2} + 9/4 p <= 4 p^{3/2}
    require(Fraction(1 + 4 + 4 + 4 + 8 + 1, 16) == Fraction(11, 8) < 2)
    require(Fraction(4 + 8 + 8 + 16 + 4, 16) == Fraction(5, 2))
    require(Fraction(3 + 12 + 8 + 4 + 8 + 1, 16) == Fraction(9, 4))
    require(Fraction(9, 4) ** 2 < Fraction(101, 100) ** 2 * 5)  # 9/(4*sqrt(5)) < 1.01 < 3/2
    require(Fraction(101, 100) < Fraction(3, 2))

    # Entrywise positivity of y_K for all p >= 5
    yK_lb = 300 - 1500 * delta * Fraction(5, 2)
    require(yK_lb == Fraction(150, 1) > 0)

    # Constant Gram matrix C(rho) Sylvester minors: 1, 1/4, 7/8 + 375*s*rho > 1/44
    C0 = [
        [Fraction(1), Fraction(1), Fraction(5, 2)],
        [Fraction(1), Fraction(5, 4), Fraction(4)],
        [Fraction(5, 2), Fraction(4), Fraction(75, 4)],
    ]
    c_m1 = C0[0][0]
    c_m2 = C0[0][0] * C0[1][1] - C0[0][1] ** 2
    c_m3 = (
        C0[0][0] * (C0[1][1] * C0[2][2] - C0[1][2] ** 2)
        - C0[0][1] * (C0[0][1] * C0[2][2] - C0[0][2] * C0[1][2])
        + C0[0][2] * (C0[0][1] * C0[1][2] - C0[0][2] * C0[1][1])
    )
    require((c_m1, c_m2, c_m3) == (Fraction(1), Fraction(1, 4), Fraction(7, 8)))
    det_C_lb = c_m3 - c_m2 * 1500 * s_55 * Fraction(1, 8)
    require(det_C_lb == Fraction(1, 44) > 0)

    # Vertex Gram matrix Q minors (1, 7/4, 119/2), A PSD (leading 2x2 minor 119/16), Schur complement L (det > 13/200)
    Q0 = [
        [Fraction(1), Fraction(5, 2), Fraction(4)],
        [Fraction(5, 2), Fraction(8), Fraction(75, 4)],
        [Fraction(4), Fraction(75, 4), Fraction(375, 4)],
    ]
    q_m1 = Q0[0][0]
    q_m2 = Q0[0][0] * Q0[1][1] - Q0[0][1] ** 2
    q_m3 = (
        Q0[0][0] * (Q0[1][1] * Q0[2][2] - Q0[1][2] ** 2)
        - Q0[0][1] * (Q0[0][1] * Q0[2][2] - Q0[0][2] * Q0[1][2])
        + Q0[0][2] * (Q0[0][1] * Q0[1][2] - Q0[0][2] * Q0[1][1])
    )
    require((q_m1, q_m2, q_m3) == (Fraction(1), Fraction(7, 4), Fraction(119, 2)))
    lead2_A = Fraction(5, 4) * Fraction(75, 4) - Fraction(4) ** 2
    require(lead2_A == Fraction(119, 16) > 0)

    # Exact Schur complement of (3,3) pivot 375/4 in Q
    S11 = Q0[0][0] - Q0[0][2] ** 2 / Q0[2][2]
    S12 = Q0[0][1] - Q0[0][2] * Q0[1][2] / Q0[2][2]
    S22 = Q0[1][1] - Q0[1][2] ** 2 / Q0[2][2]
    require((S11, S12, S22) == (Fraction(311, 375), Fraction(17, 10), Fraction(17, 4)))

    L11_lb = S11 - Fraction(5, 4) * (delta + s_50)
    L22_ex = S22 - Fraction(75, 4) * delta
    L12_lo = S12 - 4 * delta - 8 * s_50
    L12_hi = S12 - 4 * delta
    require(L11_lb == Fraction(2263, 3000) > Fraction(3, 4))
    require(L22_ex == Fraction(7, 2))
    require(Fraction(0) < L12_lo == Fraction(69, 50) < L12_hi == Fraction(77, 50) < Fraction(8, 5))
    det_L_lb = Fraction(3, 4) * Fraction(7, 2) - Fraction(8, 5) ** 2
    require(det_L_lb == Fraction(13, 200) > 0)

    # Edge residual R = (5/2) s^2 I + H bound
    H_ub = 16 * (delta + s_50) + 300 * 2 * delta ** 2 + 1500 * 4 * delta ** 3
    require(H_ub == Fraction(288, 125) < Fraction(5, 2))
    print(f"  Exact rational checks (delta=1/25, all p>=5) OK: C(rho) det>{det_C_lb}, "
          f"lead2(A)={lead2_A}, det(L)>{det_L_lb}, ||H||/s^2<{H_ub}<5/2, yK>{yK_lb}s^4")

    # 2. Finite-prime verification across p in {5, 13, 17, 29, 37, 53, 61} (mixed edge orientations!)
    for p in [5, 13, 17, 29, 37, 53, 61]:
        S = np.array([[legendre(x - y, p) for y in range(p)] for x in range(p)], dtype=float)
        oriented_edges = [
            (a, b) if ((7 * a + 3 * b) % 5 < 2) else (b, a)
            for a in range(p) for b in range(a + 1, p) if S[a, b] == 1.0
        ]
        E = len(oriented_edges)
        a_arr = np.array([e[0] for e in oriented_edges], dtype=np.int64)
        b_arr = np.array([e[1] for e in oriented_edges], dtype=np.int64)
        Nmat = np.zeros((p, E))
        Fmat = np.zeros((p, E))
        for idx, (a, b) in enumerate(oriented_edges):
            Nmat[a, idx] = 1.0
            Nmat[b, idx] = 1.0
            Fmat[:, idx] = S[:, a] * S[:, b]

        # Exact vertex-edge triangle identity (9)
        A12 = np.zeros((p, E))
        for v in range(p):
            for idx, (a, b) in enumerate(oriented_edges):
                if v != a and v != b and S[v, a] == 1.0 and S[v, b] == 1.0:
                    A12[v, idx] = 1.0
        require(np.max(np.abs(A12 - 0.25 * (np.ones((p, E)) + S @ Nmat + Fmat - 2.0 * Nmat))) == 0.0)

        # Build A3, A4, D DIRECTLY from vertex-clique definitions (independent of F^T F!)
        A3 = np.zeros((E, E))
        A4 = np.zeros((E, E))
        D = np.zeros((E, E))
        for i, (a, b) in enumerate(oriented_edges):
            for j, (u, v) in enumerate(oriented_edges):
                U_set = {a, b, u, v}
                if len(U_set) == 3:
                    w = list(U_set - {a, b})[0]
                    other = b if a in {u, v} else a
                    if S[other, w] == 1.0:
                        A3[i, j] = 1.0
                elif len(U_set) == 4:
                    if S[a, u] == 1.0 and S[a, v] == 1.0 and S[b, u] == 1.0 and S[b, v] == 1.0:
                        A4[i, j] = 1.0
                        D[i, j] = float(np.sum(S[:, a] * S[:, b] * S[:, u] * S[:, v]))

        # Independent 16-monomial cross-edge verification against direct A4, D
        ov = Nmat.T @ Nmat
        dis = (ov == 0)
        x_s = S[a_arr[:, None], a_arr[None, :]]
        y_s = S[a_arr[:, None], b_arr[None, :]]
        z_s = S[b_arr[:, None], a_arr[None, :]]
        t_s = S[b_arr[:, None], b_arr[None, :]]
        L_gram = Fmat.T @ Fmat
        monos = []
        for mask in range(16):
            M_cur = np.ones((E, E))
            for bit, mat in enumerate((x_s, y_s, z_s, t_s)):
                if (mask >> bit) & 1:
                    M_cur = M_cur * mat
            monos.append(M_cur)
        require(np.max(np.abs(dis * sum(monos) - 16.0 * A4)) == 0.0)
        require(np.max(np.abs(dis * sum(m * L_gram for m in monos) - 16.0 * D)) == 0.0)
        require(np.max(np.abs(sum(monos[k] for k in (1, 2, 4, 8)) - Nmat.T @ S @ Nmat)) == 0.0)
        require(np.max(np.abs(sum(monos[k] for k in (3, 5, 10, 12)) - (Nmat.T @ Fmat + Fmat.T @ Nmat))) == 0.0)

        # Literal distinct-pair K_bare^aff factorization check for M_star & EVERY-row/column Schur bounds
        # Explicitly enforces {a,w} cap {u,v} = empty and a != w inside K_bare^aff((a,w),(u,v))!
        a_disj_uv = (a_arr[:, None] != a_arr[None, :]) & (a_arr[:, None] != b_arr[None, :])
        M_star_lit = np.zeros((E, E))
        for w in range(p):
            mask_w = a_disj_uv & (a_arr[:, None] != w) & (a_arr[None, :] != w) & (b_arr[None, :] != w)
            k_bare_w = mask_w * (x_s * y_s * (S[w, a_arr] * S[w, b_arr])[None, :])
            M_star_lit += ((S[b_arr, w] * S[a_arr, w])[:, None]) * k_bare_w
        if p <= 29:
            # Also build the literal full (p^2 x p^2) operator (I_a \otimes S_b) D_diff K_bare^aff
            p2 = p * p
            a_grid = np.repeat(np.arange(p), p)
            b_grid = np.tile(np.arange(p), p)
            disj4 = (
                (a_grid[:, None] != b_grid[:, None])
                & (a_grid[None, :] != b_grid[None, :])
                & (a_grid[:, None] != a_grid[None, :])
                & (a_grid[:, None] != b_grid[None, :])
                & (b_grid[:, None] != a_grid[None, :])
                & (b_grid[:, None] != b_grid[None, :])
            )
            K_bare_aff_full = disj4 * (
                S[a_grid[:, None], a_grid[None, :]]
                * S[a_grid[:, None], b_grid[None, :]]
                * S[b_grid[:, None], a_grid[None, :]]
                * S[b_grid[:, None], b_grid[None, :]]
            )
            D_diff_diag = S[a_grid, b_grid]
            op_star_full = np.kron(np.eye(p), S) @ (D_diff_diag[:, None] * K_bare_aff_full)
            e_flat = a_arr * p + b_arr
            require(np.max(np.abs(op_star_full[np.ix_(e_flat, e_flat)] - M_star_lit)) == 0.0)
            require(np.linalg.norm(K_bare_aff_full, 2) <= 2.0 * p + 1e-11)
        require(np.max(np.abs(M_star_lit - x_s * y_s * L_gram)) == 0.0)
        require(np.linalg.norm(M_star_lit, 2) <= 2.0 * (p ** 1.5) + 1e-11)
        star_ov = np.abs(M_star_lit) * (~dis)
        require(np.all(star_ov.sum(axis=1) == float(p - 3)), "Every row of M_star overlap must have L1 sum p-3")
        require(np.all(star_ov.sum(axis=0) <= float(2 * (p - 3))), "Every col of M_star overlap must have L1 sum <= 2(p-3)")
        require(np.linalg.norm(M_star_lit * (~dis), 2) <= math.sqrt(2.0) * (p - 3) + 1e-11)

        # Full-space (NO 1_E^perp projection!) residual norms on ALL of R^E:
        # Cross-check rho against BOTH the literal Eq. (4) character sum at all 7 primes
        # AND the literal projective row-sum compression at p in {5, 13, 17, 29}!
        rho = compute_rho(p)
        chi_p = legendre_table(p).astype(np.int64)
        u_vals = np.arange(2, p, dtype=np.int64)
        t_vals = np.arange(p, dtype=np.int64)
        L_u = np.sum(chi_p[(t_vals[None, :] * (t_vals[None, :] - 1) * (t_vals[None, :] - u_vals[:, None])) % p], axis=1)
        Tp_lit = int(np.sum(chi_p[(u_vals * (u_vals - 1)) % p] * L_u))
        rho_lit = ((p - 1) * Tp_lit) / (16.0 * p * (p + 1))
        require(abs(rho - rho_lit) < 1e-14, f"rho vs literal Eq.(4) sum mismatch at p={p}")
        if verified_rho is not None and p in verified_rho:
            require(abs(rho - verified_rho[p]) < 1e-14)
        JE = np.ones((E, E))
        H3 = A3 - (0.5 * Nmat.T @ Nmat - np.eye(E))
        H4 = A4 - (JE + Nmat.T @ S @ Nmat + Nmat.T @ Fmat + Fmat.T @ Nmat) / 16.0
        HD0 = D - (Fmat.T @ Fmat) / 16.0 - rho * JE
        nH3 = np.linalg.norm(H3, 2)
        nH4 = np.linalg.norm(H4, 2)
        nHD0 = np.linalg.norm(HD0, 2)
        uE = np.ones(E) / math.sqrt(E)
        require(nH3 <= math.sqrt(p) + 1e-11)
        require(nH4 <= (11.0 / 8.0) * p + 1e-11)
        require(nHD0 <= 2.5 * (p ** 1.5) + 2.25 * p + 1e-11 <= 4.0 * (p ** 1.5) + 1e-11)
        # Direct signed constant-direction regression at p=5 + nontrivial 1_E action across all 7 primes
        if p == 5:
            require(np.max(np.abs(H4 @ np.ones(E) - (-1.0 / 16.0) * np.ones(E))) < 1e-14)
            require(np.max(np.abs(HD0 @ np.ones(E) - (3.0 / 16.0) * np.ones(E))) < 1e-14)
        require(1e-3 < np.linalg.norm(H4 @ uE) <= (11.0 / 8.0) * p + 1e-11)
        require(1e-3 < np.linalg.norm(HD0 @ uE) <= 2.5 * (p ** 1.5) + 2.25 * p + 1e-11)

        # Build M_clq DIRECTLY from clique unions y_{A \cup B} at delta = 1/25 (anti-circularity!)
        s = (1.0 / 25.0) / math.sqrt(p)
        sets = [frozenset()] + [frozenset((v,)) for v in range(p)] + [frozenset(e) for e in oriented_edges]
        N_full = len(sets)
        clique_val = {}
        clique_flag = {}

        def eval_clique(U_set):
            if U_set in clique_val:
                return clique_val[U_set], clique_flag[U_set]
            sz = len(U_set)
            if sz == 0:
                val, is_clq = 1.0, True
            elif sz == 1:
                val, is_clq = s, True
            else:
                verts = tuple(U_set)
                is_clq = all(S[verts[i], verts[j]] == 1.0 for i in range(sz) for j in range(i + 1, sz))
                if not is_clq:
                    val = 0.0
                elif sz == 2:
                    val = 2.5 * s ** 2
                elif sz == 3:
                    val = 16.0 * s ** 3
                elif sz == 4:
                    a0, b0, c0, d0 = verts
                    L4_val = float(np.sum(S[:, a0] * S[:, b0] * S[:, c0] * S[:, d0]))
                    val = (s ** 4) * (300.0 + 1500.0 * s * L4_val)
                else:
                    raise AssertionError("Union size > 4")
            clique_val[U_set] = val
            clique_flag[U_set] = is_clq
            return val, is_clq

        M_clq = np.zeros((N_full, N_full))
        for i in range(N_full):
            si = sets[i]
            for j in range(i, N_full):
                val, is_clq = eval_clique(si | sets[j])
                if is_clq:
                    require(val > 0.0)
                else:
                    require(val == 0.0)
                M_clq[i, j] = M_clq[j, i] = val

        # Assemble exact global Gram RHS of (10) on ALL of R + R^V + R^E
        U_op = np.zeros((3, N_full))
        U_op[0, 0] = 1.0
        U_op[1, 1 : 1 + p] = s
        U_op[2, 1 + p :] = s ** 2
        B_op = np.zeros((3 * p, N_full))
        B_op[:p, 1 : 1 + p] = (s ** 0.5) * np.eye(p)
        B_op[p : 2 * p, 1 + p :] = (s ** 1.5) * Nmat
        B_op[2 * p :, 1 + p :] = (s ** 2.5) * Fmat
        C_rho = np.array([
            [1.0, 1.0, 2.5],
            [1.0, 1.25, 4.0],
            [2.5, 4.0, 18.75 + 1500.0 * s * rho],
        ])
        Q_mat = np.array([
            [1.0, 2.5, 4.0],
            [2.5, 8.0, 18.75],
            [4.0, 18.75, 93.75],
        ])
        A_S = np.array([
            [1.25, 4.0, 0.0],
            [4.0, 18.75, 0.0],
            [0.0, 0.0, 0.0],
        ])
        D_I = np.array([
            [1.25, 8.0, 0.0],
            [8.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
        ])
        require(abs(np.linalg.det(A_S)) < 1e-15 and float(np.linalg.eigvalsh(A_S)[0]) >= -1e-15)
        Q_Delta = np.kron(Q_mat, np.eye(p)) + np.kron(A_S, s * S) - s * np.kron(D_I, np.eye(p))
        R_mat = 2.5 * (s ** 2) * np.eye(E) + 16.0 * (s ** 3) * (H3 - np.eye(E)) + 300.0 * (s ** 4) * H4 + 1500.0 * (s ** 5) * HD0
        RHS = U_op.T @ C_rho @ U_op + B_op.T @ Q_Delta @ B_op
        RHS[1 + p :, 1 + p :] += R_mat

        id_err = np.max(np.abs(M_clq - RHS))
        require(id_err < 1e-15)
        require(np.min(M_clq) >= 0.0)
        eig_C = float(np.linalg.eigvalsh(C_rho)[0])
        eig_Q = float(np.linalg.eigvalsh(Q_Delta)[0])
        eig_R = float(np.linalg.eigvalsh(R_mat)[0])
        eig_M = float(np.linalg.eigvalsh(M_clq)[0])
        require(eig_C > 0.0 and eig_Q > 0.0 and eig_R > 0.0 and eig_M > 0.0)

        # Also check zero-trust SOS_4^+ feasibility & full N^2 union invariance at delta = 0.08
        s08 = 0.08 / math.sqrt(p)
        MVV = s08 * np.eye(p) + 1.25 * (s08 ** 2) * (np.ones((p, p)) - np.eye(p) + S)
        MVE = 2.5 * (s08 ** 2) * Nmat + 16.0 * (s08 ** 3) * A12
        MEE = 2.5 * (s08 ** 2) * np.eye(E) + 16.0 * (s08 ** 3) * A3 + 300.0 * (s08 ** 4) * A4 + 1500.0 * (s08 ** 5) * D
        M08 = np.block([
            [np.array([[1.0]]), s08 * np.ones((1, p)), 2.5 * (s08 ** 2) * np.ones((1, E))],
            [s08 * np.ones((p, 1)), MVV, MVE],
            [2.5 * (s08 ** 2) * np.ones((E, 1)), MVE.T, MEE],
        ])
        require(np.max(np.abs(M08 - M08.T)) == 0.0 and np.min(M08) >= 0.0)
        eig_08 = float(np.linalg.eigvalsh(M08)[0])
        require(eig_08 > 0.0)
        seen = {}
        for i in range(N_full):
            si = sets[i]
            for j in range(i, N_full):
                u_set = si | sets[j]
                val = M08[i, j]
                if u_set in seen:
                    require(abs(seen[u_set] - val) < 1e-15)
                else:
                    seen[u_set] = val

        print(f"  p={p:2d}: global Gram eq(10) err={id_err:.1e}, full-space norms "
              f"({nH3/math.sqrt(p):.2f},{nH4/p:.3f},{nHD0/p**1.5:.3f}), "
              f"min_eig(1/25)={eig_M:.2e}>0, min_eig(0.08)={eig_08:.2e}>0")


def verify_section_6_large_primes():
    print("\n=== [4] Section 6: Numerical Checks of Family (8) on Large Primes p = 401..8009 ===")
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
        quartic_raw = np.fft.irfft(fourier[0].conj() * fourier, n=p, axis=1)
        quartic = np.rint(quartic_raw)
        require(np.max(np.abs(quartic_raw - quartic)) < 1e-9, "FFT quartic pre-rounding error too large")
        a, b = chi[(u + anchor) % p], chi[(v + anchor) % p]
        c, d = chi[(u - anchor) % p], chi[(v - anchor) % p]
        clique4 = (a == 1) & (b == 1) & (c == 1) & (d == 1)
        min_raw = float(quartic[clique4].min())
        delta_nn = -C4 * math.sqrt(p) / (C5 * min_raw)
        require(0.102 <= delta_nn <= 0.125)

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
            ft = np.fft.rfft(row_mat, axis=1)
            blk = ft.real[index, freq]
            require(np.max(np.abs(ft.imag[index, freq])) < 1e-9, "Unexpected imaginary part in symmetric Fourier block")
            require(np.max(np.abs(blk - blk.T)) < 1e-9, "Fourier EE block not symmetric")
            return blk

        blocks = {}
        for label, xi, q in [("0", 0, 0.0), ("+", 1, math.sqrt(p)), ("-", g, -math.sqrt(p))]:
            blocks[label] = (tr22(eq_mask, xi), tr22(tri_mask, xi), tr22(c4_mask, xi), tr22(c4_L4, xi), xi, q)

        def min_eigs(dlt, coefficients=(C2, C3, C4, C5)):
            s = dlt / math.sqrt(p)
            c2, c3, c4, c5 = coefficients
            y1, y2, y3, y4, y5 = s, c2 * s**2, c3 * s**3, c4 * s**4, c5 * s**5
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

        if p == 3001:
            main_s = 1 / (6 * math.sqrt(p))
            main_c = 64 - 16 * 96 * compute_rho(p) * main_s
            for amplitude, weights in [(1 / 6, (2, 8, main_c, 96)),
                                       (3 / 14, (203 / 100, 83 / 10, 69, 102))]:
                eigenvalue = min(min_eigs(amplitude, weights))
                entry = weights[2] + weights[3] * amplitude * min_raw / math.sqrt(p)
                require(eigenvalue > 0 and entry > 0, "revised certificate failed at p=3001")
                print(f"  p={p}: delta={amplitude:.8f}, p*min_eig={p*eigenvalue:.8f}, min_y4/s^4={entry:.5f}")

        e_nn = min_eigs(delta_nn)
        e_08 = min_eigs(0.08)
        require(min(e_nn) > 0.0 and min(e_08) > 0.0)
        min_yk_08 = 1.0 + (C5 * 0.08 * min_raw) / (C4 * math.sqrt(p))
        require(min_yk_08 > 0.20)
        print(f"  p={p:4d}: delta_NN={delta_nn:.5f} (p*min_eig={p*min(e_nn):.5f}>0), "
              f"delta=0.08 (p*eigs=({p*e_08[0]:.4f},{p*e_08[1]:.4f},{p*e_08[2]:.4f}), min_yK/a4={min_yk_08:+.3f})")


if __name__ == "__main__":
    from verify_contraction import main as check_contractions
    from verify_certificate import verify as check_certificates
    from verify_uniform import verify as check_uniform
    from verify_spectral import verify as check_spectrum
    import runpy
    from pathlib import Path

    check_contractions()
    check_certificates()
    check_uniform()
    for prime in (5, 13, 17, 29, 97, 401, 1009):
        check_spectrum(prime)
    runpy.run_path(str(Path(__file__).with_name("verify_cuspidal.py")), run_name="__main__")
    verify_section_2()
    v_rho = verify_section_3()
    verify_section_4_and_5(v_rho)
    verify_section_6_large_primes()
    print("\nAll checks passed.")

