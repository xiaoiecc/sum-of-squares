import numpy as np
import scipy.sparse as sp
import clarabel
import time

def legendre_table(p):
    chi = np.full(p, -1, dtype=np.int8)
    chi[0] = 0
    for x in range(1, p):
        chi[(x * x) % p] = 1
    return chi

def first_nonresidue(p, chi):
    for g in range(2, p):
        if chi[g] == -1:
            return g
    raise ValueError("No nonresidue")

def primitive_root(p):
    # Find a generator of F_p^*
    phi = p - 1
    facs = []
    n = phi
    d = 2
    while d * d <= n:
        if n % d == 0:
            facs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        facs.append(n)
    for g in range(2, p):
        if all(pow(g, phi // q, p) != 1 for q in facs):
            return g
    raise ValueError("No primitive root")

def build_scaled_full_orbit_sdp(p):
    """
    Exact AGL_1^+(F_p) reduced SDP for FULL SOS_4(G_p), with:
    1. Exact multiplicative DFT diagonalization of the circulant B0 edge block:
       B0 splits into ONE 3x3 PSD block (empty, v_0, mean edge)
       PLUS (m-1) scalar nonnegative inequalities (circulant eigenvalues of B0_22)!
       (Since B0_22 is real symmetric circulant on cyclic group Q/{+-1} ~ Z/mZ,
        eigenvalues k and m-k are equal; we include k=1..m//2!)
    2. Optimal variable & congruence scaling so ALL variables and entries are O(1):
       - Scaled vars: z1 = p^{1/2} * a1, z2 = p * a2, z3[i] = p^{3/2} * y3[i], z4[j] = p^2 * y4[j]
       - Congruence scaling on blocks:
         B0_3x3: diag(1, p^{-1/4}, p^{-1/2})  (so diagonal is [1, ~z1 + ~z2, ...]) -> even better:
         Just scale B0_3x3 rows by [1, p^{-1/4}, p^{-1/2}]? Wait: let's check scales when k = p^{1/2}:
           a1 ~ p^{-1/2}, a2 ~ p^{-1}, a3 ~ p^{-3/2}, a4 ~ p^{-2}.
           In B0_3x3:
             (0,0) = 1
             (0,1) = sqrt(p)*a1 ~ 1
             (0,2) = sqrt(m)*sqrt(p)*a2 ~ p*a2 ~ 1  (with unit-norm constant edge vector 1/sqrt(m)!)
             (1,1) = a1 + ((p-1)/2)*a2 ~ 1
             (1,2) = sqrt(m)*(2*a2 + sum_{tri} y3) ~ p^{1/2} * p * p^{-3/2} = 1
             (2,2) = (1/m)*sum_{h,h'} B0_22[h,h'] = sum_{h'} B0_22[0,h'] ~ p^2 * a4 ~ 1!!
           EVERY SINGLE ENTRY OF B0_3x3 IS ALREADY O(1)!!
         In B0 circulant scalars (k=1..m//2):
           eigenvalue ~ a2 + p*a3 + p^2*a4 ~ p^{-1} -> multiply by p so it is O(1)!
         In Bp and Bm (size m+1):
           (0,0) = a1 + ((-1 +- sqrt(p))/2)*a2 ~ p^{-1/2}
           (0, 1:) = sum_c cos(...) M12 ~ p * a3 ~ p^{-1/2}  (wait: with congruence diag(p^{1/4}, p^{1/2}, ..., p^{1/2})!)
           (1:, 1:) = a2 I + ... ~ p^{-1}
           So congruence D = diag(p^{1/4}, p^{1/2}, ..., p^{1/2}) makes:
             (0,0) -> p^{1/2} * p^{-1/2} = O(1)
             (0, 1:) -> p^{3/4} * (sum cos M12) ~ p^{3/4} * (p^{-1} or p^{-1}) = O(1)
             (1:, 1:) -> p * (a2 I + ...) = O(1)!!
    """
    t0 = time.time()
    chi = legendre_table(p)
    g = primitive_root(p)
    assert chi[g] == -1
    inv = np.zeros(p, dtype=np.int64)
    for x in range(1, p):
        inv[x] = pow(int(x), p - 2, p)

    # Order H_plus multiplicatively by generator g^2 of Q/{+-1}!
    # Choose h0 = (2^{-1}) mod p (wait: 2*h0 = 1 in Q!). Pick canonical sign in 1..(p-1)//2.
    m = (p - 1) // 4
    g2 = (g * g) % p
    H = []
    h_cur = int(inv[2])
    for _ in range(m):
        hc = h_cur if h_cur <= (p - 1) // 2 else p - h_cur
        H.append(hc)
        h_cur = (h_cur * g2) % p
    assert len(set(H)) == m and all(chi[(2 * h) % p] == 1 for h in H)

    # Map every element of Q to its index in H (mod +-1):
    # Actually we only need H_idx for fast lookup if needed.

    # 1. Enumerate 3-clique orbits
    tri_orbit_of_t = np.full(p, -1, dtype=np.int64)
    tri_reps = []
    for t in range(2, p):
        if chi[t] == 1 and chi[(t - 1) % p] == 1 and tri_orbit_of_t[t] == -1:
            oid = len(tri_reps)
            tri_reps.append(t)
            it = int(inv[t])
            i1mt = int(inv[(1 - t) % p])
            itm1 = int(inv[(t - 1) % p])
            for val in {t, (1 - t) % p, it, i1mt, ((t - 1) * it) % p, (t * itm1) % p}:
                tri_orbit_of_t[val] = oid
    n3 = len(tri_reps)

    # 2. Enumerate 4-clique orbits
    T1 = [t for t in range(2, p) if chi[t] == 1 and chi[(t - 1) % p] == 1]
    c4_orbit_map = {}
    c4_reps = []
    for i_u, u in enumerate(T1):
        for v in T1[i_u + 1:]:
            if chi[(v - u) % p] != 1 or (u, v) in c4_orbit_map:
                continue
            oid = len(c4_reps)
            c4_reps.append((u, v))
            pts = (0, 1, u, v)
            for ia in range(4):
                a = pts[ia]
                for ib in range(4):
                    if ib == ia:
                        continue
                    b = pts[ib]
                    iba = int(inv[(b - a) % p])
                    o = [((pts[ic] - a) * iba) % p for ic in range(4) if ic != ia and ic != ib]
                    uu, vv = (o[0], o[1]) if o[0] < o[1] else (o[1], o[0])
                    c4_orbit_map[(uu, vv)] = oid
    n4 = len(c4_reps)
    nvars = 2 + n3 + n4

    # Variable scales: actual_var[v] = var_scale[v] * z[v]
    var_scale = np.empty(nvars, dtype=np.float64)
    var_scale[0] = p ** (-0.5)
    var_scale[1] = p ** (-1.0)
    var_scale[2:2 + n3] = p ** (-1.5)
    var_scale[2 + n3:] = p ** (-2.0)

    c_arr = np.arange(p, dtype=np.int64)
    cos1 = np.cos(2.0 * np.pi * c_arr / p)
    cosg = np.cos(2.0 * np.pi * ((g * c_arr) % p) / p)

    def svec_idx(r, c):
        if r > c:
            r, c = c, r
        return c * (c + 1) // 2 + r

    SQRT2 = np.sqrt(2.0)
    dp = m + 1
    n_sp = dp * (dp + 1) // 2

    # B0_3x3 (6 entries), circulant scalars (m//2 entries), Cp (n_sp), Cm (n_sp)
    C0_3 = np.zeros((6, nvars), dtype=np.float64)
    b0_3 = np.zeros(6, dtype=np.float64)
    b0_3[svec_idx(0, 0)] = 1.0

    # First row of B0_22: R0[jh, var] = B0_22[0, jh] coeff of unscaled var
    # Since H is ordered by g^2, B0_22[ih, jh] depends ONLY on (jh - ih) mod m!
    R0 = np.zeros((m, nvars), dtype=np.float64)

    Cp = np.zeros((n_sp, nvars), dtype=np.float64)
    Cm = np.zeros((n_sp, nvars), dtype=np.float64)

    # Congruence scaling for Bp, Bm: D = diag(p^{1/4}, p^{1/2}, ..., p^{1/2})
    d_p0 = p ** 0.25
    d_pe = p ** 0.50

    def add_p(C, r, c, var, val):
        sc = (d_p0 if r == 0 else d_pe) * (d_p0 if c == 0 else d_pe) * var_scale[var]
        idx = svec_idx(r, c)
        C[idx, var] += val * sc * (SQRT2 if r != c else 1.0)

    def add_b03(r, c, var, val):
        idx = svec_idx(r, c)
        C0_3[idx, var] += val * var_scale[var] * (SQRT2 if r != c else 1.0)

    # B0_3x3 basis: |empty>, |v_0>, |e_0_mean> = (1/sqrt(m)) sum_h |e_{0,h}>
    # (0,1) = sqrt(p) * a1
    add_b03(0, 1, 0, np.sqrt(p))
    # (0,2) = sqrt(m) * sqrt(p) * a2
    add_b03(0, 2, 1, np.sqrt(m * p))
    # (1,1) = a1 + ((p-1)/2) * a2
    add_b03(1, 1, 0, 1.0)
    add_b03(1, 1, 1, 0.5 * (p - 1))

    # Diagonal (0,0) of Bp, Bm
    add_p(Cp, 0, 0, 0, 1.0)
    add_p(Cp, 0, 0, 1, (-1.0 + np.sqrt(p)) / 2.0)
    add_p(Cm, 0, 0, 0, 1.0)
    add_p(Cm, 0, 0, 1, (-1.0 - np.sqrt(p)) / 2.0)

    # M12 entries
    # For B0_3x3 (1,2) = sqrt(m) * (M12 row sum for h=H[0]) (identical for all h!)
    for ih, h in enumerate(H):
        for c in range(p):
            u = (c - h) % p
            v = (c + h) % p
            if u == 0 or v == 0:
                var = 1
            elif chi[u] == 1 and chi[v] == 1:
                t = (v * int(inv[u])) % p
                var = 2 + int(tri_orbit_of_t[t])
            else:
                continue
            if ih == 0:
                add_b03(1, 2, var, np.sqrt(m))
            add_p(Cp, 0, 1 + ih, var, cos1[c])
            add_p(Cm, 0, 1 + ih, var, cosg[c])

    # M22 entries
    for ih, h in enumerate(H):
        a = (-h) % p
        b = h
        inv_2h = int(inv[(2 * h) % p])
        for jh in range(ih, m):
            hp = H[jh]
            if ih == jh:
                if ih == 0:
                    R0[0, 1] += 1.0
                add_p(Cp, 1 + ih, 1 + jh, 1, 1.0)
                add_p(Cm, 1 + ih, 1 + jh, 1, 1.0)

            for c in range(p):
                if c == 0 and ih == jh:
                    continue
                u = (c - hp) % p
                v = (c + hp) % p
                if u == a or u == b:
                    if v == a or v == b:
                        continue
                    if chi[(v - a) % p] == 1 and chi[(v - b) % p] == 1:
                        t = ((v - a) * inv_2h) % p
                        var = 2 + int(tri_orbit_of_t[t])
                    else:
                        continue
                elif v == a or v == b:
                    if chi[(u - a) % p] == 1 and chi[(u - b) % p] == 1:
                        t = ((u - a) * inv_2h) % p
                        var = 2 + int(tri_orbit_of_t[t])
                    else:
                        continue
                else:
                    if (chi[(u - a) % p] == 1 and chi[(u - b) % p] == 1 and
                        chi[(v - a) % p] == 1 and chi[(v - b) % p] == 1):
                        uu = ((u - a) * inv_2h) % p
                        vv = ((v - a) * inv_2h) % p
                        if uu > vv:
                            uu, vv = vv, uu
                        var = 2 + n3 + c4_orbit_map[(uu, vv)]
                    else:
                        continue
                if ih == 0:
                    R0[jh, var] += 1.0
                add_p(Cp, 1 + ih, 1 + jh, var, cos1[c])
                add_p(Cm, 1 + ih, 1 + jh, var, cosg[c])

    # B0_3x3 (2,2) = sum_{jh=0}^{m-1} R0[jh, var]
    for var in range(nvars):
        val = R0[:, var].sum()
        if val != 0.0:
            add_b03(2, 2, var, val)

    # Circulant eigenvalues of B0_22 for k = 1 .. m//2:
    # eig_k = sum_{j=0}^{m-1} cos(2*pi*k*j/m) * R0[j, var]
    # Scale by p so O(1)!
    n_circ = m // 2
    C_circ = np.zeros((n_circ, nvars), dtype=np.float64)
    j_arr = np.arange(m, dtype=np.float64)
    for k in range(1, n_circ + 1):
        w = np.cos(2.0 * np.pi * k * j_arr / m)
        C_circ[k - 1] = (w @ R0) * var_scale * float(p)

    dt_build = time.time() - t0
    return {
        "p": p, "m": m, "n3": n3, "n4": n4, "nvars": nvars, "dp": dp,
        "C0_3": C0_3, "b0_3": b0_3, "C_circ": C_circ, "n_circ": n_circ,
        "Cp": Cp, "Cm": Cm, "var_scale": var_scale, "dt_build": dt_build,
        "tri_reps": tri_reps, "c4_reps": c4_reps, "H": H
    }

def solve_exact_sos4(p, verbose=False):
    d = build_scaled_full_orbit_sdp(p)
    t_s = time.time()
    nvars = d["nvars"]
    P = sp.csc_matrix((nvars, nvars), dtype=np.float64)
    # Maximize p * a1 = p * (p^{-1/2} z0) = sqrt(p) * z0 -> min -z0 (then multiply by sqrt(p)!)
    q = np.zeros(nvars, dtype=np.float64)
    q[0] = -1.0

    # Cones:
    # 1. NonnegativeToneT(n_circ): -C_circ z + s_c = 0, s_c >= 0
    # 2. PSDTriangleConeT(3): -C0_3 z + s_0 = b0_3
    # 3. PSDTriangleConeT(dp): -Cp z + s_p = 0
    # 4. PSDTriangleConeT(dp): -Cm z + s_m = 0
    blocks = []
    b_parts = []
    cones = []
    if d["n_circ"] > 0:
        blocks.append(sp.csc_matrix(-d["C_circ"]))
        b_parts.append(np.zeros(d["n_circ"], dtype=np.float64))
        cones.append(clarabel.NonnegativeConeT(d["n_circ"]))
    blocks.extend([
        sp.csc_matrix(-d["C0_3"]),
        sp.csc_matrix(-d["Cp"]),
        sp.csc_matrix(-d["Cm"]),
    ])
    b_parts.extend([
        d["b0_3"],
        np.zeros(d["Cp"].shape[0], dtype=np.float64),
        np.zeros(d["Cm"].shape[0], dtype=np.float64),
    ])
    cones.extend([
        clarabel.PSDTriangleConeT(3),
        clarabel.PSDTriangleConeT(d["dp"]),
        clarabel.PSDTriangleConeT(d["dp"]),
    ])

    A = sp.vstack(blocks, format="csc")
    b = np.concatenate(b_parts)

    settings = clarabel.DefaultSettings()
    settings.verbose = verbose
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9

    solver = clarabel.DefaultSolver(P, q, A, b, cones, settings)
    sol = solver.solve()
    dt_solve = time.time() - t_s
    val = np.sqrt(p) * sol.x[0]
    return val, sol, d, dt_solve

if __name__ == "__main__":
    primes = [5, 13, 17, 29, 37, 53, 61, 73, 89, 97, 101, 109, 113, 137, 149, 157, 173, 181, 193, 197, 229, 241, 257, 277, 293, 313, 337, 353, 373, 401]
    print(f"{'p':>5} {'sqrt(p)':>8} {'SOS4(Gp)':>10} {'ratio':>8} {'n3':>4} {'n4':>5} {'status':>13} {'t_bld':>6} {'t_slv':>6}")
    results = []
    for p in primes:
        val, sol, d, dt_s = solve_exact_sos4(p)
        results.append((p, val, str(sol.status)))
        print(f"{p:5d} {np.sqrt(p):8.4f} {val:10.5f} {val/np.sqrt(p):8.4f} {d['n3']:4d} {d['n4']:5d} {str(sol.status):>13} {d['dt_build']:5.2f}s {dt_s:5.2f}s", flush=True)

    ps = np.array([r[0] for r in results], dtype=float)
    vs = np.array([r[1] for r in results], dtype=float)
    print("\n=== Power-law fits SOS4(Gp) ~ C * p^eta ===")
    for lo in [29, 53, 101, 157, 229]:
        m = ps >= lo
        slope, intercept = np.polyfit(np.log(ps[m]), np.log(vs[m]), 1)
        print(f"p >= {lo:3d} ({m.sum():2d} primes): {np.exp(intercept):.4f} * p^{slope:.5f}")
