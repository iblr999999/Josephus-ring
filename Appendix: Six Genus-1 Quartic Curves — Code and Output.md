# Josephus A-Type {1,2,3} Triple Collision (Conjecture 9.1 / Theorem 9.1)
## Reproducible Verification Code & Parameter Archive

- **Verification Environment**:
  - Primary run: SageMathCell (`https://sagecell.sagemath.org/`)
  - Independent cross-check: PARI/GP + `mpmath`
- **How to run**:
  - Paste either `Script A` or `Script B` below into SageMathCell and click **Evaluate**.
  - In `Script B`, search (`Ctrl + F`) for `TARGET_CASE =` to switch between `"ALL"` and a single case such as `"(0,0,0)"`.

---

## 1. Input Parameters of the Six Genus-1 Cases

| Case $(\delta_1,\delta_2,\delta_3)$ | $D_{\mathrm{Pell}}$ | Quartic $f(t)$ ($[c_4, c_3, c_2, c_1, c_0]$) | Base Point $(t_0, y_0)$ | Minimal Model $[0,a_2,0,a_4,a_6]$ | Certified Generators |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `(0,0,0)` | `-7` | `[260, -648, 536, -156, 9]` | `(0, 3)` | `[0, -1, 0, -252, 1764]` | `(0,42), (14,28), (42,252)` |
| `(0,0,1)` | `-7` | `[292, -648, 504, -156, 17]` | `(1, 3)` | `[0, 0, 0, -215, 1146]` | `(5,14), (-3,42)` |
| `(0,1,0)` | `1` | `[-28, -8, 56, 4, -15]` | `(1, 3)` | `[0, -1, 0, -172, -732]` | `(232/9, 2870/27)` |
| `(0,1,1)` | `1` | `[4, -8, 24, 4, -7]` | `(-1, 5)` | `[0, 0, 0, -7, 42]` | `(1,6), (-3,6)` |
| `(1,0,0)` | `-23` | `[132, -440, 440, -68, -7]` | `(4/3, 23/3)` | `[0, -1, 0, -1932, 35972]` | `(-128/9, 6634/27)` |
| `(1,0,1)` | `-23` | `[164, -440, 408, -68, 1]` | `(0, 1)` | `[0, 0, 0, -1639, 27114]` | `(5,138), (51,276), (-30,222)` |

---

## 2. Script A — Structural, Torsion, CPS Bound & Saturation Certification

```python
cases = [
    ("(0,0,0)", [0, -1, 0, -252, 1764], [(0, 42), (14, 28), (42, 252)]),
    ("(0,0,1)", [0, 0, 0, -215, 1146], [(5, 14), (-3, 42)]),
    ("(0,1,0)", [0, -1, 0, -172, -732], [(232/9, 2870/27)]),
    ("(0,1,1)", [0, 0, 0, -7, 42], [(1, 6), (-3, 6)]),
    ("(1,0,0)", [0, -1, 0, -1932, 35972], [(-128/9, 6634/27)]),
    ("(1,0,1)", [0, 0, 0, -1639, 27114], [(5, 138), (51, 276), (-30, 222)]),
]

for name, ainvs, raw_pts in cases:
    print(f"=== {name} ===")
    E = EllipticCurve(QQ, ainvs)
    pts = [E(p) for p in raw_pts]
    print("Minimal:", E.is_minimal(), "| Conductor:", E.conductor())
    print("Torsion invariants:", E.torsion_subgroup().invariants(), "| Points:", E.torsion_points())
    print("Rank bound (2-descent):", E.rank_bound(), "| Regulator > 0:", E.regulator_of_points(pts) > 0)
    print("CPS height bound:", E.CPS_height_bound())
    sat_gens, idx, reg_sat = E.saturation(pts, verbose=True)
    print("Saturation index:", idx, "| Certified gens:", sat_gens)
    print()
```

---

## 3. Script B — David (1995) Bound, LLL Reduction, Pell Scan & Full Box Filtering

```python
import bisect

ALL_CASES = [
    ("(0,0,0)", (0,0,0), -7,  [260, -648, 536, -156, 9],    (0, 3),       [0, -1, 0, -252, 1764],  [(0, 42), (14, 28), (42, 252)]),
    ("(0,0,1)", (0,0,1), -7,  [292, -648, 504, -156, 17],   (1, 3),       [0, 0, 0, -215, 1146],   [(5, 14), (-3, 42)]),
    ("(0,1,0)", (0,1,0), 1,   [-28, -8, 56, 4, -15],        (1, 3),       [0, -1, 0, -172, -732],  [(232/9, 2870/27)]),
    ("(0,1,1)", (0,1,1), 1,   [4, -8, 24, 4, -7],           (-1, 5),      [0, 0, 0, -7, 42],       [(1, 6), (-3, 6)]),
    ("(1,0,0)", (1,0,0), -23, [132, -440, 440, -68, -7],    (4/3, 23/3),  [0, -1, 0, -1932, 35972],[(-128/9, 6634/27)]),
    ("(1,0,1)", (1,0,1), -23, [164, -440, 408, -68, 1],     (0, 1),       [0, 0, 0, -1639, 27114], [(5, 138), (51, 276), (-30, 222)]),
]

TARGET_CASE = "ALL"
PREC_BITS = 3000

RF = RealField(PREC_BITS)
CF = ComplexField(PREC_BITS)
RIF = RealIntervalField(120)
R_t = PolynomialRing(QQ, 't')
t_var = R_t.gen()
R_h = PolynomialRing(QQ, 'h')
h_var = R_h.gen()
R_x = PolynomialRing(QQ, 'xw')
xw_var = R_x.gen()

R_k = PolynomialRing(QQ, 'zk')
zk = R_k.gen()
K_field = NumberField(zk**4 - 10*zk**2 + 1, 'ak')
ak = K_field.gen()
rt2_K = (ak**3 - 9*ak) / 2
rt3_K = (11*ak - ak**3) / 2

def run_josephus(N, max_steps=100000):
    N = int(N)
    r, C = 2, 0
    jumps = []
    for step in range(max_steps):
        w = (r + step + 3 + C) // N
        if w > 0:
            jumps.append((step, w))
        r = r + step + 3 + C - N * w
        C += w
        if r in (0, 1):
            return (step + 1, C, r, N + 2 + step + 1 + C, jumps)
    return None

def check_validity(d1, d2, d3, X, Y, Z):
    if X not in ZZ or Y not in ZZ or Z not in ZZ:
        return None
    X, Y, Z = ZZ(X), ZZ(Y), ZZ(Z)
    if X % 2 != 1 or Y % 2 != 0 or Z % 2 != 1:
        return None
    s = (Y - 8) // 2
    i2 = (X - 11) // 2
    i3 = (Z - 15) // 2
    if s < 6 or i2 < 1 or i3 < 1:
        return None
    if s > 10000:
        return ("LARGE_S_CANDIDATE", int(s), int(i2), int(i3))
    N1 = (s + 1) * (s + 4) // 2 - d1
    L = N1 + s + 3
    N2 = L - i2 - 4
    N3 = L - i3 - 5
    if N1 < 3 or N2 < 3 or N3 < 3:
        return None
    sim1 = run_josephus(N1)
    sim2 = run_josephus(N2)
    sim3 = run_josephus(N3)
    if not (sim1 and sim2 and sim3):
        return None
    ok1 = (sim1[0] == s and sim1[1] == 1 and sim1[2] == d1 and sim1[3] == L)
    ok2 = (sim2[0] == i2 and sim2[1] == 2 and sim2[2] == d2 and sim2[3] == L)
    ok3 = (sim3[0] == i3 and sim3[1] == 3 and sim3[2] == d3 and sim3[3] == L and sim3[4] == [(s - 1, 1), (i2 - 1, 1), (i3 - 1, 1)])
    if ok1 and ok2 and ok3:
        return (int(L), int(N1), int(N2), int(N3), int(s), int(i2), int(i3))
    return None

def carlson_rf(x, y, z):
    x, y, z = CF(x), CF(y), CF(z)
    for _ in range(800):
        lam = (x*y).sqrt() + (y*z).sqrt() + (z*x).sqrt()
        x = (x + lam) / 4
        y = (y + lam) / 4
        z = (z + lam) / 4
    return 1 / ((x + y + z) / 3).sqrt()

def double_pt_RF(u, v, a2, a4):
    lam = (3*u**2 + 2*a2*u + a4) / (2*v)
    u2 = lam**2 - a2 - 2*u
    v2 = -v - lam*(u2 - u)
    return u2, v2

def reduce_period_pair(w1, w2):
    w1, w2 = CF(w1), CF(w2)
    if (w2 / w1).imag() < 0:
        w2 = -w2
    for _ in range(30):
        tau = w2 / w1
        w2 = w2 - (tau.real()).round() * w1
        tau = w2 / w1
        if abs(tau) >= RF(1) - RF(10)**(-80):
            break
        w1, w2 = -w2, w1
    if (w2 / w1).imag() < 0:
        w2 = -w2
    return w1, w2

def conic_XYZ(D_pell, t_val, y_val):
    denom = 2*t_val**2 - 1
    if denom == 0:
        return None
    if D_pell == 1:
        X = (2*t_val**2 + 1) / denom
        Y = (2*t_val) / denom
    elif D_pell == -7:
        X = (10*t_val**2 - 16*t_val + 5) / denom
        Y = (-8*t_val**2 + 10*t_val - 4) / denom
    elif D_pell == -23:
        X = (6*t_val**2 - 16*t_val + 3) / denom
        Y = (-8*t_val**2 + 6*t_val - 4) / denom
    Z = y_val / denom
    return X, Y, Z

def circle_dist(a, b, om):
    d = abs(a - b)
    return min(d, om - d)

def weil_height_vec(vals):
    den = lcm([QQ(v).denominator() for v in vals])
    return float(log(max([den] + [abs(ZZ(QQ(v) * den)) for v in vals])))

for name, deltas, D_pell, f_coeffs, base_pt, ainvs, raw_gens in ALL_CASES:
    if TARGET_CASE != "ALL" and name != TARGET_CASE:
        continue
    d1, d2, d3 = deltas

    pell_seeds = {1: [(1, 0)], -7: [(1, 2), (5, 4)], -23: [(3, 4), (7, 6)]}[D_pell]
    pell_hits = []
    for X0, Y0 in pell_seeds:
        Xp, Yp = ZZ(X0), ZZ(Y0)
        while Yp <= 2 * 10**10 + 20:
            if Xp % 2 == 1 and Yp % 2 == 0 and Yp >= 20:
                s_p = (Yp - 8) // 2
                i2_p = (Xp - 11) // 2
                Z_sq = 12*s_p**2 + 92*s_p + 8*i2_p + 209 - 24*d1 + 8*d3
                if Z_sq > 0 and Z_sq.is_square():
                    Zp = Z_sq.sqrt()
                    if Zp % 2 == 1:
                        chk = check_validity(d1, d2, d3, Xp, Yp, Zp)
                        if chk is not None:
                            pell_hits.append(chk)
            Xp, Yp = 3*Xp + 4*Yp, 2*Xp + 3*Yp

    c4, c3, c2, c1, c0 = [QQ(v) for v in f_coeffs]
    f_poly = c4*t_var**4 + c3*t_var**3 + c2*t_var**2 + c1*t_var + c0
    t0, y0 = QQ(base_pt[0]), QQ(base_pt[1])

    fh = f_poly(t0 + h_var)
    a, b, c, d, e2 = fh[4], fh[3], fh[2], fh[1], fh[0]
    Ax = xw_var**2 - 4*a*y0**2
    Bx = -2*d*xw_var - 4*b*y0**2
    Cx = d**2 - 4*y0**2*xw_var - 4*c*y0**2
    cub = (Bx**2 - 4*Ax*Cx) // (16*y0**2)
    E_w = EllipticCurve([0, cub[2], 0, cub[1], cub[0]])
    E_min = EllipticCurve(QQ, ainvs)
    iso = E_w.isomorphism_to(E_min)
    iso_inv = iso.inverse()
    u_iso_Q, r_iso_Q, s_iso_Q, t_iso_Q = iso.tuple()
    assert s_iso_Q == 0 and t_iso_Q == 0
    u_iso, r_iso, s_iso, t_iso = RF(u_iso_Q), RF(r_iso_Q), RF(s_iso_Q), RF(t_iso_Q)

    gens = [E_min(p) for p in raw_gens]
    r = len(gens)
    print(f"=== Case: {name} (Rank {r}) ===")
    print(f"  [1] Pell scan (6 <= s <= 10^10): {sorted(set(pell_hits))}")

    E_K = E_min.change_ring(K_field)
    f_poly_K = f_poly.change_ring(K_field)
    h_2Pinf_list = []
    for s1 in (1, -1):
        t_inf_K = s1 / rt2_K
        if D_pell in (-7, -23):
            coeff_b = 5 if D_pell == -7 else 3
            y_base_K = 8*rt3_K - coeff_b*s1*rt2_K*rt3_K
        else:
            y_base_K = rt2_K * rt3_K
        assert y_base_K**2 == f_poly_K(t_inf_K)
        h_inf_K = t_inf_K - t0
        xc_inf_K = (2*y0*(y_base_K + y0) + d*h_inf_K) / (h_inf_K**2)
        Ax_K = xc_inf_K**2 - 4*a*y0**2
        Bx_K = -2*d*xc_inf_K - 4*b*y0**2
        yc_inf_K = (2*Ax_K*h_inf_K + Bx_K) / (4*y0)
        u_inf_K = (xc_inf_K - r_iso_Q) / (u_iso_Q**2)
        v_inf_K = (yc_inf_K) / (u_iso_Q**3)
        P2_K = 2 * E_K(u_inf_K, v_inf_K)
        assert P2_K[0] not in QQ
        h_2Pinf_list.append(float(QQ(3)/2 * P2_K.height()))
    print(f"  [2] x(2P_inf) not in QQ verified | max h_David(2P_inf) = {max(h_2Pinf_list):.4f}")

    Mf = sqrt(sum(abs(float(cv)) for cv in f_coeffs))
    M0_den = lcm([QQ(y0).denominator()**2, QQ(d).denominator() * QQ(t0).denominator(), QQ(t0).denominator()**2])
    u2_num, u2_den = QQ(u_iso_Q**2).numerator(), QQ(u_iso_Q**2).denominator()
    r_num, r_den = QQ(r_iso_Q).numerator(), QQ(r_iso_Q).denominator()
    top_bd = M0_den * (2*abs(float(y0))*Mf + 2*float(y0)**2 + abs(float(d))*(1 + abs(float(t0))))
    bot_bd = M0_den * (1 + abs(float(t0)))**2
    Kx = max(abs(u2_den * r_den) * top_bd + abs(u2_den * r_num) * bot_bd, abs(u2_num * r_den) * bot_bd)

    b2_m = 4 * ainvs[1]
    two_star = 1 if b2_m == 0 else 2
    c_Sil = float(log(abs(E_min.discriminant()))/12 + max(0.0, float(log(abs(E_min.j_invariant()))))/12
                  + max(0.0, float(log(abs(b2_m/12))))/2 + log(two_star)/2 + 1.07)
    C_elem = float(log(Kx)) + 2*c_Sil

    max_lip_rig = 0.0
    for s1 in (1, -1):
        t_inf_iv = RIF(s1) / RIF(2).sqrt()
        t_iv = t_inf_iv + RIF(-1e-6, 1e-6)
        f_iv = RIF(c4)*t_iv**4 + RIF(c3)*t_iv**3 + RIF(c2)*t_iv**2 + RIF(c1)*t_iv + RIF(c0)
        fp_iv = 4*RIF(c4)*t_iv**3 + 3*RIF(c3)*t_iv**2 + 2*RIF(c2)*t_iv + RIF(c1)
        for s2 in (1, -1):
            y_iv = RIF(s2) * f_iv.sqrt()
            yp_iv = fp_iv / (2 * y_iv)
            h_iv = t_iv - RIF(t0)
            xc_iv = (2*RIF(y0)*(y_iv + RIF(y0)) + RIF(d)*h_iv) / (h_iv**2)
            dxc_iv = ((2*RIF(y0)*yp_iv + RIF(d))*h_iv - 2*(2*RIF(y0)*(y_iv + RIF(y0)) + RIF(d)*h_iv)) / (h_iv**3)
            Ax_iv = xc_iv**2 - 4*RIF(a)*RIF(y0)**2
            Bx_iv = -2*RIF(d)*xc_iv - 4*RIF(b)*RIF(y0)**2
            yw_iv = (2*Ax_iv*h_iv + Bx_iv) / (4*RIF(y0))
            deriv_iv = abs(RIF(u_iso_Q) * dxc_iv / yw_iv)
            max_lip_rig = max(max_lip_rig, float(deriv_iv.upper()))

    D_conic = {1: 4, -7: 28, -23: 92}[D_pell]
    C_upper_log = float(log(max_lip_rig * (D_conic / 2.8))) + C_elem

    a2_Q, a4_Q, a6_Q = QQ(ainvs[1]), QQ(ainvs[3]), QQ(ainvs[4])
    a_sh = a4_Q - a2_Q**2 / 3
    b_sh = a6_Q - a2_Q*a4_Q/3 + 2*a2_Q**3/27
    g2_D, g3_D = -a_sh/4, -b_sh/16
    h_D = max(1.0, weil_height_vec([g2_D, g3_D]), float(log(max(abs(E_min.j_invariant().numerator()), abs(E_min.j_invariant().denominator())))))

    H_mat = E_min.height_pairing_matrix(gens)
    if abs(H_mat[0, 0] / gens[0].height() - 2) < 0.1:
        H_mat = H_mat / 2
    lam_min = min(ev.real() for ev in H_mat.change_ring(RDF).eigenvalues())

    L_per = E_min.period_lattice()
    w1_s, w2_s = L_per.basis(prec=PREC_BITS)
    omega = RF(w1_s)
    w1_red, w2_red = reduce_period_pair(2*CF(w1_s), 2*CF(w2_s))
    tau_red = w2_red / w1_red
    assert tau_red.imag() > RF(0.85)
    om_den = float(abs(w1_red)**2 * tau_red.imag() * 4)

    a2_m, a4_m = RF(ainvs[1]), RF(ainvs[3])
    poly_E = R_t(t_var**3 + ainvs[1]*t_var**2 + ainvs[3]*t_var + ainvs[4])
    e1, e2_r, e3 = poly_E.roots(CF, multiplicities=False)

    def mod_om(z):
        return z - (z / omega).floor() * omega

    G2_0 = 2 * gens[0]
    z_sage0 = mod_om(L_per.elliptic_logarithm(G2_0, prec=PREC_BITS).real())
    val0 = carlson_rf(RF(G2_0[0]) - e1, RF(G2_0[0]) - e2_r, RF(G2_0[0]) - e3).real()
    if abs(val0 - z_sage0) < RF(10)**(-80):
        pos_v_direct = (G2_0[1] > 0)
    elif abs((omega - val0) - z_sage0) < RF(10)**(-80):
        pos_v_direct = (G2_0[1] < 0)
    else:
        raise RuntimeError("Calibration failed!")

    def elog_id(u_val, v_val):
        val = carlson_rf(u_val - e1, u_val - e2_r, u_val - e3).real()
        if (v_val > 0) == pos_v_direct:
            return mod_om(val)
        return mod_om(omega - val)

    theta_2G = [mod_om(L_per.elliptic_logarithm(2*G, prec=PREC_BITS).real()) for G in gens]

    def eval_f_RF(tv):
        return RF(c4)*tv**4 + RF(c3)*tv**3 + RF(c2)*tv**2 + RF(c1)*tv + RF(c0)

    def theta_2P_at_t(tv, s2_sign):
        yv = s2_sign * eval_f_RF(tv).sqrt()
        hv = tv - RF(t0)
        xc = (2*RF(y0)*(yv + RF(y0)) + RF(d)*hv) / (hv**2)
        Axv = xc**2 - 4*RF(a)*RF(y0)**2
        Bxv = -2*RF(d)*xc - 4*RF(b)*RF(y0)**2
        yc = (2*Axv*hv + Bxv) / (4*RF(y0))
        uv = (xc - r_iso) / (u_iso**2)
        vv = (yc) / (u_iso**3)
        u2v, v2v = double_pt_RF(uv, vv, a2_m, a4_m)
        return elog_id(u2v, v2v)

    pole_thetas_RF = []
    for s1 in (1, -1):
        t_inf = s1 / RF(2).sqrt()
        for s2 in (1, -1):
            pole_thetas_RF.append(theta_2P_at_t(t_inf, s2))

    k_dav = r + 2
    D_deg = 4.0
    C_dav = RF(2.9) * (RF(10)**(6 + 6*k_dav)) * (RF(4)**(2*k_dav**2)) * (RF(k_dav + 1)**(RF(2*k_dav**2 + 9*k_dav) + RF("12.3")))
    logVs = [max(0.0, h_D, float(3*pi*(2*omega)**2) / om_den)]
    for j in range(r):
        logVs.append(max(float(QQ(3)/2 * (2*gens[j]).height()), h_D, float(3*pi*(2*theta_2G[j])**2) / om_den))
    logVs.append(max(max(h_2Pinf_list), h_D, float(3*pi*(2*omega)**2) / om_den))
    prod_logV = RF(1)
    for lv in logVs:
        prod_logV *= RF(lv)
    max_logV = max(logVs)
    pref_dav = C_dav * (RF(D_deg)**(2*k_dav + 2)) * prod_logV

    def rhs_david(logM_val):
        logB = max(float(log(4.0)) + logM_val, exp(1.0) * h_D, max_logV / D_deg)
        logDE = float(log(D_deg)) + 1.0
        return RF(log(2.0) + C_upper_log) + pref_dav * RF(logB + logDE) * (RF(log(logB) + h_D + logDE)**(k_dav + 1))

    lo_lm, hi_lm = 10.0, 500.0
    while RF(lam_min) * exp(RF(2*hi_lm)) <= rhs_david(hi_lm):
        hi_lm *= 2.0
    for _ in range(80):
        mid_lm = 0.5 * (lo_lm + hi_lm)
        if RF(lam_min) * exp(RF(2*mid_lm)) > rhs_david(mid_lm):
            hi_lm = mid_lm
        else:
            lo_lm = mid_lm
    log10_M0 = hi_lm / float(log(10.0))
    M0_david = ZZ(10)**(ceil(log10_M0) + 1)

    exp10_lll = (r + 1) * (ceil(log10_M0) + 25)
    C_SCALE = ZZ(10)**exp10_lll
    B_rows = []
    for i in range(r):
        B_rows.append([0]*i + [1] + [0]*(r - 1 - i) + [int((C_SCALE * theta_2G[i]).round())])
    B_rows.append([0]*r + [int((C_SCALE * omega).round())])
    B_lll = matrix(ZZ, B_rows).LLL()
    B_RF = [vector(RF, row) for row in B_lll.rows()]
    GSO = []
    for v in B_RF:
        w = v
        for u in GSO:
            w = w - (w.dot_product(u) / u.dot_product(u)) * u
        GSO.append(w)
    gso_norms = [sqrt(w.dot_product(w)) for w in GSO]

    max_M_est = 0.0
    for theta_2Pinf in pole_thetas_RF:
        y_vec = vector(ZZ, [0]*r + [int((C_SCALE * theta_2Pinf).round())])
        xi = B_lll.change_ring(QQ).solve_left(vector(QQ, y_vec))
        assert any(x not in ZZ for x in xi)
        j0 = max(j for j in range(r + 1) if xi[j] not in ZZ)
        dist_lb = min(
            [abs(RF(xi[j0]) - RF(xi[j0].round())) * gso_norms[j0]] +
            [gso_norms[j] for j in range(j0 + 1, r + 1)]
        )
        S_M = (2*r + 2) * RF(M0_david) + 2
        rad2 = dist_lb**2 - r * RF(M0_david)**2
        if rad2 <= S_M**2:
            raise RuntimeError("Increase exp10_lll!")
        delta_lb = (rad2.sqrt() - S_M) / RF(C_SCALE)
        M_lll_est = float(sqrt(max(RF(0), (-delta_lb.log() + RF(C_upper_log)) / RF(lam_min))))
        max_M_est = max(max_M_est, M_lll_est)

    M_sweep = ceil(max_M_est) + 3
    cut = max(1e-6, 1000.0 * max_lip_rig * 5e-10)
    print(f"  [3] David M0 <= 10^{log10_M0:.2f} | C_elem={C_elem:.2f}, RIF C_lip={max_lip_rig:.2f}")
    print(f"  [4] LLL (C_SCALE=10^{exp10_lll}) => M <= {max_M_est:.1f} -> sweep |m_i| <= {M_sweep}")

    G_pows = [{k: k * G for k in range(-M_sweep, M_sweep + 1)} for G in gens]
    om_f = float(omega)
    ths = [float(t) for t in theta_2G]
    pole_thetas = [float(p) for p in pole_thetas_RF]

    def test_point_on_E(Q):
        if Q.is_zero():
            return None
        Qw = iso_inv(Q)
        xc, yc = Qw[0], Qw[1]
        Av = xc**2 - 4*a*y0**2
        Bv = -2*d*xc - 4*b*y0**2
        Cv = d**2 - 4*y0**2*xc - 4*c*y0**2
        lhs = 4*y0*yc - Bv
        hv = None
        if Av != 0:
            hv = lhs / (2*Av)
        elif lhs == 0 and Bv != 0:
            hv = -Cv / Bv
        if hv is None:
            return None
        tv = t0 + hv
        yv = (xc * hv**2 - d * hv) / (2*y0) - y0
        res = conic_XYZ(D_pell, tv, yv)
        if res is None:
            return None
        X, Y, Z = res
        if X in ZZ and Y in ZZ and Z in ZZ:
            return check_validity(d1, d2, d3, X, Y, Z)
        return None

    small_exact_hits = []
    if r == 1:
        for m0 in range(-6, 7):
            chk = test_point_on_E(G_pows[0][m0])
            if chk is not None: small_exact_hits.append(chk)
    elif r == 2:
        for m0 in range(-6, 7):
            for m1 in range(-6, 7):
                chk = test_point_on_E(G_pows[0][m0] + G_pows[1][m1])
                if chk is not None: small_exact_hits.append(chk)
    elif r == 3:
        for m0 in range(-6, 7):
            for m1 in range(-6, 7):
                P01 = G_pows[0][m0] + G_pows[1][m1]
                for m2 in range(-6, 7):
                    chk = test_point_on_E(P01 + G_pows[2][m2])
                    if chk is not None: small_exact_hits.append(chk)
    print(f"  [4b] 小盒 |m_i| <= 6 精確窮舉合法解: {sorted(set(small_exact_hits))}")
    hits_checked = 0
    box_hits = []
    if r == 1:
        for m0 in range(-M_sweep, M_sweep + 1):
            hits_checked += 1
            chk = test_point_on_E(G_pows[0][m0])
            if chk is not None:
                box_hits.append(chk)
    else:
        if r == 2:
            pairs = sorted(((m0 * ths[0]) % om_f, (m0,)) for m0 in range(-M_sweep, M_sweep + 1))
        else:
            pairs = sorted(((m0 * ths[0] + m1 * ths[1]) % om_f, (m0, m1))
                           for m0 in range(-M_sweep, M_sweep + 1)
                           for m1 in range(-M_sweep, M_sweep + 1))
        keys = [p[0] for p in pairs]
        seen_tuples = set()
        for m_last in range(-M_sweep, M_sweep + 1):
            for p_inf in pole_thetas:
                tgt = (p_inf - m_last * ths[-1]) % om_f
                for shift in (0.0, -om_f, om_f):
                    lo, hi = tgt + shift - cut, tgt + shift + cut
                    idx = bisect.bisect_left(keys, lo)
                    while idx < len(keys) and keys[idx] <= hi:
                        tup = pairs[idx][1] + (m_last,)
                        if tup not in seen_tuples:
                            seen_tuples.add(tup)
                            hits_checked += 1
                            Q = sum(G_pows[j][tup[j]] for j in range(r))
                            chk = test_point_on_E(Q)
                            if chk is not None:
                                box_hits.append(chk)
                        idx += 1

    print(f"  [5] Box sweep (hits={hits_checked}): {sorted(set(box_hits))}\n")
```

---

## 4. Benchmark Results (Two Implementations of the Same Formulas: SageMath + PARI/GP)

| Case | Conductor | Rank / Sat | $C_{\mathrm{elem}}$ / $C_{\mathrm{lip}}$ | $\log_{10} M_0$ (Sage / PARI) | $C_{\mathrm{SCALE}}$ | $M_{\mathrm{final}}$ (Sage / PARI) | Swept Box | Valid Collisions |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `(0,0,0)` | `284088` | `3` / `1` | `13.92` / `1.25` | `87.8886` / `87.8886` | $10^{452}$ | `50.6` / `50.73` | $\le 54$ | **Only `L = 54`** (`N1=44, N2=40, N3=37`) |
| `(0,0,1)` | `306712` | `2` / `1` | `13.48` / `1.25` | `63.5464` / `63.5464` | $10^{267}$ | `29.3` / `29.34` | $\le 33$ | `[]` |
| `(0,1,0)` | `1823464` | `1` / `1` | `13.04` / `1.11` | `42.9446` / `42.9446` | $10^{136}$ | `6.0` / `5.99` | $\le 9$ | `[]` |
| `(0,1,1)` | `23128` | `2` / `1` | `11.00` / `0.82` | `61.9405` / `61.9405` | $10^{261}$ | `22.6` / `22.62` | $\le 26$ | `[]` |
| `(1,0,0)` | `105152872` | `1` / `1` | `19.65` / `0.31` | `43.0639` / `43.0639` | $10^{138}$ | `5.8` / `5.88` | $\le 9$ | `[]` |
| `(1,0,1)` | `48653096` | `3` / `1` | `13.38` / `0.31` | `88.0813` / `88.0813` | $10^{456}$ | `27.3` / `27.36` | $\le 31$ | `[]` |


> *Note*: Both implementations come from the same author group applying the same explicit formulas. The SageMath $M_{\mathrm{final}}$ column reflects the updated `j0` LLL lemma (`50.6`, `5.8`, `27.3`), whereas the PARI column (`50.73`, `5.88`, `27.36`) records the earlier verified run using the looser all-index bound (which yields the exact same `Swept Box` bounds `54, 9, 31`). The updated `pari_crosscheck.py` script incorporates the same `j0` lemma.
