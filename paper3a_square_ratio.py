import math

# ==========================================
# [可調參數區] 精度與掃描配對設定
# ==========================================
PRECISION_DIGITS = 30          # 起始整數區間小數位數（若不足會自動倍增）
BOOTSTRAP_MAX_ITERS = 30       # 引理 3.2 Bootstrap 最大迭代次數

# 直接填入任何滿足 1 <= p < q 且 p*q 為完全平方的配對 (p, q)
PAIRS = [
    # [3] 原有的八對 (v = 1)
    (1, 4), (2, 8), (4, 16), (2, 18),
    (3, 12), (1, 9), (5, 20), (7, 28),
    # 非整數比平方配對範例 (v >= 2)
    (4, 9), (9, 16), (8, 18), (12, 27),
]
# ==========================================

S = 10**PRECISION_DIGITS


class PrecisionError(Exception):
    pass


def ceil_div(a: int, b: int) -> int:
    return -((-a) // b)


def sqrt_int_iv(n: int) -> tuple[int, int]:
    if n == 0:
        return 0, 0
    lo = math.isqrt(n * S * S)
    hi = lo if lo * lo == n * S * S else lo + 1
    return lo, hi


def sqrt_rat_iv(j: int, K: int) -> tuple[int, int]:
    a, b = sqrt_int_iv(j * K)
    return a // K, ceil_div(b, K)


def compute_K_constants(K: int):
    if K == 1:
        c_exact = (7 * S) // 2
        return (0, 0), (c_exact, c_exact), 0, 0

    A_lo, A_hi = 0, 0
    r_list = [None] * K
    pref_lo = [0] * (K + 1)
    pref_hi = [0] * (K + 1)

    for j in range(1, K):
        lo, hi = sqrt_rat_iv(j, K)
        r_list[j] = (lo, hi)
        A_lo += lo
        A_hi += hi
        pref_lo[j + 1] = pref_lo[j] + lo
        pref_hi[j + 1] = pref_hi[j] + hi

    base_c = (4 * K + 3) * S // 2
    c_lo = base_c - A_hi
    c_hi = base_c - A_lo

    alpha_const_lo = ((2 * K + 3) * S) // (2 * K)
    alpha_const_hi = ceil_div((2 * K + 3) * S, 2 * K)
    alpha_lo = alpha_const_lo - ceil_div(A_hi, K)
    alpha_hi = alpha_const_hi - (A_lo // K)

    U_star_hi = 0
    W0_hi = 0
    for j in range(1, K):
        r_lo, r_hi = r_list[j]
        t2_lo = ((2 * j + 3) * r_lo) // 2
        t2_hi = ceil_div((2 * j + 3) * r_hi, 2)
        num_lo = j * alpha_lo - t2_hi + pref_lo[j]
        num_hi = j * alpha_hi - t2_lo + pref_hi[j]
        abs_num_hi = max(abs(num_lo), abs(num_hi))
        u_bound = ceil_div(abs_num_hi * S, r_lo)
        if u_bound > U_star_hi:
            U_star_hi = u_bound

        _, sjk_hi = sqrt_int_iv(j * K)
        w1 = ceil_div(sjk_hi * (2 * K + 3), 2 * K) + S
        w2 = (2 * j + 6) * S - 5 * r_lo
        W0_hi = max(W0_hi, w1, w2)

    return (A_lo, A_hi), (c_lo, c_hi), U_star_hi, W0_hi


def bootstrap_E_K(K: int, i_min: int, U_star_hi: int, W0_hi: int):
    if i_min < 1:
        return None
    if (i_min * i_min) // (2 * K) + 1 < 4 * K:
        return None
    if K == 1:
        return 5 * S

    _, sqrtK_hi = sqrt_int_iv(K)
    tau_min_lo = (i_min * S * S) // sqrtK_hi
    if tau_min_lo < 10 * S:
        return None

    W = W0_hi
    for _ in range(BOOTSTRAP_MAX_ITERS):
        w_sq_half = ceil_div(W * W, 2 * S)
        num = w_sq_half + (3 * K + 1) * W + (2 * K + 3) * S
        W_next = U_star_hi + S + ceil_div(num * S, tau_min_lo)
        if W_next > W:
            return None
        if W_next == W:
            break
        W = W_next

    return (K * K + K + 3) * S + (K - 1) * W


def solve_square_pair(p: int, q: int):
    if p < 1 or q <= p:
        raise ValueError("需滿足 1 <= p < q")
    pq = p * q
    r = math.isqrt(pq)
    if r * r != pq:
        raise ValueError(f"({p}, {q}) 的乘積不是完全平方數，不適用平方比值歸約")

    g = math.gcd(p, q)
    v = math.isqrt(p // g)
    u = math.isqrt(q // g)

    _, (cp_lo, cp_hi), U_p, W0_p = compute_K_constants(p)
    _, (cq_lo, cq_hi), U_q, W0_q = compute_K_constants(q)

    gamma_lo = u * cp_lo - v * cq_hi
    gamma_hi = u * cp_hi - v * cq_lo

    k_int = gamma_lo // S
    if gamma_hi // S != k_int:
        raise PrecisionError(f"({p}, {q}) 區間跨越整數")
    d_int_lo = min(gamma_lo - k_int * S, (k_int + 1) * S - gamma_hi)
    if d_int_lo <= 0:
        raise PrecisionError(f"({p}, {q}) 距離下界為 0")

    l2 = u * (2 * p + 5) - v * (4 * q + 3)
    h2 = u * (4 * p + 3) - v * (2 * q + 5)
    B0_2 = max(abs(l2), abs(h2))

    k_min = (gamma_lo - 2 * S) // S + 1
    k_max = ceil_div(gamma_hi + 2 * S, S) - 1
    B_int = max(abs(k_min), abs(k_max))

    def is_valid_T(T: int) -> bool:
        ip_min = T + 1
        iq_min = ceil_div(2 * u * (T + 1) - B0_2, 2 * v)
        Ep_hi = bootstrap_E_K(p, ip_min, U_p, W0_p)
        Eq_hi = bootstrap_E_K(q, iq_min, U_q, W0_q)
        if Ep_hi is None or Eq_hi is None:
            return False

        b0_sq_half = ceil_div(B0_2 * B0_2 * S, 8)
        vcq_b0 = ceil_div(v * cq_hi * B0_2, 2)
        num1 = u * u * Ep_hi + v * v * Eq_hi + b0_sq_half + vcq_b0
        if num1 >= 2 * u * (T + 1) * S:
            return False

        b_sq_half = ceil_div(B_int * B_int * S, 2)
        num2 = u * u * Ep_hi + v * v * Eq_hi + b_sq_half + v * cq_hi * B_int
        if num2 >= d_int_lo * u * (T + 1):
            return False

        return True

    lo, hi = 1, 1
    while not is_valid_T(hi):
        lo = hi + 1
        hi *= 2

    while lo < hi:
        mid = (lo + hi) // 2
        if is_valid_T(mid):
            hi = mid
        else:
            lo = mid + 1

    T = lo
    iq_max = (2 * u * T + B0_2) // (2 * v)
    Np_max = (T * T + (2 * p + 3) * T + 4) // (2 * p)
    Nq_max = (iq_max * iq_max + (2 * q + 3) * iq_max + 4) // (2 * q)

    return {
        "pair": (p, q),
        "ratio": f"{u}/{v}",
        "T": T,
        "B0_int": B0_2 / 2,
        "B_int": B_int,
        "d_int_minus": d_int_lo / S,
        "Np_max": Np_max,
        "Nq_max": Nq_max,
    }


def solve_square_pair_auto(p: int, q: int):
    global S
    digits = PRECISION_DIGITS
    while True:
        S = 10**digits
        try:
            return solve_square_pair(p, q)
        except PrecisionError:
            digits *= 2


if __name__ == "__main__":
    print(f"{'(p, q)':>10} {'u/v':>5} {'T':>8} {'B0_int':>8} {'B_int':>6} {'d_int^-':>10} {'Np_max':>12} {'Nq_max':>12}")
    print("-" * 82)
    for p, q in PAIRS:
        res = solve_square_pair_auto(p, q)
        print(
            f"{str(res['pair']):>10} {res['ratio']:>5} {res['T']:>8} "
            f"{res['B0_int']:>8.1f} {res['B_int']:>6} {res['d_int_minus']:>10.6f} "
            f"{res['Np_max']:>12,} {res['Nq_max']:>12,}"
        )
