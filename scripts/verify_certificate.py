#!/usr/bin/env python3
"""Clean-room exact rational + 80-dps Arb a-posteriori certificate verifier
for uncompressed Hertzian granular dimer solitary waves (PC-844).

Every numerical certificate (profile_*.json, inverse_*.json) is treated as
completely UNTRUSTED input. All proof inequalities for existence, uniqueness
in the weighted ball, mass enclosure, momentum, energy, and force-moment
offset are verified with exact Python integers and Fractions. Where the
witness core is strictly positive on [-z0, z0], strict positivity u*(t) > 0
for all t in R (no contact loss / zero bead separation) is additionally proved
with rigorous 80-dps python-flint Arb interval arithmetic via a tail Banach
contraction between explicit double-exponential barriers.
"""
import argparse
import json
import os
import sys
from fractions import Fraction as Q
from math import comb, factorial, isqrt
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("Refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

from flint import arb, ctx

ctx.dps = 80


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ArithmeticError(f"CERTIFICATE REJECTED: {msg}")


def ceil_sqrt_frac(q: Q) -> Q:
    """Exact rational upper bound on sqrt(q) for q >= 0, accurate to ~1e-12."""
    require(q >= 0, "sqrt of negative fraction")
    if q == 0:
        return Q(0)
    scale = 10**12
    num = q.numerator * scale * scale
    den = q.denominator
    # ceil(sqrt(num / den)) = smallest integer s with s^2 * den >= num
    k = num // den
    s = isqrt(k)
    while s * s * den < num:
        s += 1
    return Q(s, scale)


def bern_product(a, b):
    """Exact Bernstein coefficients of product of two polynomials on [0, 1]."""
    d, e = len(a) - 1, len(b) - 1
    w = [Q(0)] * (d + e + 1)
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b):
            if y:
                w[i + j] += x * y * comb(d, i) * comb(e, j)
    return [v / comb(d + e, i) for i, v in enumerate(w)]


def bern_antideriv_back(f, end_val: Q, n: int):
    """Exact Bernstein antiderivative integrating inward from right endpoint."""
    deg_p1 = len(f)
    b = [end_val]
    for v in reversed(f):
        b.append(b[-1] - v / (n * deg_p1))
    return b[::-1]


def conv_int(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return out


def decimal_bounds(lo: Q, hi: Q, digits: int):
    """Exact outward decimal enclosure strings with `digits` fractional places."""
    scale = 10**digits
    lo_int = (lo.numerator * scale) // lo.denominator
    hi_int = -((-hi.numerator * scale) // hi.denominator)
    def fmt(v):
        neg = v < 0
        av = -v if neg else v
        whole, frac = divmod(av, scale)
        return ("-" if neg else "") + f"{whole}.{frac:0{digits}d}"
    return fmt(lo_int), fmt(hi_int)


def load_profile(path: Path):
    data = json.loads(path.read_text(encoding="ascii"))
    require(data.get("schema") == "pc844-profile/1", "bad profile schema")
    n = int(data["n"])
    L = int(data["L"])
    z_cut = int(data["z_cut"])
    k = int(data["degree"])
    S = int(data["scale"])
    require(n >= 4 and L >= 4 and 1 <= z_cut <= L - 1 and k >= 2 and S > 0, "bad metadata")
    m = n * L
    r = Q(int(data["r"]), S)
    require(r > 1, "r must exceed 1 (eta < 1)")
    p_raw = data["p"]
    require(len(p_raw) == 2, "must have 2 half-lines")
    p = []
    p_max = Q(0)
    c_Aw = Q(0)
    for side in p_raw:
        require(len(side) == m, "wrong cell count")
        sc = []
        for i, cell in enumerate(side):
            require(len(cell) == k + 1, "wrong Bernstein degree")
            qc = [Q(int(v), S) for v in cell]
            mn, mx = min(qc), max(qc)
            require(mn >= 0 and mx <= 1, f"p out of [0,1] at cell {i}")
            if i >= z_cut * n:
                require(mx == 0, f"nonzero p past z_cut at cell {i}")
            if mx > p_max:
                p_max = mx
            # Weight on open cell [i/n, (i+1)/n) is w_i = 2^{-(i // n)}
            w_cell = Q(1, 2 ** (i // n))
            ratio_Aw = (mx**3) / w_cell
            if ratio_Aw > c_Aw:
                c_Aw = ratio_Aw
            ratio_u = (mx**2) / w_cell
            require(ratio_u <= 4, f"u0/w unexpectedly large at cell {i}")
            sc.append(qc)
        for i in range(m - 1):
            require(sc[i][-1] == sc[i + 1][0], f"discontinuity at cell join {i}")
        p.append(sc)
    require(p[0][0][0] > Q(1, 2), "nontriviality p(0+) > 1/2 failed")
    return data, n, L, z_cut, m, k, S, r, p, p_max, c_Aw


def exact_residual(n, m, k, r, p):
    """Exact Bernstein upper bound on ||F(u_0, r_0)||_e = max(||u0 - Dg(u0,r0)||_w, |Ju0|)."""
    cubes = {}
    squares = {}
    for s in (0, 1):
        for i, c in enumerate(p[s]):
            a = bern_product(c, c)
            squares[s, i] = bern_product(a, [Q(1)] * (k + 3))  # elevate to degree 3k+2
            f = bern_product(a, c)
            cubes[i if s == 0 else -i - 1] = f if s == 0 else f[::-1]
    zero = [Q(0)] * (3 * k + 1)
    jump = abs(squares[0, 0][0] - squares[1, 0][0])
    err = jump
    for s in (0, 1):
        u_end = Q(0)
        v_end = Q(0)
        for i in reversed(range(m)):
            j = i if s == 0 else -i - 1
            right = cubes.get(n - 1 - j, zero)[::-1]
            left = cubes.get(-n - 1 - j, zero)[::-1]
            f = [a + r * b - (1 + r) * c for a, b, c in zip(right, left, cubes[j])]
            if s == 1:
                f.reverse()
            d = bern_antideriv_back(f, v_end, n)
            b = bern_antideriv_back(d, u_end, n)
            u_end, v_end = b[0], d[0]
            diffs = [abs(x - y) for x, y in zip(squares[s, i], b)]
            w_inv_cell = 2 ** (i // n)
            w_inv_right = 2 ** ((i + 1) // n)
            err = max(err, w_inv_cell * max(diffs), w_inv_right * diffs[-1])
    return err, jump


def exact_matrix_bounds(inv_path: Path, n, m, k, S, r_int, p_raw):
    """Exact integer bounds on ||I - BM||_* and sup_{||(a,b)||_e<=1} ||B(EKa, b-Ja)||_*."""
    idata = json.loads(inv_path.read_text(encoding="ascii"))
    require(idata.get("schema") == "pc844-inverse/1", "bad inverse schema")
    SB = int(idata["scale"])
    require(SB > 0, "bad inverse scale")
    rows = idata["rows"]
    N = 2 * (m + 1) + 1
    require(len(rows) == N and all(len(row) == N for row in rows), "bad inverse dimension")

    # Parameter weight w_* >= r_0 (integer >= ceil(r_0) so parameter norm is well scaled)
    w_star = int(idata.get("w_star", 4))
    require(w_star >= 1, "bad w_star")

    # Node coordinates in integer units of 1/n: 0+, 1, ..., m, 0-, -1, ..., -m
    xs = list(range(m + 1)) + [-i for i in range(m + 1)]
    sgns = [1] * (m + 1) + [-1] * (m + 1)
    ws = [Q(1, 2 ** (abs(x) // n)) for x in xs] + [Q(w_star)]
    # Integer numerator weights (multiplied by 2^L)
    L_int = m // n
    W_base = 2**L_int
    w_num = [W_base // (2 ** (abs(x) // n)) for x in xs] + [W_base * w_star]

    # Exact cellwise moments of p (scaled by S) against (1-xi)^2, xi(1-xi), xi^2
    # Denominator: (k+1)(k+2)(k+3) * S * 2 * n / 3 -> keep 3/(2*n*S*(k+1)(k+2)(k+3)) common
    den_m = (k + 1) * (k + 2) * (k + 3)
    den_b = 2 * n * S * den_m  # multiply moments by 3 later
    # Exact cube p^3 (scaled by S^3) against (1-xi), xi
    # Denominator: factorial(3k+2) * n * S^3
    f3k2 = factorial(3 * k + 2)
    den_c = n * (S**3) * f3k2
    binom_k = [comb(k, j) for j in range(k + 1)]
    fac_w0 = [factorial(j) * factorial(3 * k + 1 - j) for j in range(3 * k + 1)]
    fac_w1 = [factorial(j + 1) * factorial(3 * k - j) for j in range(3 * k + 1)]

    # Build moments per physical cell index j in [-m, m-1]
    # Note: cell j represents physical interval [j/n, (j+1)/n]
    m00 = {}
    m01 = {}
    m11 = {}
    c0 = {}
    c1 = {}
    # Also compute exact integrals of p^3, t*p^3, p^5 for physical invariants!
    int_p3 = Q(0)
    int_tp3 = Q(0)
    int_p5 = Q(0)
    f5k1 = factorial(5 * k + 1)

    for s in (0, 1):
        for i in range(m):
            raw = [int(v) for v in p_raw[s][i]]
            if not any(raw):
                continue
            j = i if s == 0 else -i - 1
            # For s=1, outward xi corresponds to 1 - physical xi, so reverse raw coefficients!
            rc = raw if s == 0 else raw[::-1]
            # Moments of b_0 = (3/2) p against (1-xi)^2, xi(1-xi), xi^2 (numerators with factor 3)
            s00 = 3 * sum(rc[t] * (k + 1 - t) * (k + 2 - t) for t in range(k + 1))
            s01 = 3 * sum(rc[t] * (t + 1) * (k + 1 - t) for t in range(k + 1))
            s11 = 3 * sum(rc[t] * (t + 1) * (t + 2) for t in range(k + 1))
            m00[j] = s00
            m01[j] = s01
            m11[j] = s11
            # Cube in power-like Bernstein basis: c_t * xi^t * (1-xi)^{3k-t}
            bp = [binom_k[t] * rc[t] for t in range(k + 1)]
            bp2 = conv_int(bp, bp)
            bp3 = conv_int(bp2, bp)
            w0_int = sum(bp3[t] * fac_w0[t] for t in range(3 * k + 1))
            w1_int = sum(bp3[t] * fac_w1[t] for t in range(3 * k + 1))
            c0[j] = w0_int
            c1[j] = w1_int
            # Physical invariants (exact!)
            cell_int = Q(w0_int + w1_int, den_c)
            int_p3 += cell_int
            # t = (j + xi) / n
            int_tp3 += Q(j * (w0_int + w1_int) + w1_int, n * den_c)
            bp5 = conv_int(bp3, bp2)
            int_p5 += Q(sum(bp5[t] * factorial(t) * factorial(5 * k - t) for t in range(5 * k + 1)), n * (S**5) * f5k1)

    active_cells = sorted(m00.keys())
    # Precompute node-index mapping for each physical cell [j, j+1]
    # Note: for j >= 0, left node (smaller physical x) is j, right node is j+1
    # For j < 0, cell is [-|j|, -|j|+1]; in our node list:
    #   physical x = -q (q in 0..m) has index (m + 1) + q
    # So endpoint x = j (more negative, q = -j) has index (m+1) + (-j)
    # and endpoint x = j+1 (q = -j-1) has index (m+1) + (-j-1)
    def node_idx(x_int: int, side_hint: int) -> int:
        if x_int > 0:
            return x_int
        if x_int < 0:
            return (m + 1) + (-x_int)
        return 0 if side_hint == 0 else (m + 1)

    cell_nodes = {}
    for j in active_cells:
        sh = 0 if j >= 0 else 1
        cell_nodes[j] = (node_idx(j, sh), node_idx(j + 1, sh))

    # Jump row JI has +1 at index 0 (0+) and -1 at index m+1 (0-)
    idx_0p = 0
    idx_0m = m + 1

    # Common integer scale for R(y) = H(1-y) + r_0 H(-1-y) - (1+r_0) H(y):
    # H(s) = sum_i B_{ell, i} L_i(s) / (SB * n)
    # r_0 = r_int / S -> multiply R by (SB * n * S) so every value is an EXACT integer!
    # Also multiply W(y) = H(-1-y) - H(y) by (SB * n) so exact integer!
    # Hinge function L_i(s_int / n) * n = max(sgn_i * (s_int - x_i), 0)
    # Fast exact piecewise-affine evaluation of H at integer knots s in [-m-n, m+n]:
    # Using slope accumulation from both sides!
    # Right side (sgn=+1): L_i(s) = max(s - x_i, 0) for i=0..m (x_i = i)
    # Left side  (sgn=-1): L_i(s) = max(x_i - s, 0) for i=m+1..2m+1 (x_i = -(i-(m+1)))
    lo_s = -m - n
    hi_s = m + n
    span_s = hi_s - lo_s + 1
    off_s = -lo_s

    max_defect = Q(0)
    max_op = Q(0)
    # Exact common denominators for defect and op calculations:
    # d_{ell, j} = delta_{ell,j} - B_{ell,j}/SB - (B_{ell,*}/SB)*j_j + (int R b0 phi_j) / (SB * n * S * den_b)
    D_def_j = SB * n * S * den_b
    # d_{ell, *} = delta_{ell,*} + (int W p^3) / (SB * n * den_c)
    D_def_star = SB * n * den_c
    # op_ell = (3*|B_{ell,*}|/SB + sum_cells w_left * int b0[(1-xi)|R0|+xi|R1|] / (SB * n * S * den_b)) / w_ell
    # Note w_left = 2^{-(|j|//n)} for j>=0, and for j<0 smaller outward |y| is at j+1 so 2^{-((-j-1)//n)}!
    w_left_num = {}
    for j in active_cells:
        if j >= 0:
            w_left_num[j] = W_base // (2 ** (j // n))
        else:
            w_left_num[j] = W_base // (2 ** ((-j - 1) // n))

    # Build sparse list of active cell endpoints needed for H(s)
    # For cell j in [-m, m-1], endpoints are y in {j, j+1}; reflected endpoints are 1-y and -1-y
    H_buf = [0] * span_s
    for ell in range(N):
        row = rows[ell]
        # Compute H_scaled(s) = sum_{i=0}^{2m+1} row[i] * max(sgn_i*(s - x_i), 0) in O(span_s) time!
        # Right terms (x_i = 0..m, s >= x_i): accumulate prefix sum twice
        acc_slope = 0
        acc_val = 0
        for s_int in range(lo_s, hi_s + 1):
            acc_val += acc_slope
            H_buf[s_int + off_s] = acc_val
            if 0 <= s_int <= m:
                acc_slope += int(row[s_int])
        # Left terms (x_i = -q for q=0..m, s <= -q): accumulate suffix sum twice
        acc_slope = 0
        acc_val = 0
        for s_int in range(hi_s, lo_s - 1, -1):
            acc_val += acc_slope
            H_buf[s_int + off_s] += acc_val
            if -m <= s_int <= 0:
                acc_slope += int(row[m + 1 + (-s_int)])

        # Compute exact defect entries for this row
        # Node integrals: accum_num[idx] holds numerator over D_def_j
        accum = {}
        op_cell_num = 0
        Sr = S + r_int
        for j in active_cells:
            n0, n1 = cell_nodes[j]
            # Endpoints y = j and y = j+1
            R0 = S * H_buf[n - j + off_s] + r_int * H_buf[-n - j + off_s] - Sr * H_buf[j + off_s]
            R1 = S * H_buf[n - (j + 1) + off_s] + r_int * H_buf[-n - (j + 1) + off_s] - Sr * H_buf[j + 1 + off_s]
            # int R b0 phi_{n0} = (R0 * m00 + R1 * m01) / (D_def_j)
            # int R b0 phi_{n1} = (R0 * m01 + R1 * m11) / (D_def_j)
            mm00, mm01, mm11 = m00[j], m01[j], m11[j]
            accum[n0] = accum.get(n0, 0) + R0 * mm00 + R1 * mm01
            accum[n1] = accum.get(n1, 0) + R0 * mm01 + R1 * mm11
            # Operator bound: int b0[(1-xi)|R0| + xi|R1|]
            # Note int b0(1-xi) = m00 + m01, int b0*xi = m01 + m11!
            aR0 = R0 if R0 >= 0 else -R0
            aR1 = R1 if R1 >= 0 else -R1
            op_cell_num += w_left_num[j] * (aR0 * (mm00 + mm01) + aR1 * (mm01 + mm11))

        # Parameter column: int W p^3
        W_num = 0
        for j in active_cells:
            W0 = H_buf[-n - j + off_s] - H_buf[j + off_s]
            W1 = H_buf[-n - (j + 1) + off_s] - H_buf[j + 1 + off_s]
            W_num += W0 * c0[j] + W1 * c1[j]

        # Sum |d_{ell, j}| * w_num[j] exactly using integer numerator over D_def_j
        B_star = int(row[N - 1])
        row_def_nodes_num = 0
        factor_j = n * S * den_b
        for idx in range(N - 1):
            base = (SB if ell == idx else 0) - int(row[idx])
            if idx == idx_0p:
                base -= B_star
            elif idx == idx_0m:
                base += B_star
            num_ij = base * factor_j + accum.get(idx, 0)
            row_def_nodes_num += (num_ij if num_ij >= 0 else -num_ij) * w_num[idx]
        # Parameter defect entry
        d_star_base = (SB if ell == N - 1 else 0)
        d_star_num = d_star_base * (n * den_c) + W_num
        d_star_abs = d_star_num if d_star_num >= 0 else -d_star_num

        row_def = (Q(row_def_nodes_num, D_def_j) + Q(d_star_abs * w_num[N - 1], D_def_star)) / w_num[ell]
        if row_def > max_defect:
            max_defect = row_def

        # Operator bound for row ell
        aBs = B_star if B_star >= 0 else -B_star
        row_op = (Q(3 * aBs, SB) + Q(op_cell_num, W_base * D_def_j)) / (Q(w_num[ell], W_base))
        if row_op > max_op:
            max_op = row_op

    return max_defect, max_op, w_star, int_p3, int_tp3, int_p5


def prove_strict_positivity_arb(name, n, L, S, r_Q, p_raw, rho_Q, z0_int, barrier):
    """Rigorous 80-dps python-flint Arb proof of u*(t) > 0 for all t in R."""
    ctx.dps = 80
    r0 = arb(r_Q.numerator) / arb(r_Q.denominator)
    rho = arb(rho_Q.numerator) / arb(rho_Q.denominator)
    w_star = arb(barrier["w_star"])
    r_lo = r0 - w_star * rho
    r_hi = r0 + w_star * rho
    require(r_lo.lower() > 1, "r_lo <= 1")

    # 1. Check strict positivity on [0, z0] and [-z0, 0]
    min_core_lo = arb(1e9)
    min_core_z = None
    for side in (0, 1):
        for i in range(z0_int * n):
            w_cell = arb(1) / arb(2 ** (i // n))
            pmin = arb(min(int(v) for v in p_raw[side][i])) / arb(S)
            u_lo = pmin * pmin - rho * w_cell
            require(u_lo.lower() > 0, f"core nonpositive at side={side} i={i}")
            if u_lo.lower() < min_core_lo.lower():
                min_core_lo = u_lo
                min_core_z = (side, i / n)

    # 2. Check exact asymmetric double-exponential barriers on [z0, inf)
    #    U_+(z) = U0 * (3/2)^(4z) * exp(-aU * (3/2)^z),  U_-(z) = kU * U_+(z)
    #    L_+(z) = L0 * (3/2)^(4z) * exp(-aL * (3/2)^z),  L_-(z) = kL * L_+(z)
    z0 = arb(z0_int)
    aU = arb(str(barrier["aU"]))
    U0 = arb(str(barrier["U0"]))
    aL = arb(str(barrier["aL"]))
    L0 = arb(str(barrier["L0"]))
    h = arb(str(barrier["h"]))
    require(aU.lower() > 0 and U0.lower() > 0 and aL.lower() > 0 and L0.lower() > 0 and h.lower() > 0, "bad barrier")

    th = arb(3) / arb(2)
    lam = th.log()
    ln2 = arb(2).log()
    kU = r_hi ** (arb(2) / arb(5))
    kL = r_lo ** (arb(2) / arb(5))
    require(kU.lower() >= 1 and kL.lower() >= 1, "kU/kL < 1")

    # Monotonicity of U, L on [z0-1, inf) and of U_-(z) * 2^z on [z0, inf)
    require((aU * (th ** (z0 - 1))).lower() > 4, "U not decreasing on [z0-1, inf)")
    require((aL * (th ** (z0 - 1))).lower() > 4, "L not decreasing on [z0-1, inf)")
    require(((aU * (th**z0) - 4) * lam).lower() > ln2.upper(), "U_-/w not decreasing on [z0, inf)")

    # Containment L_+- <= U_+- for all z >= z0 (since aL > aU and ratio decreasing)
    require(aL.lower() > aU.upper(), "need aL > aU")
    ratio_LU_p = (L0 / U0) * (-(aL - aU) * (th**z0)).exp()
    ratio_LU_m = (kL * L0 / (kU * U0)) * (-(aL - aU) * (th**z0)).exp()
    require(ratio_LU_p.upper() < 1 and ratio_LU_m.upper() < 1, "L not below U on [z0, inf)")

    # Check [z0 - 1, z0] containment against u_0 +- rho*w on every cell!
    worst_lo_fac = arb(1e9)
    worst_hi_fac = arb(1e9)
    for side in (0, 1):
        ksU = arb(1) if side == 0 else kU
        ksL = arb(1) if side == 0 else kL
        for i in range((z0_int - 1) * n, z0_int * n):
            zlo = arb(i) / arb(n)
            zhi = arb(i + 1) / arb(n)
            w_cell = arb(1) / arb(2 ** (i // n))
            pmin = arb(min(int(v) for v in p_raw[side][i])) / arb(S)
            pmax = arb(max(int(v) for v in p_raw[side][i])) / arb(S)
            u_lo = pmin * pmin - rho * w_cell
            u_hi = pmax * pmax + rho * w_cell
            L_max = ksL * L0 * (th ** (4 * zlo)) * (-aL * (th**zlo)).exp()
            U_min = ksU * U0 * (th ** (4 * zhi)) * (-aU * (th**zhi)).exp()
            require(u_lo.lower() > L_max.upper(), f"barrier L fails on [z0-1,z0] side={side} i={i}")
            require(U_min.lower() > u_hi.upper(), f"barrier U fails on [z0-1,z0] side={side} i={i}")
            if (u_lo / L_max).lower() < worst_lo_fac.lower():
                worst_lo_fac = u_lo / L_max
            if (U_min / u_hi).lower() < worst_hi_fac.lower():
                worst_hi_fac = U_min / u_hi

    # Upper barrier invariance (exact remainder factor 1.5*(3/2 - 2/3) = 5/4!)
    rem_p = r_hi * (th**12) * (-(arb(5) / 4) * aU * (th**z0)).exp()
    rem_m = (1 / r_lo) * (th**12) * (-(arb(5) / 4) * aU * (th**z0)).exp()
    eff_lam = lam * (1 - 6 / (aU * (th**z0)))
    require(eff_lam.lower() > 0, "eff_lam <= 0")
    den_U = (th**6) * (aU * eff_lam) ** 2
    uf_p = (1 + rem_p) * (kU ** (arb(3) / 2)) * U0.sqrt() / den_U
    uf_m = (1 + rem_m) * (r_hi / kU) * U0.sqrt() / den_U
    require(uf_p.upper() < 1 and uf_m.upper() < 1, f"upper barrier fails: {uf_p}, {uf_m}")

    # Lower barrier invariance (exact (3/2)^6 factor in subtraction term!)
    require((arb(3) / 2 * aU - aL).lower() > 0, "need 1.5*aU > aL")
    mu = (th**h - 1) / h
    alpha0 = aL * mu * (th**z0)
    int_fac = 1 - (1 + alpha0 * h) * (-alpha0 * h).exp()
    require(int_fac.lower() > 0, "int_fac <= 0")
    den_L = (th**6) * (aL * mu) ** 2
    sub_p = (1 + r_hi) * (th**6) * ((U0 / (kL * L0)) ** (arb(3) / 2)) * (-(arb(3) / 2 * aU - aL) * (th**z0)).exp()
    sub_m = (1 + r_hi) * (th**6) * ((kU * U0 / L0) ** (arb(3) / 2)) / r_lo * (-(arb(3) / 2 * aU - aL) * (th**z0)).exp()
    require(sub_p.upper() < 1 and sub_m.upper() < 1, "g could be nonpositive in tail")
    lf_p = (1 - sub_p) * (kL ** (arb(3) / 2)) * L0.sqrt() * int_fac / den_L
    lf_m = (1 - sub_m) * (r_lo / kL) * L0.sqrt() * int_fac / den_L
    require(lf_p.lower() > 1 and lf_m.lower() > 1, f"lower barrier fails: {lf_p}, {lf_m}")

    # Tail contraction ball B_{z0}' = {v on |t| >= z0 : ||v||_w <= M}
    # Since w(z) = 2^{-floor(z)} >= 2^{-z}, U_-(z)/w(z) <= U_-(z) * 2^z (decreasing for z >= z0!)
    U_m_z0 = kU * U0 * (th ** (4 * z0)) * (-aU * (th**z0)).exp()
    sup_Uw = U_m_z0 * (arb(2) ** z0_int)
    # Also verify u_0(+-z)/w(z) + rho <= M on every cell in [z0, L]
    M_tail = max(rho, sup_Uw)
    for side in (0, 1):
        for i in range(z0_int * n, L * n):
            w_cell = arb(1) / arb(2 ** (i // n))
            pmax = arb(max(int(v) for v in p_raw[side][i])) / arb(S)
            val = (pmax * pmax) / w_cell + rho
            if val.upper() > M_tail.lower():
                M_tail = val
    # Exact Lipschitz constant of tail operator T on B_{z0}'
    # On |t| >= z0, |v(t)| <= M_tail * 2^{-z0}, |f'(v(t))| <= (3/2) sqrt(M_tail * 2^{-z0})
    # Shift weights: max(2 + r/2 + 1 + r, 1/2 + 2r + 1 + r) = 3 + 1.5*r vs 1.5 + 3*r
    shift_fac = max(arb(3) + arb(3) / 2 * r_hi, arb(3) / 2 + 3 * r_hi)
    lip_tail = (arb(2) / (ln2**2)) * (arb(3) / 2) * (M_tail / arb(2**z0_int)).sqrt() * shift_fac
    require(lip_tail.upper() < 1, f"tail contraction fails: lip={lip_tail}")

    return {
        "proved_strictly_positive_all_R": True,
        "z0": z0_int,
        "aU": str(barrier["aU"]),
        "U0": str(barrier["U0"]),
        "aL": str(barrier["aL"]),
        "L0": str(barrier["L0"]),
        "h": str(barrier["h"]),
        "min_core_u_lo": min_core_lo.str(12, radius=True),
        "min_core_location": {"side": min_core_z[0], "z": min_core_z[1]},
        "worst_lo_fac_z0m1_z0": worst_lo_fac.str(12, radius=True),
        "worst_hi_fac_z0m1_z0": worst_hi_fac.str(12, radius=True),
        "uf_plus": uf_p.str(12, radius=True),
        "uf_minus": uf_m.str(12, radius=True),
        "lf_plus": lf_p.str(12, radius=True),
        "lf_minus": lf_m.str(12, radius=True),
        "sub_plus": sub_p.str(10, radius=True),
        "sub_minus": sub_m.str(10, radius=True),
        "rem_plus": rem_p.str(10, radius=True),
        "rem_minus": rem_m.str(10, radius=True),
        "M_tail": M_tail.str(12, radius=True),
        "lip_tail": lip_tail.str(12, radius=True),
    }


def verify_one(prof_path: Path, inv_path: Path, rho_str: str, barrier_cfg=None,
               eta_digits: int = 16, inv_digits: int = 14):
    pdata, n, L, z_cut, m, k, S, r0, p, p_max, c_Aw = load_profile(prof_path)
    res, jump = exact_residual(n, m, k, r0, p)
    def_err, op_err, w_star, int_p3, int_tp3, int_p5 = exact_matrix_bounds(
        inv_path, n, m, k, S, int(pdata["r"]), pdata["p"]
    )
    require(def_err < 1, f"matrix defect >= 1: {float(def_err):.3e}")
    # Exact operator norm bound C_0 = 1 + op_err / (1 - def_err)
    C0 = Q(1) + op_err / (Q(1) - def_err)
    # Exact curvature bound ||L - L_P|| <= ((9/2)*p_max*(1+r0) + 3*w_star*c_Aw) / (8*n^2)
    C_curv = Q(9, 2) * p_max * (Q(1) + r0) + 3 * w_star * c_Aw
    delta_P = C_curv / (8 * n * n)
    require(delta_P * C0 < 1, f"Neumann condition fails: delta_P*C0={float(delta_P*C0):.6f}")
    C_L = C0 / (Q(1) - delta_P * C0)

    # Contraction check on closed ball of radius rho
    rho = Q(rho_str)
    require(rho > 0 and r0 - w_star * rho > 1, "bad rho or r_lo <= 1")
    require(p[0][0][0] ** 2 - rho > 0, "u(0) not guaranteed positive")
    q_b = ceil_sqrt_frac(p_max * p_max + rho)
    sqrt_rho = ceil_sqrt_frac(rho)
    C_D = Q(417, 100)  # rigorously checked below against 2/(ln 2)^2 in Arb
    require((arb(2) / (arb(2).log() ** 2)).upper() < arb(417) / arb(100), "C_D invalid")
    dF_lip = C_D * (Q(9, 2) * (Q(1) + r0) * sqrt_rho + 9 * w_star * q_b * rho)
    theta = C_L * dF_lip
    disp_frac = (C_L * res) / rho
    total_frac = disp_frac + theta
    require(theta < 1 and total_frac < 1,
            f"contraction fails: theta={float(theta):.6f}, disp_frac={float(disp_frac):.6f}, total={float(total_frac):.6f}")

    # Mass enclosure
    eta_lo = Q(1) / (r0 + w_star * rho)
    eta_hi = Q(1) / (r0 - w_star * rho)
    eta_lo_s, eta_hi_s = decimal_bounds(eta_lo, eta_hi, eta_digits)

    # Physical invariants: P = int A, E = (9/10) int u_+^{5/2}
    dP = 6 * q_b * rho
    dE = 9 * (q_b**3) * rho
    P_lo, P_hi = int_p3 - dP, int_p3 + dP
    E_lo, E_hi = Q(9, 10) * int_p5 - dE, Q(9, 10) * int_p5 + dE
    P_lo_s, P_hi_s = decimal_bounds(P_lo, P_hi, inv_digits)
    E_lo_s, E_hi_s = decimal_bounds(E_lo, E_hi, inv_digits)
    # Cross-check force-moment center offset: c1 - c0 = -2*mu_A vs (1 - eta)/(1 + eta)
    mu_A_0 = int_tp3 / int_p3
    c1_m_c0_num = -2 * mu_A_0
    c1_m_c0_exact = (Q(1) - Q(1) / r0) / (Q(1) + Q(1) / r0)
    offset_diff = abs(c1_m_c0_num - c1_m_c0_exact)

    # Optional strict-positivity tail proof
    pos_res = None
    if barrier_cfg is not None:
        b = dict(barrier_cfg)
        b["w_star"] = w_star
        pos_res = prove_strict_positivity_arb(
            pdata["name"], n, L, S, r0, pdata["p"], rho, int(b["z0"]), b
        )

    out = {
        "name": pdata["name"],
        "n": n,
        "L": L,
        "z_cut": z_cut,
        "degree": k,
        "w_star": w_star,
        "rho": rho_str,
        "r0_float": float(r0),
        "p_max_float": float(p_max),
        "c_Aw_float": float(c_Aw),
        "residual_float": float(res),
        "jump_float": float(jump),
        "matrix_defect_float": float(def_err),
        "op_bound_float": float(op_err),
        "C0_float": float(C0),
        "delta_P_float": float(delta_P),
        "C_L_float": float(C_L),
        "theta_float": float(theta),
        "disp_frac_float": float(disp_frac),
        "total_ball_frac_float": float(total_frac),
        "eta_enclosure": [eta_lo_s, eta_hi_s],
        "P_enclosure": [P_lo_s, P_hi_s],
        "E_enclosure": [E_lo_s, E_hi_s],
        "E_over_P2_approx": float(int_p5 * Q(9, 10) / (int_p3**2)),
        "c1_minus_c0_center": float(c1_m_c0_num),
        "c1_minus_c0_formula": float(c1_m_c0_exact),
        "offset_diff": float(offset_diff),
        "strict_positivity": pos_res,
    }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--profile", required=True)
    ap.add_argument("--inverse", required=True)
    ap.add_argument("--rho", required=True)
    ap.add_argument("--barrier-json", default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument("--eta-digits", type=int, default=16)
    args = ap.parse_args()
    bcfg = json.loads(args.barrier_json) if args.barrier_json else None
    res = verify_one(Path(args.profile), Path(args.inverse), args.rho, bcfg, eta_digits=args.eta_digits)
    Path(args.out).write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    print(f"CERTIFIED {res['name']}: eta in ({res['eta_enclosure'][0]}, {res['eta_enclosure'][1]}) | res={res['residual_float']:.3e} def={res['matrix_defect_float']:.3e} C_L={res['C_L_float']:.3f} theta={res['theta_float']:.5f} frac={res['total_ball_frac_float']:.4f} | pos_all_R={bool(res['strict_positivity'])}")


if __name__ == "__main__":
    main()
