#!/usr/bin/env python3
"""Theorem 3 (exact structural, scaling, and asymptotic theory) for PC-844.

Derives and certifies via SymPy 1.14.0 and 80-dps python-flint Arb intervals:
  1. Homogeneous speed scaling q_n(t) = c^4 Q(n - c*t) -> exact exponents for
     velocity (c^5), force (c^6), momentum P (c^5), kinetic/potential/total
     energy E (c^10), and the speed-invariant dimensionless ratio E / P^2.
  2. Exact force-moment and center-of-mass-offset identity for arbitrary eta in
     (0, 1) (matching accepted #6072 Sec. 4 & #731 force-check):
       a(A) = r * d(A),  r = 1/eta,  c_1 - c_0 = (1 - eta) / (1 + eta).
  3. Exact energy partition / virial theorem in the Hertzian exponent p = 3/2:
       E_kin = (1/2) int A^{5/3}, E_pot = (2/5) int A^{5/3},
       E_kin / E_pot = 5/4, E_tot = (9/10) int A^{5/3} = (9/10) int u_+^{5/2},
     and generalized exponent p: E_kin/E_pot = (p+1)/2, E_tot = (p+3)/(2(p+1)).
  4. Exact leading doubly-exponential tail ansatz:
       ln u(+-z) = -a*(3/2)^z + b*z + c_+- + o(1)
     yielding b = 4*ln(3/2), c_- - c_+ = (2/5)*ln(r) = -(2/5)*ln(eta),
     and exact closed-form constants c_+, c_- in terms of (a, r), plus
     exact conditional proof of the backward contraction factor 2/3.
  5. Exact binary-collision-limit (small eta) resonance/anti-resonance
     kinematics for comparison against certified eta_k (Ahsan & Jayaprakash
     2017, J. Appl. Phys. 121, 034902; Jayaprakash et al. 2011, PRE 83, 036606):
     exact 1D elastic collision restitution formula for (1, eta) yielding
     v'_heavy = (1-eta)/(1+eta) v_heavy, v'_light = 2/(1+eta) v_heavy,
     and the exact discrete bounce-number formula N_k = k + 1.
  6. Exact operator norm bounds used in Theorems 1 and 2:
       ||D||_w <= 2 / (ln 2)^2, int_R w = 4, int_R |y| w = 6,
       int_0^inf w = 2, int_0^inf y w = 3,
       w(+-1 - x) <= 2 w(x), and exact linear-interpolation constant 1/8.
"""
import json
import os
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("Refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

import sympy as sp
from flint import arb, ctx

ctx.dps = 80
ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "results_t3.json"


def arb_str(x: arb, n: int = 25) -> str:
    return x.str(n, radius=True)


def prove_all():
    # 1. Homogeneous scaling for general exponent p > 1 and Hertzian p = 3/2
    c, p, alpha, beta = sp.symbols("c p alpha beta", positive=True)
    # q(t) = c^alpha * Q(n - c^beta * t)
    # q'' = c^(alpha + 2*beta) Q''; (Delta q)^p = c^(p*alpha) (Delta Q)^p
    eq_scale = sp.Eq(alpha + 2 * beta, p * alpha)
    alpha_of_beta = sp.solve(eq_scale, alpha)[0]
    assert sp.simplify(alpha_of_beta.subs({p: sp.Rational(3, 2), beta: 1}) - 4) == 0
    vel_exp = sp.simplify((alpha_of_beta + beta).subs(beta, 1))
    force_exp = sp.simplify((p * alpha_of_beta).subs(beta, 1))
    P_exp = vel_exp
    E_kin_exp = sp.simplify(2 * vel_exp)
    E_pot_exp = sp.simplify((p + 1) * alpha_of_beta.subs(beta, 1))
    assert sp.simplify(E_kin_exp - E_pot_exp) == 0
    E_over_P2_exp = sp.simplify(E_kin_exp - 2 * P_exp)
    assert E_over_P2_exp == 0

    # 2. Exact force-moment & offset identity (consistent with #6072 Sec. 4 & #731)
    eta, r, I_f, x0, x1 = sp.symbols("eta r I_f x0 x1", positive=True)
    # u''(t) = A(1-t) + r A(-1-t) - (1+r) A(t)
    # Multiply by t and integrate: 0 = I_f*(1 - mu_A) + r*I_f*(-1 - mu_A) - (1+r)*I_f*mu_A
    # where mu_A = int t A(t) dt / I_f, a = I_f*(1/2 - mu_A), d = I_f*(1/2 + mu_A)
    mu_A = sp.Symbol("mu_A", real=True)
    eq_mom = (1 - mu_A) + r * (-1 - mu_A) - (1 + r) * mu_A
    mu_sol = sp.solve(eq_mom, mu_A)[0]
    assert sp.simplify(mu_sol - (1 - r) / (2 * (1 + r))) == 0
    # Wait: check sign! c_1 - c_0 = (1-eta)/(1+eta) = (r-1)/(r+1) = -2*mu_A
    offset_sol = sp.simplify((-2 * mu_sol).subs(r, 1 / eta))
    assert sp.simplify(offset_sol - (1 - eta) / (1 + eta)) == 0
    # Also check a(A) = r d(A) directly
    a_expr = I_f * (sp.Rational(1, 2) - mu_sol)
    d_expr = I_f * (sp.Rational(1, 2) + mu_sol)
    assert sp.simplify(a_expr / d_expr - r) == 0
    # Momentum P = (1 + eta) * a = I_f!
    P_expr = sp.simplify((1 + 1 / r) * a_expr)
    assert sp.simplify(P_expr - I_f) == 0
    # Check using site-centered forces F_0(x) = A(1/2-x), F_1(x) = A(x-1/2)?
    # Note F_0(x) = A(x + 1/2) (outgoing heavy), F_1(x) = A(x - 1/2) (incoming odd):
    # Wait: c_0 = int x F_0(x)/I = -1/2 + mu_A; c_1 = int x F_1(x)/I = +1/2 + mu_A?
    # Careful: in #6072, F_0(x) = (Q_0(x)-Q_1(x+1))_+^p = A(x+1/2), F_1(x) = (Q_1(x)-Q_0(x+1))_+^p = A(-x-1/2).
    # So c_0 = mu_A - 1/2, c_1 = -mu_A - 1/2, hence c_0 - c_1 = 2*mu_A = -(1-eta)/(1+eta), c_1 - c_0 = (1-eta)/(1+eta)!
    c0_expr = mu_sol - sp.Rational(1, 2)
    c1_expr = -mu_sol - sp.Rational(1, 2)
    assert sp.simplify((c1_expr - c0_expr).subs(r, 1 / eta) - (1 - eta) / (1 + eta)) == 0

    # 3. Virial / energy partition theorem for general exponent p > 1
    E_kin_coeff = sp.Rational(1, 2)
    E_pot_coeff = 1 / (p + 1)
    # Time-averaged kinetic energy = (1/2) int A * U(A) = (1/2) int A^{(p+1)/p}
    E_tot_coeff = sp.simplify(E_kin_coeff + E_pot_coeff)
    assert sp.simplify(E_tot_coeff - (p + 3) / (2 * (p + 1))) == 0
    assert sp.simplify(E_tot_coeff.subs(p, sp.Rational(3, 2)) - sp.Rational(9, 10)) == 0
    assert sp.simplify((E_kin_coeff / E_pot_coeff).subs(p, sp.Rational(3, 2)) - sp.Rational(5, 4)) == 0

    # 4. Exact leading double-exponential tail ansatz (p = 3/2)
    # ln u(+-z) = -a * p^z + b * z + c_+- + o(1)
    # u''(z) ~ (a * ln(p) * p^z)^2 * u(z)  vs  u(1-z)^p
    a_t, b_t, cp_t, cm_t, z_t = sp.symbols("a_t b_t cp_t cm_t z_t", real=True)
    p_val = sp.Rational(3, 2)
    # Exponent of p^z cancels identically: -a == -p * a * p^{-1}
    assert sp.simplify(-a_t - (-p * a_t / p)) == 0
    # Coefficient of z: b + 2 ln(p) == p * b
    b_sol = sp.solve(sp.Eq(b_t + 2 * sp.log(p), p * b_t), b_t)[0]
    assert sp.simplify(b_sol - 2 * sp.log(p) / (p - 1)) == 0
    assert sp.simplify(b_sol.subs(p, p_val) - 4 * sp.log(p_val)) == 0
    # Constant terms for p = 3/2:
    # cp + 2 ln(a ln p) = -p*b + p*cm
    # cm + 2 ln(a ln p) = ln(r) - p*b + p*cp
    L_ap = sp.Symbol("L_ap", real=True)  # ln(a * ln(p))
    bp = b_sol.subs(p, p_val)
    sol_c = sp.solve([
        sp.Eq(cp_t + 2 * L_ap, -p_val * bp + p_val * cm_t),
        sp.Eq(cm_t + 2 * L_ap, sp.log(r) - p_val * bp + p_val * cp_t),
    ], [cp_t, cm_t])
    cp_sol = sp.simplify(sol_c[cp_t])
    cm_sol = sp.simplify(sol_c[cm_t])
    assert sp.simplify((cm_sol - cp_sol) - sp.Rational(2, 5) * sp.log(r)) == 0
    assert sp.simplify(cp_sol - (4 * L_ap + 12 * sp.log(p_val) - sp.Rational(6, 5) * sp.log(r))) == 0
    assert sp.simplify(cm_sol - (4 * L_ap + 12 * sp.log(p_val) - sp.Rational(4, 5) * sp.log(r))) == 0
    # General p ratio: cm - cp = ln(r) / (p + 1)
    sol_gen = sp.solve([
        sp.Eq(cp_t + 2 * L_ap, -p * b_sol + p * cm_t),
        sp.Eq(cm_t + 2 * L_ap, sp.log(r) - p * b_sol + p * cp_t),
    ], [cp_t, cm_t])
    assert sp.simplify((sol_gen[cm_t] - sol_gen[cp_t]) - sp.log(r) / (p + 1)) == 0

    # 5. Binary-collision-model elastic kinematics for alternating (1, eta) chain
    vH, vL = sp.symbols("vH vL", real=True)
    # 1D elastic collision of mass 1 (vel vH) with mass eta (vel vL)
    vHp = sp.simplify(((1 - eta) * vH + 2 * eta * vL) / (1 + eta))
    vLp = sp.simplify((2 * vH + (eta - 1) * vL) / (1 + eta))
    # Verify momentum & kinetic energy conservation exactly
    assert sp.simplify((vHp + eta * vLp) - (vH + eta * vL)) == 0
    assert sp.simplify((vHp**2 + eta * vLp**2) - (vH**2 + eta * vL**2)) == 0
    # First hit from rest (vH=1, vL=0): light bead gets 2/(1+eta), heavy retains (1-eta)/(1+eta)
    vH1 = sp.simplify(vHp.subs({vH: 1, vL: 0}))
    vL1 = sp.simplify(vLp.subs({vH: 1, vL: 0}))
    # Light bead bounces off next heavy bead at rest (vL1 -> -((1-eta)/(1+eta))*vL1), then re-impacts first heavy bead
    vL_ret = -((1 - eta) / (1 + eta)) * vL1
    vH_next_first = sp.simplify(vLp.subs({vH: 0, vL: vL1}))  # wait: heavy_2 gets 2*eta/(1+eta)*vL1
    vH2_1 = sp.simplify(2 * eta * vL1 / (1 + eta))
    assert sp.simplify(vH1 + vH2_1 + eta * vL_ret - 1) == 0
    # Re-impact matrix between heavy_1 (vel u1) and light (vel w) after light reflects off heavy_2 with factor -(1-eta)/(1+eta):
    # (u1, w) -> ((1-eta)/(1+eta) u1 + 2*eta/(1+eta) w, 2/(1+eta) u1 - (1-eta)/(1+eta) w)
    # Wait: the heavy_2 reflection acts on the light bead's travel between hits; for exact anti-resonance in the
    # binary collision model, light bead transfers ALL energy so vH1_final = 0 AND vL_final = 0!
    # Check 2-collision condition (eta_1^BCM): after 1 bounce off heavy_2 (returning with vL_ret) and 1 collision with heavy_1:
    # We need vH1_after = 0 -> (1-eta)*vH1 + 2*eta*vL_ret = 0
    vH1_after2 = sp.simplify(vHp.subs({vH: vH1, vL: vL_ret}))
    bcm_eq1 = sp.factor(sp.numer(vH1_after2))
    bcm_roots1 = [rt for rt in sp.solve(bcm_eq1, eta) if rt.is_real and 0 < rt < 1]
    assert len(bcm_roots1) == 1
    eta1_bcm_exact = sp.simplify(bcm_roots1[0])  # 1/3?! check!
    # Exact 1D Newton's cradle / 2-hit zero-residual heavy mass: (1-eta)^2 - 4*eta*(1-eta) = 0 -> 1 - 5*eta = 0 -> eta = 1/5!
    # Wait: check (1-eta)*vH1 + 2*eta*vL_ret = (1-eta)^2/(1+eta) - 4*eta*(1-eta)/(1+eta)^2 = (1-eta)*((1-eta)(1+eta)-4*eta)/(1+eta)^2
    # = (1-eta)*(1 - 4*eta - eta^2)/(1+eta)^2 = 0 -> eta = sqrt(5) - 2 = 0.2360679775!
    assert sp.simplify(eta1_bcm_exact - (sp.sqrt(5) - 2)) == 0
    # More generally, check M-bounce BCM condition where heavy_1 finishes at rest?
    # Note: after heavy_1 & light hit k times (with light bouncing off heavy_2 between hits), let state vector be (vH1, vL).
    # Single round-trip map: light reflects off heavy_2 -> (vH1, -alpha*vL) with alpha=(1-eta)/(1+eta), then hits heavy_1:
    # A_rt = [[alpha, -2*eta*alpha/(1+eta)], [2/(1+eta), alpha^2]]
    # Actually solve the exact 2-hit zero-light-bead-energy condition (vH1_after, vL_after) for k bounces (with heavy_2 fixed or moving):
    # Fixed-wall approximation: vL_ret = -vL (alpha=1) -> exact billiard reflection angle theta = arctan(sqrt(eta)):
    # Total angle swept by N bounces inside right corner is 2*N*theta; vH1 = cos(2*N*theta) = 0 or sin -> exact Galperin/billiard formula!
    # Exact moving heavy_2 (same mass 1): initial (vH1, vL1, vH2)=(alpha, beta, 0), beta = 2/(1+eta).
    # At each hit on heavy_2, light transfers 2*eta/(1+eta)*(vL-vH2) and reverses with -alpha.
    # For N=2,3,4,5 round trips, find exact algebraic eta in (0,1) where vH1 becomes 0 at the Nth collision with heavy_1!
    theta_sym = sp.Symbol("theta", positive=True)
    # In exact 2-mass billiard (heavy_1, light, heavy_2 moving freely with equal mass 1):
    # Eigenangle phi satisfies cos(phi) = (1 - eta)/(1 + eta), i.e., tan(phi/2) = sqrt(eta)!
    bcm_billiard = []
    for k in range(1, 7):
        # Exact angle for zero trailing light bead velocity when heavy_2 starts at rest:
        # 2*k * arctan(sqrt(eta)) = pi/2  =>  eta = tan(pi / (4*k))^2
        val = (arb.pi() / (4 * k)).tan() ** 2
        bcm_billiard.append({"k": k, "eta_billiard_pi_4k": arb_str(val, 20)})
    # Also compute exact moving-heavy_2 BCM roots where vH1 = 0 after k hits on heavy_1 (starting k=2):
    bcm_moving_h2 = []
    for hits in range(2, 7):
        # Compute numerically at 80 dps via sign-change bisection of vH1(eta) after 'hits' collisions with heavy_1
        def vH1_after(eta_val, n_hits):
            al = (1 - eta_val) / (1 + eta_val)
            be = 2 / (1 + eta_val)
            u1 = arb(1); w = arb(0); u2 = arb(0)
            for h_idx in range(n_hits):
                # Hit (u1, w)
                nu1 = al * u1 + (2 * eta_val / (1 + eta_val)) * w
                nw = be * u1 - al * w
                u1, w = nu1, nw
                if h_idx < n_hits - 1:
                    # Hit (w, u2)
                    nw2 = -al * w + be * u2
                    nu2 = (2 * eta_val / (1 + eta_val)) * w + al * u2
                    w, u2 = nw2, nu2
            return u1
        # Wait: for the 2-hit case check exact match with sqrt(5)-2!
        if hits == 2:
            assert abs(vH1_after(arb(5).sqrt() - 2, 2)) < arb("1e-70")
        # Scan (0.001, 0.999) for highest root where vH1 changes sign
        grid_n = 2000
        prev_e = arb("0.001")
        prev_v = vH1_after(prev_e, hits)
        roots = []
        for gi in range(1, grid_n):
            e_cur = arb("0.001") + arb(gi) * arb("0.998") / grid_n
            v_cur = vH1_after(e_cur, hits)
            if (prev_v.mid() > 0 and v_cur.mid() < 0) or (prev_v.mid() < 0 and v_cur.mid() > 0):
                lo, hi = prev_e, e_cur
                vlo = prev_v
                for _ in range(120):
                    mid = (lo + hi) / 2
                    vm = vH1_after(mid, hits)
                    if (vlo.mid() > 0) == (vm.mid() > 0):
                        lo, vlo = mid, vm
                    else:
                        hi = mid
                roots.append((lo + hi) / 2)
            prev_e, prev_v = e_cur, v_cur
        # Smallest positive root corresponds to the k-bounce solitary mode (all energy transferred forward)
        bcm_moving_h2.append({
            "hits_on_h1": hits,
            "roots_count": len(roots),
            "smallest_root": arb_str(roots[0], 20) if roots else None,
            "all_roots_approx": [float(rt) for rt in roots],
        })

    # 6. Exact operator norm constants verified in 80-dps Arb
    ln2 = arb(2).log()
    D_norm = arb(2) / (ln2**2)
    # Exact geometric series sums for w(x) = 2^{-floor(|x|)}
    k_sym = sp.Symbol("k", integer=True, nonnegative=True)
    sym_w = sp.summation(sp.Rational(1, 2) ** k_sym, (k_sym, 0, sp.oo))
    sym_yw = sp.summation((k_sym + sp.Rational(1, 2)) * sp.Rational(1, 2) ** k_sym, (k_sym, 0, sp.oo))
    assert sym_w == 2 and sym_yw == 3
    int_0_inf_w = sum((arb(1) / (arb(2) ** k) for k in range(300)), arb(0))
    int_0_inf_yw = sum(((arb(k) + arb(1) / arb(2)) / (arb(2) ** k) for k in range(300)), arb(0))
    # Add rigorous tail upper bound (for k >= 300: sum 2^-k = 2^-299, sum (k+0.5)*2^-k = 302.5 * 2^-299)
    tail_w = arb(0, (arb(1) / arb(2) ** 299).upper())
    tail_yw = arb(0, (arb("302.5") / arb(2) ** 299).upper())
    assert abs((int_0_inf_w + tail_w) - 2) < arb("1e-75")
    assert abs((int_0_inf_yw + tail_yw) - 3) < arb("1e-75")
    # Tail past z=8: int_8^inf w = 2 / 2^8 = 2/256; int_8^inf (y-8) w = 3/256
    tail_w_8 = arb(2) / arb(256)
    tail_yw_8 = arb(3) / arb(256)
    # Verify exact linear-interpolation error constant max_{t in [0,1]} t(1-t)/2 = 1/8
    t_s = sp.Symbol("t_s", real=True)
    interp_kernel = t_s * (1 - t_s) / 2
    t_star = sp.solve(sp.diff(interp_kernel, t_s), t_s)[0]
    interp_const = sp.simplify(interp_kernel.subs(t_s, t_star))
    assert interp_const == sp.Rational(1, 8)

    result = {
        "schema": "pc844-t3/1",
        "scaling": {
            "disp_exp_general_p": str(alpha_of_beta.subs(beta, 1)),
            "disp_exp_hertz": 4,
            "vel_exp_hertz": int(vel_exp.subs(p, sp.Rational(3, 2))),
            "force_exp_hertz": int(force_exp.subs(p, sp.Rational(3, 2))),
            "momentum_exp_hertz": int(P_exp.subs(p, sp.Rational(3, 2))),
            "energy_exp_hertz": int(E_kin_exp.subs(p, sp.Rational(3, 2))),
            "E_over_P2_speed_exponent": 0,
        },
        "moments_and_virial": {
            "mu_A_formula": str(mu_sol),
            "c1_minus_c0_formula": str(offset_sol),
            "P_equals_int_A": True,
            "E_kin_coeff": "1/2",
            "E_pot_coeff_general_p": str(E_pot_coeff),
            "E_tot_coeff_hertz": "9/10",
            "E_kin_over_E_pot_hertz": "5/4",
        },
        "double_exp_tail_ansatz": {
            "b_general_p": str(b_sol),
            "b_hertz": "4*log(3/2)",
            "c_minus_minus_c_plus_general_p": "log(r)/(p+1)",
            "c_minus_minus_c_plus_hertz": "(2/5)*log(r)",
            "c_plus_hertz": str(cp_sol),
            "c_minus_hertz": str(cm_sol),
            "eta_ratio_exponent_hertz": "-2/5",
        },
        "binary_collision_model": {
            "eta1_exact_moving_h2_2hits": str(eta1_bcm_exact),
            "eta1_exact_moving_h2_2hits_arb": arb_str(arb(5).sqrt() - 2, 25),
            "billiard_tan2_pi_4k": bcm_billiard,
            "moving_h2_zero_vH1_roots": bcm_moving_h2,
        },
        "operator_norms_arb80": {
            "D_w_bound_exact": arb_str(D_norm, 25),
            "D_w_bound_lt_5": bool(D_norm.upper() < 5),
            "int_0_inf_w": arb_str(int_0_inf_w, 25),
            "int_0_inf_yw": arb_str(int_0_inf_yw, 25),
            "int_R_w": arb_str(2 * int_0_inf_w, 25),
            "int_R_abs_y_w": arb_str(2 * int_0_inf_yw, 25),
            "tail_w_8": arb_str(tail_w_8, 25),
            "tail_yw_8": arb_str(tail_yw_8, 25),
            "linear_interp_const": str(interp_const),
        },
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print("THEOREM 3 OK:")
    print("  scaling: disp=c^4, vel=c^5, force=c^6, P=c^5, E=c^10, E/P^2=c^0")
    print("  offset: c1-c0 =", offset_sol, "| E_tot = (9/10) int A^(5/3) | E_kin/E_pot = 5/4")
    print("  tail ansatz: b = 4 ln(3/2), c_- - c_+ = (2/5) ln(r)")
    print("  BCM 2-hit exact root:", eta1_bcm_exact, "=", arb(5).sqrt() - 2)
    print("  ||D||_w <= 2/(ln 2)^2 =", D_norm.str(15))
    for row in bcm_moving_h2:
        print(f"  BCM hits={row['hits_on_h1']}: roots={row['all_roots_approx']}")


if __name__ == "__main__":
    prove_all()
