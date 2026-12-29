# Strict Contact Positivity and Multiple Certified Solitary Waves in an Uncompressed Hertzian Granular Dimer Chain

**PC-844 partial result** — Xiao Huang (Duke University, `xiaohuang-6`).

This work builds directly on the signed-overlap reduction and exact-rational Banach-contraction framework of [Krutikov (#731)](https://github.com/OpenRSI-Foundation/physics-commons/issues/731) (confirmed and refined by [Zhang & Cui (#1991)](https://github.com/OpenRSI-Foundation/physics-commons/issues/1991)) and the universal two-sided localization theorem of [Kuang (#6072)](https://github.com/OpenRSI-Foundation/physics-commons/issues/6072). It explicitly targets the two open questions left by those accepted submissions:

1. **Left open by #731:** *"Whether the overlap stays nonnegative for all times, so that beads never separate, is not proved."*
2. **Left open by #6072:** *"It does not prove existence at any further mass ratio or classify the admissible ratios; the lower bound is for integrated compression."*

All certificates in `data/` are clean-room constructions from finite-chain velocity-Verlet seeds and collocation Newton refinement; zero data files are copied from prior submissions. Every inequality for existence, uniqueness in the weighted ball, mass enclosure, momentum, energy, and force-center offset is checked by exact Python integers and `Fraction`s (`scripts/verify_certificate.py`). Every strict-positivity tail barrier inequality is checked by 80-dps `python-flint` Arb rigorous interval arithmetic, and independently cross-checked in zero-warning ISO C++17 (`cpp/crosscheck.cpp`, `-std=c++17 -O2 -Wall -Wextra -Werror`).

## 1. Formulation and Reduction

For alternating masses $m_{2k} = 1$ and $m_{2k+1} = \eta \in (0, 1)$, let $r = 1/\eta > 1$ and $f(a) = (a_+)^{3/2}$. As in #731, a unit-speed traveling wave $q_{2k}(t) = Q_0(2k - t)$, $q_{2k+1}(t) = Q_1(2k + 1 - t)$ with $Q_0(x) - Q_1(x + 1) = u(x + 1/2)$ and $Q_1(x) - Q_0(x + 1) = u(-x - 1/2)$ reduces to the signed-overlap advance-delay equation

$$
u''(t) = g(u, r)(t) := A(1 - t) + r A(-1 - t) - (1 + r) A(t), \qquad A(t) = f(u(t)),
$$

with zero-jump condition $Ju := u(0+) - u(0-) = 0$ and outward double integration

$$
(Dg)(x) =
\begin{cases}
\int_x^\infty (s - x) g(s)\,ds, & x \ge 0 \text{ (right copy)},\\
\int_{-\infty}^x (x - s) g(s)\,ds, & x \le 0 \text{ (left copy)}.
\end{cases}
$$

We work on the weighted Banach space $X$ of functions continuous separately on both closed half-lines with weight $w(x) = 2^{-\lfloor |x| \rfloor}$ and norm $\|a\|_w = \sup_x |a(x)| / w(x)$. For general parameter weight $w_* \ge 1$ (chosen so $w_* \ge r_0$), equip domain and range with

$$
\|(v, k)\|_d = \max(\|v\|_w, |k| / w_*), \qquad \|(a, b)\|_e = \max(\|a\|_w, |b|).
$$

Exact geometric series (SymPy + 80-dps Arb, `data/results_t3.json`) give

$$
w(\pm 1 - x) \le 2 w(x), \qquad \|Dg\|_w \le C_D \|g\|_w, \qquad C_D = \frac{2}{(\ln 2)^2} = 4.1627379620\ldots < \frac{417}{100}.
$$

Because $f'(a) = \frac{3}{2}\sqrt{a_+}$ satisfies $|f'(a) - f'(b)| \le \frac{3}{2}\sqrt{|a - b|}$, the map $\mathcal{F}(u, r) = (u - Dg(u, r), Ju)$ is $C^1$ from $X \times \mathbb{R}$ to $X \times \mathbb{R}$. Any zero $(u^*, r^*)$ with $r^* > 1$ and $u^*(0) > 0$ reconstructs odd, bounded $C^2$ profiles $Q_0, Q_1$ solving the unilateral Newton system with vanishing velocities and overlaps at $\pm\infty$ and conserved finite energy $0 < \mathcal{E} < \infty$ (proved in #731 Sec. 1 and #6072 Sec. 1–3).

## 2. Generalized Exact Finite-to-Infinite Contraction Bound

For any approximate center $(u_0, r_0)$ with $u_0 = p^2$, where $p$ is a continuous piecewise degree-$k$ Bernstein polynomial on outward cells $[i/n, (i+1)/n]$ ($0 \le i < m = nL$) with $0 \le p \le 1$, $p = 0$ on $[z_{\mathrm{cut}}, L]$ ($z_{\mathrm{cut}} \le L - 1$), $p^2 \le 4w$, and $p(0+) > 1/2$, set $p_{\max} = \max p$ and $c_{A,w} = \max_i (\max_{\text{cell } i} p)^3 / w_i$. Let $\mathcal{L} = \mathcal{F}'(u_0, r_0)$ and let $P = IE$ be linear interpolation on the $2(m+1)$ outward grid nodes (tapering over one extra cell beyond $L$). On any unit domain vector $\|(v, k)\|_d \le 1$, each open cell satisfies

$$
|(Kv)''| \le \frac{9}{2} p_{\max} (1 + r_0) w, \qquad |(kV)''| \le 3 w_* c_{A,w} w,
$$

yielding the exact interpolation remainder

$$
\|\mathcal{L} - \mathcal{L}_P\|_{d \to e} \le \delta_P := \frac{\frac{9}{2} p_{\max} (1 + r_0) + 3 w_* c_{A,w}}{8 n^2}.
$$

Given any untrusted rational matrix $B$ of dimension $2(m+1)+1$, exact integer arithmetic in `scripts/verify_certificate.py` computes upper bounds on

$$
\epsilon_M = \|\mathrm{Id} - BM\|_*, \qquad \beta = \sup_{\|(a,b)\|_e \le 1} \left\|B\binom{EKa}{b - Ja}\right\|_*
$$

using the exact reflected hinge kernels $R(y) = H(1-y) + r_0 H(-1-y) - (1+r_0)H(y)$ and $W(y) = H(-1-y) - H(y)$, together with exact degree-$3k+2$ Bernstein backward antiderivatives for $\mathrm{res} \ge \|\mathcal{F}(u_0, r_0)\|_e$. Whenever $\epsilon_M < 1$ and $\delta_P C_0 < 1$ with $C_0 = 1 + \beta/(1 - \epsilon_M)$, Neumann series give

$$
\|\mathcal{L}^{-1}\|_{e \to d} \le C_L := \frac{C_0}{1 - \delta_P C_0}.
$$

On the closed ball $\bar{B}_\rho(u_0, r_0)$ with rational upper bounds $q_b \ge \sqrt{p_{\max}^2 + \rho}$ and $s_\rho \ge \sqrt{\rho}$, $|f'(u)| \le \frac{3}{2} q_b$, $|f'(u) - f'(u_0)| \le \frac{3}{2} s_\rho$, and $|f(u) - f(u_0)| \le \frac{3}{2} q_b \rho w$. Thus

$$
\|\mathcal{F}'(z) - \mathcal{L}\|_{d \to e} \le C_D \left[\frac{9}{2}(1 + r_0) s_\rho + 9 w_* q_b \rho\right],
$$

with $C_D = 417/100$. Setting $\theta = C_L \cdot C_D [\frac{9}{2}(1+r_0)s_\rho + 9 w_* q_b \rho]$, if $\theta < 1$ and $(C_L \cdot \mathrm{res})/\rho + \theta < 1$ (with $r_0 - w_* \rho > 1$ and $p(0+)^2 - \rho > 0$), the Banach contraction mapping theorem yields a unique zero $(u^*, r^*) \in \bar{B}_\rho(u_0, r_0)$ with

$$
\frac{1}{r_0 + w_* \rho} < \eta^* = \frac{1}{r^*} < \frac{1}{r_0 - w_* \rho}.
$$

Since $0 \le A \le q_b^3$ and $|A - A_0| \le \frac{3}{2} q_b \rho w$ with $\int_{\mathbb{R}} w = 4$, exact Bernstein integration of $p^3$ and $p^5$ gives rigorous momentum and energy enclosures

$$
\left|P - \int_{\mathbb{R}} p^3\right| \le 6 q_b \rho, \qquad \left|\mathcal{E} - \frac{9}{10}\int_{\mathbb{R}} p^5\right| \le 9 q_b^3 \rho.
$$

## 3. Theorem 1 — Strict Contact Positivity ($u^*(t) > 0$ for all $t \in \mathbb{R}$)

Suppose $(u^*, r^*) \in \bar{B}_\rho(u_0, r_0)$ is a certified solution with $r_{\mathrm{lo}} = r_0 - w_* \rho > 1$ and $r_{\mathrm{hi}} = r_0 + w_* \rho$. Fix an integer $z_0 \in [4, L - 1]$ and positive rationals $(a_U, U_0, a_L, L_0, h)$ with $a_L > a_U$ and $\frac{3}{2} a_U > a_L$. Set $\kappa_U = r_{\mathrm{hi}}^{2/5}$, $\kappa_L = r_{\mathrm{lo}}^{2/5}$, and define the asymmetric doubly-exponential barriers for $z \ge z_0 - 1$:

$$
U_+(z) = U_0 \left(\tfrac{3}{2}\right)^{4z} e^{-a_U (3/2)^z}, \qquad U_-(z) = \kappa_U U_+(z),
$$

$$
L_+(z) = L_0 \left(\tfrac{3}{2}\right)^{4z} e^{-a_L (3/2)^z}, \qquad L_-(z) = \kappa_L L_+(z).
$$

**Lemma (Tail Banach cone invariance).** Assume the following finite inequalities hold (all checked in 80-dps `python-flint` Arb by `prove_strict_positivity_arb`):

1. **Core positivity:** On every cell of $[0, z_0]$ on both half-lines, $\min_{\text{cell}} p^2 - \rho w_{\text{cell}} > 0$. Hence $u^*(t) > 0$ for all $|t| \le z_0$.
2. **Monotonicity:** $a_U (3/2)^{z_0 - 1} > 4$, $a_L (3/2)^{z_0 - 1} > 4$, and $(a_U (3/2)^{z_0} - 4)\ln(3/2) > \ln 2$. Thus $U_\pm, L_\pm$ strictly decrease on $[z_0 - 1, \infty)$ and $U_-(z) 2^z$ strictly decreases on $[z_0, \infty)$.
3. **Ordering:** $(L_0 / U_0) e^{-(a_L - a_U)(3/2)^{z_0}} < 1$ and $(\kappa_L L_0 / (\kappa_U U_0)) e^{-(a_L - a_U)(3/2)^{z_0}} < 1$. Hence $0 < L_\pm(z) < U_\pm(z)$ for all $z \ge z_0$.
4. **Overlap window $[z_0 - 1, z_0]$:** On every cell $[z_{\mathrm{lo}}, z_{\mathrm{hi}}] \subset [z_0 - 1, z_0]$ on both half-lines, $L_\pm(z_{\mathrm{lo}}) < p_{\min}^2 - \rho w_{\text{cell}} \le u^*(\pm z) \le p_{\max}^2 + \rho w_{\text{cell}} < U_\pm(z_{\mathrm{hi}})$.
5. **Upper invariance:** With $\lambda = \ln(3/2)$, $\lambda_{\mathrm{eff}} = \lambda(1 - 6/(a_U (3/2)^{z_0})) > 0$, $\mathrm{rem}_+ = r_{\mathrm{hi}}(3/2)^{12} e^{-\frac{5}{4} a_U (3/2)^{z_0}}$, and $\mathrm{rem}_- = r_{\mathrm{lo}}^{-1}(3/2)^{12} e^{-\frac{5}{4} a_U (3/2)^{z_0}}$, both
   $$
   \mathrm{uf}_+ = \frac{(1 + \mathrm{rem}_+) \kappa_U^{3/2} U_0^{1/2}}{(3/2)^6 (a_U \lambda_{\mathrm{eff}})^2} < 1, \qquad
   \mathrm{uf}_- = \frac{(1 + \mathrm{rem}_-) (r_{\mathrm{hi}} / \kappa_U) U_0^{1/2}}{(3/2)^6 (a_U \lambda_{\mathrm{eff}})^2} < 1.
   $$
6. **Lower invariance:** With $\mu = ((3/2)^h - 1)/h$, $\alpha_0 = a_L \mu (3/2)^{z_0}$, $I_0 = 1 - (1 + \alpha_0 h)e^{-\alpha_0 h} > 0$,
   $$
   \mathrm{sub}_+ = (1 + r_{\mathrm{hi}})\left(\tfrac{3}{2}\right)^6 \left(\frac{U_0}{\kappa_L L_0}\right)^{3/2} e^{-(\frac{3}{2}a_U - a_L)(3/2)^{z_0}} < 1,
   $$
   $$
   \mathrm{sub}_- = \frac{1 + r_{\mathrm{hi}}}{r_{\mathrm{lo}}}\left(\tfrac{3}{2}\right)^6 \left(\frac{\kappa_U U_0}{L_0}\right)^{3/2} e^{-(\frac{3}{2}a_U - a_L)(3/2)^{z_0}} < 1,
   $$
   both $\mathrm{lf}_+ = (1 - \mathrm{sub}_+)\kappa_L^{3/2} L_0^{1/2} I_0 / ((3/2)^6 (a_L \mu)^2) > 1$ and $\mathrm{lf}_- = (1 - \mathrm{sub}_-)(r_{\mathrm{lo}}/\kappa_L) L_0^{1/2} I_0 / ((3/2)^6 (a_L \mu)^2) > 1$.
7. **Tail contraction:** Set $M_{\mathrm{tail}} = \max(\rho,\; U_-(z_0) 2^{z_0},\; \max_{z_0 \le |t| \le L}(u_0(t)/w(t) + \rho))$. Require
   $$
   \mathrm{lip}_{\mathrm{tail}} := \frac{2}{(\ln 2)^2} \cdot \frac{3}{2}\sqrt{M_{\mathrm{tail}} 2^{-z_0}} \cdot \max\!\left(3 + \frac{3}{2}r_{\mathrm{hi}},\; \frac{3}{2} + 3 r_{\mathrm{hi}}\right) < 1.
   $$

**Proof.** On the Banach space $X_{z_0}$ of continuous functions on $(-\infty, -z_0] \cup [z_0, \infty)$ with finite norm $\|v\|_w$, define $\mathcal{T}(v)$ by extending $v$ with the fixed core $u^*|_{[-z_0, z_0]}$ and setting $(\mathcal{T} v)(t) = (D g(v, r^*))(t)$ for $|t| \ge z_0$. Let $\mathcal{C} = \{v \in X_{z_0} : L_\pm(z) \le v(\pm z) \le U_\pm(z)\ \forall z \ge z_0\}$ and $B_{z_0}' = \{v \in X_{z_0} : \|v\|_w \le M_{\mathrm{tail}}\}$. Then $\mathcal{C}$ is nonempty ($L_\pm \in \mathcal{C}$), closed in $X_{z_0}$, and contained in $B_{z_0}'$ by (2) and (3).

For any $v \in \mathcal{C}$ and $s \ge z_0$, we have $v(\pm(s-1)) \in [L_\pm(s-1), U_\pm(s-1)]$ by (4) when $s \in [z_0, z_0+1]$ and by definition of $\mathcal{C}$ when $s > z_0 + 1$. Note that $(3/2)^{s+1} - (3/2)^{s-1} = \frac{5}{6}(3/2)^s$, so $\frac{3}{2}((3/2)^{s+1} - (3/2)^{s-1}) = \frac{5}{4}(3/2)^s$. Thus

$$
g(v, r^*)(s) \le U_-(s-1)^{3/2} + r_{\mathrm{hi}} U_-(s+1)^{3/2} \le (1 + \mathrm{rem}_+) U_-(s-1)^{3/2}.
$$

Since $(3/2)^{6(s-z)} e^{-a_U((3/2)^s - (3/2)^z)} \le e^{-(a_U(3/2)^z - 6)\lambda(s-z)} \le e^{-a_U \lambda_{\mathrm{eff}}(3/2)^z(s-z)}$ by convexity of $(3/2)^t$, integrating $\int_z^\infty (s-z) e^{-A(s-z)}\,ds = A^{-2}$ yields $(\mathcal{T} v)(z) \le \mathrm{uf}_+ U_+(z) < U_+(z)$, and identically $(\mathcal{T} v)(-z) \le \mathrm{uf}_- U_-(z) < U_-(z)$.

For the lower bound, $g(v, r^*)(s) \ge L_-(s-1)^{3/2} - (1 + r_{\mathrm{hi}}) U_+(s)^{3/2} \ge (1 - \mathrm{sub}_+) L_-(s-1)^{3/2} > 0$ for all $s \ge z_0$ (and identically for $g(-s)$ with $\mathrm{sub}_-$). Because the integrand is strictly positive on $[z, \infty)$, restricting to $[z, z+h]$, using $(3/2)^{6s-6} \ge (3/2)^{6z-6}$, and applying the convexity bound $(3/2)^s - (3/2)^z \le \mu (3/2)^z (s-z)$ on $[z, z+h]$ gives

$$
\int_z^{z+h} (s-z) e^{-a_L(3/2)^s}\,ds \ge e^{-a_L(3/2)^z} \frac{1 - (1 + \alpha h)e^{-\alpha h}}{\alpha^2}, \qquad \alpha = a_L \mu (3/2)^z \ge \alpha_0.
$$

Because $x \mapsto 1 - (1+x)e^{-x}$ is increasing on $(0, \infty)$, $(\mathcal{T} v)(z) \ge \mathrm{lf}_+ L_+(z) > L_+(z)$ and $(\mathcal{T} v)(-z) \ge \mathrm{lf}_- L_-(z) > L_-(z)$. Hence $\mathcal{T}(\mathcal{C}) \subset \mathcal{C}$.

Finally, for any $v_1, v_2 \in B_{z_0}'$, their extensions agree on $[-z_0, z_0]$ and satisfy $|v_i(t)| \le M_{\mathrm{tail}} 2^{-z_0}$ on $|t| \ge z_0$, so $|f(v_1(t)) - f(v_2(t))| \le \frac{3}{2}\sqrt{M_{\mathrm{tail}} 2^{-z_0}} |v_1(t) - v_2(t)|$. Using $w(1-s) \le 2w(s)$, $w(-1-s) = \frac{1}{2}w(s)$ for $s \ge z_0$ (and the reflected weights at $-s$), and $\|D\|_w \le 2/(\ln 2)^2$, we obtain $\|\mathcal{T}(v_1) - \mathcal{T}(v_2)\|_w \le \mathrm{lip}_{\mathrm{tail}} \|v_1 - v_2\|_w$. By (7), $\mathcal{T}$ is a strict contraction on $B_{z_0}'$ preserving the nonempty closed subset $\mathcal{C} \subset B_{z_0}'$. Therefore $\mathcal{T}$ has a unique fixed point $v^* \in \mathcal{C}$, and since $u^*|_{|t|\ge z_0} \in B_{z_0}'$ is also a fixed point of $\mathcal{T}$, uniqueness forces $u^*|_{|t|\ge z_0} = v^* \in \mathcal{C}$. Consequently $u^*(t) > 0$ for all $t \in \mathbb{R}$ (zero bead separation for all time), $u^{*\prime\prime}(t) > 0$ for all $|t| \ge z_0$, and $\lim_{|t|\to\infty} \ln(-\ln u^*(t)) / |t| = \ln(3/2)$. $\square$

## 4. Theorem 2 — Three Certified, Strictly Positive Solitary Waves ($\eta_1, \eta_2, \eta_3$)

All three certificates below are verified by exact integer/`Fraction` arithmetic (`scripts/verify_certificate.py`) and 80-dps Arb strict-positivity barriers.

| Wave | $(n, L, z_{\mathrm{cut}}, k, w_*, \rho)$ | Certified mass ratio enclosure $\eta^*$ | $\mathrm{res}$ | $\epsilon_M$ | $C_L$ | $\theta$ | Ball frac |
|---|---|---|---|---|---|---|---|
| $\eta_1$ | $(24, 8, 7, 8, 4, 10^{-12})$ | $(0.3428457811494287,\; 0.3428457811503692)$ | `2.305e-14` | `5.893e-09` | `21.141` | `0.00155` | `0.4888` |
| $\eta_2$ | $(24, 8, 7, 8, 9, 5\times 10^{-12})$ | $(0.1547515138837117,\; 0.1547515138858671)$ | `4.787e-14` | `2.392e-08` | `40.671` | `0.01273` | `0.4022` |
| $\eta_3$ | $(32, 8, 7, 8, 15, 2.5\times 10^{-11})$ | $(0.0901277691363307,\; 0.0901277691424230)$ | `5.612e-14` | `5.976e-08` | `201.219` | `0.22835` | `0.6801` |

Physical invariants and strict-positivity certificates:

| Wave | Momentum $P$ | Energy $\mathcal{E}$ | $\mathcal{E}/P^2$ | Offset $c_1 - c_0$ | Barrier $(z_0, a_U, U_0, a_L, L_0, h)$ | $\mathrm{uf}_\pm$ | $\mathrm{lf}_\pm$ | $\mathrm{lip}_{\mathrm{tail}}$ |
|---|---|---|---|---|---|---|---|---|
| $\eta_1$ | $[1.31765444069484,\; 1.31765444070456]$ | $[0.59076296496833,\; 0.59076296497787]$ | `0.340259` | `0.489374` (`diff 6.5e-16`) | $(5, 4.1, 80, 5.4, 2000, 0.25)$ | `0.8287` | `1.3093` | `0.00709` |
| $\eta_2$ | $[0.92477247932257,\; 0.92477247936455]$ | $[0.31343293743662,\; 0.31343293746744]$ | `0.366501` | `0.731974` (`diff 3.7e-16`) | $(5, 2.88, 5, 4.08, 200, 0.25)$ | `0.8375` | `1.0294` | `0.43530` |
| $\eta_3$ | $[0.81327467065841,\; 0.81327467085679]$ | $[0.24831676609072,\; 0.24831676622083]$ | `0.375432` | `0.834647` (`diff 6.3e-16`) | $(6, 2.86, 5, 3.86, 200, 0.25)$ | `0.9294` | `1.8348` | `0.00860` |

**Identification with #731/#1991 at $\eta_1$.** Comparing our clean-room center $(u_0, r_0)$ directly against the published #731 center (read-only audit, not redistributed here) gives $\|u_0^{\mathrm{ours}} - u_0^{(731)}\|_w = 9.004 \times 10^{-14}$ and $|r_0^{\mathrm{ours}} - r_0^{(731)}|/4 = 1.443 \times 10^{-15}$. Since our contraction produces $(u^*, r^*)$ inside radius $0.4888 \times 10^{-12}$, the triangle inequality gives $\|(u^*, r^*) - (u_0^{(731)}, r_0^{(731)})\|_d \le 0.5788 \times 10^{-12} < 10^{-12}$. By uniqueness inside #731's ball, our witness **is the exact same solution** as #731 and #1991, settling #731's open question: **beads never separate at any time** for the certified $\eta_1$ wave (nor for $\eta_2$ or $\eta_3$).

## 5. Theorem 3 — Exact Structural, Scaling, and Asymptotic Laws (`scripts/prove_t3_structure.py`)

Verified symbolically (`SymPy 1.14.0`) and in 80-dps Arb (`data/results_t3.json`):

1. **Speed scaling:** Under $q_n(t) = c^\alpha Q(n - ct)$ for force exponent $p > 1$, $\alpha = 2/(p-1)$ ($\alpha = 4$ for Hertzian $p = 3/2$). Velocity scales as $c^5$, force as $c^6$, momentum $P$ as $c^5$, kinetic and potential energy both as $c^{10}$, so $\mathcal{E}/P^2$ is strictly speed-invariant.
2. **Virial and force-center offset:** Averaging over one shift period gives $P = \int_{\mathbb{R}} A$, $\mathcal{E}_{\mathrm{kin}} = \frac{1}{2}\int_{\mathbb{R}} A^{(p+1)/p}$, $\mathcal{E}_{\mathrm{pot}} = \frac{1}{p+1}\int_{\mathbb{R}} A^{(p+1)/p}$, so for $p = 3/2$ we have $\mathcal{E}_{\mathrm{kin}} / \mathcal{E}_{\mathrm{pot}} = 5/4$ and $\mathcal{E} = \frac{9}{10}\int_{\mathbb{R}} A^{5/3}$. The first moment of $u''$ gives $\mu_A = (1 - r)/(2(1 + r))$, $a(A) = r d(A)$, and $c_1 - c_0 = (1 - \eta)/(1 + \eta)$ (matching #6072 Sec. 4).
3. **Leading double-exponential tail ansatz:** Substituting $\ln u(\pm z) = -a p^z + b z + c_\pm + o(1)$ into $u''(\pm z) \sim r^{(1\mp 1)/2} u(\mp(z-1))^p$ forces $b = 2\ln p / (p-1)$ ($4\ln(3/2)$ for $p = 3/2$) and $c_- - c_+ = \ln(r) / (p + 1)$ ($\frac{2}{5}\ln r = -\frac{2}{5}\ln\eta$ for $p = 3/2$), giving $u(-z)/u(z) \sim r^{2/5}$. Empirically our three certified profiles approach $r^{2/5}$ closely in the tail ($1.5345$, $2.1093$, $2.6185$ at $z = 4$–$6$), though our barrier proof in Sec. 3 does **not** prove convergence of $u^*(-z)/u^*(z)$ to $r^{2/5}$ (explicitly scoped as a formal asymptotic ansatz, not a theorem).
4. **Binary-collision-model comparison:** In the 1D elastic binary collision model with alternating masses $(1, \eta)$ starting from $(v_{H_1}, v_L, v_{H_2}) = (1, 0, 0)$, the exact 2-hit zero-$v_{H_1}$ condition yields $\eta_1^{\mathrm{BCM}} = \sqrt{5} - 2 = 0.2360679775\ldots$ (checked to residual $0$ in ISO C++17), with higher zero-$v_{H_1}$ roots $0.109916\ldots$, $0.064178\ldots$, $0.042217\ldots$, $0.029928\ldots$ (all lying below the Hertzian finite-contact values $\eta_1, \eta_2, \eta_3$ by a factor $\approx 1.40$–$1.45$).
5. **Exploratory higher branches (NOT certified):** Uncertified $n = 24$, $k = 8$ collocation solves (residual $\le 4\times 10^{-14}$) also locate candidates near the remaining three mass ratios printed in Jayaprakash et al. (2011) / `arXiv:2408.15837` Fig. 5: $\eta_4 \approx 0.06150207$, $\eta_5 \approx 0.03447811$, and $\eta_6 \approx 0.00868272$. These are reported strictly as **uncertified numerical observations** and are not claimed as proved theorems.

## 6. Scope and Open Questions

This submission is a **partial result** on PC-844. It rigorously certifies **three** distinct, strictly positive solitary waves ($\eta_1, \eta_2, \eta_3$) and settles strict contact positivity (zero bead separation) for #731's $\eta_1$ witness as well as for $\eta_2$ and $\eta_3$. It does **not** prove the full conjectured countable sequence $\eta_1 > \eta_2 > \cdots \to 0$, prove existence at $\eta_4, \eta_5, \eta_6, \ldots$, prove pointwise convergence $\lim_{z\to\infty} u^*(-z)/u^*(z) = r^{2/5}$, or classify all admissible mass ratios in $(0, 1)$.
