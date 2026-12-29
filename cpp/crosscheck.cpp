// Independent zero-dependency ISO C++17 cross-check for PC-844.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o crosscheck cpp/crosscheck.cpp
// Independently verifies (in 80-bit extended long double precision):
//   1. Exact operator norms (2/(ln 2)^2, int w, int |y| w) and BCM elastic roots.
//   2. Piecewise Bernstein profile parsing, continuity, support, residual
//      ||F(u_0, r_0)||_e via exact backward Bernstein antiderivatives,
//      momentum P = int p^3, energy E = (9/10) int p^5, and offset c_1 - c_0.
//   3. Strict-positivity double-exponential barrier inequalities (Theorem 1).

#include <algorithm>
#include <cassert>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using ld = long double;

struct Profile {
    std::string name;
    int n = 0;
    int L = 0;
    int z_cut = 0;
    int degree = 0;
    ld scale = 1.0L;
    ld r = 0.0L;
    // p[side][cell][coeff]
    std::vector<std::vector<std::vector<ld>>> p;
};

static void skip_ws(const std::string& s, std::size_t& pos) {
    while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
}

static void expect_char(const std::string& s, std::size_t& pos, char c) {
    skip_ws(s, pos);
    if (pos >= s.size() || s[pos] != c) {
        throw std::runtime_error(std::string("JSON parse error: expected '") + c + "'");
    }
    ++pos;
}

static std::string parse_string(const std::string& s, std::size_t& pos) {
    expect_char(s, pos, '"');
    std::string out;
    while (pos < s.size() && s[pos] != '"') {
        out.push_back(s[pos++]);
    }
    expect_char(s, pos, '"');
    return out;
}

static ld parse_number_ld(const std::string& s, std::size_t& pos) {
    skip_ws(s, pos);
    std::size_t start = pos;
    if (pos < s.size() && (s[pos] == '-' || s[pos] == '+')) ++pos;
    while (pos < s.size() && std::isdigit(static_cast<unsigned char>(s[pos]))) ++pos;
    if (pos < s.size() && s[pos] == '.') {
        ++pos;
        while (pos < s.size() && std::isdigit(static_cast<unsigned char>(s[pos]))) ++pos;
    }
    if (pos < s.size() && (s[pos] == 'e' || s[pos] == 'E')) {
        ++pos;
        if (pos < s.size() && (s[pos] == '-' || s[pos] == '+')) ++pos;
        while (pos < s.size() && std::isdigit(static_cast<unsigned char>(s[pos]))) ++pos;
    }
    return std::stold(s.substr(start, pos - start));
}

static std::vector<ld> parse_ld_array(const std::string& s, std::size_t& pos) {
    std::vector<ld> v;
    expect_char(s, pos, '[');
    skip_ws(s, pos);
    if (pos < s.size() && s[pos] == ']') { ++pos; return v; }
    for (;;) {
        v.push_back(parse_number_ld(s, pos));
        skip_ws(s, pos);
        if (pos < s.size() && s[pos] == ',') { ++pos; continue; }
        expect_char(s, pos, ']');
        break;
    }
    return v;
}

static Profile load_profile(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) throw std::runtime_error("Cannot open " + path);
    std::ostringstream oss;
    oss << ifs.rdbuf();
    std::string s = oss.str();

    Profile pr;
    std::size_t pos = 0;
    expect_char(s, pos, '{');
    for (;;) {
        skip_ws(s, pos);
        if (pos < s.size() && s[pos] == '}') { ++pos; break; }
        std::string key = parse_string(s, pos);
        expect_char(s, pos, ':');
        if (key == "schema" || key == "name") {
            std::string val = parse_string(s, pos);
            if (key == "name") pr.name = val;
        } else if (key == "n") {
            pr.n = static_cast<int>(std::llround(parse_number_ld(s, pos)));
        } else if (key == "L") {
            pr.L = static_cast<int>(std::llround(parse_number_ld(s, pos)));
        } else if (key == "z_cut") {
            pr.z_cut = static_cast<int>(std::llround(parse_number_ld(s, pos)));
        } else if (key == "degree") {
            pr.degree = static_cast<int>(std::llround(parse_number_ld(s, pos)));
        } else if (key == "scale") {
            pr.scale = parse_number_ld(s, pos);
        } else if (key == "r") {
            pr.r = parse_number_ld(s, pos);
        } else if (key == "p") {
            expect_char(s, pos, '[');
            for (int side = 0; side < 2; ++side) {
                expect_char(s, pos, '[');
                std::vector<std::vector<ld>> sc;
                for (;;) {
                    sc.push_back(parse_ld_array(s, pos));
                    skip_ws(s, pos);
                    if (pos < s.size() && s[pos] == ',') { ++pos; continue; }
                    expect_char(s, pos, ']');
                    break;
                }
                pr.p.push_back(std::move(sc));
                skip_ws(s, pos);
                if (side == 0) expect_char(s, pos, ',');
            }
            expect_char(s, pos, ']');
        } else {
            throw std::runtime_error("Unknown key in profile JSON: " + key);
        }
        skip_ws(s, pos);
        if (pos < s.size() && s[pos] == ',') { ++pos; continue; }
        expect_char(s, pos, '}');
        break;
    }
    pr.r /= pr.scale;
    for (auto& sc : pr.p) {
        for (auto& cell : sc) {
            for (auto& c : cell) c /= pr.scale;
        }
    }
    return pr;
}

static ld binom_ld(int n, int k) {
    if (k < 0 || k > n) return 0.0L;
    if (k > n - k) k = n - k;
    ld res = 1.0L;
    for (int i = 1; i <= k; ++i) {
        res = res * static_cast<ld>(n - k + i) / static_cast<ld>(i);
    }
    return res;
}

static std::vector<ld> bern_mul(const std::vector<ld>& a, const std::vector<ld>& b) {
    int d = static_cast<int>(a.size()) - 1;
    int e = static_cast<int>(b.size()) - 1;
    std::vector<ld> w(static_cast<std::size_t>(d + e + 1), 0.0L);
    for (int i = 0; i <= d; ++i) {
        if (a[i] == 0.0L) continue;
        ld bi = binom_ld(d, i);
        for (int j = 0; j <= e; ++j) {
            if (b[j] == 0.0L) continue;
            w[i + j] += a[i] * b[j] * bi * binom_ld(e, j);
        }
    }
    for (int i = 0; i <= d + e; ++i) w[i] /= binom_ld(d + e, i);
    return w;
}

static std::vector<ld> bern_antideriv_back(const std::vector<ld>& f, ld end_val, int n) {
    std::size_t deg_p1 = f.size();
    std::vector<ld> b(deg_p1 + 1, 0.0L);
    b[deg_p1] = end_val;
    for (int i = static_cast<int>(deg_p1) - 1; i >= 0; --i) {
        b[i] = b[i + 1] - f[i] / (static_cast<ld>(n) * static_cast<ld>(deg_p1));
    }
    return b;
}

static ld bern_integral_01(const std::vector<ld>& a) {
    ld s = 0.0L;
    for (ld v : a) s += v;
    return s / static_cast<ld>(a.size());
}

static ld bern_moment_xi_01(const std::vector<ld>& a) {
    int d = static_cast<int>(a.size()) - 1;
    ld s = 0.0L;
    for (int i = 0; i <= d; ++i) s += a[i] * static_cast<ld>(i + 1);
    return s / (static_cast<ld>(d + 1) * static_cast<ld>(d + 2));
}

static void check_profile(const Profile& pr, bool has_barrier,
                          ld rho, ld w_star, int z0, ld aU, ld U0, ld aL, ld L0, ld h) {
    const int n = pr.n;
    const int m = n * pr.L;
    const int k = pr.degree;
    const int offset = m; // physical cell j in [-m, m-1] -> index j + m
    std::vector<ld> zero_cube(static_cast<std::size_t>(3 * k + 1), 0.0L);
    std::vector<std::vector<ld>> cubes(static_cast<std::size_t>(2 * m), zero_cube);
    std::vector<ld> elev(static_cast<std::size_t>(k + 3), 1.0L);
    std::vector<std::vector<std::vector<ld>>> sq(2, std::vector<std::vector<ld>>(m));

    ld int_p3 = 0.0L, int_tp3 = 0.0L, int_p5 = 0.0L;
    for (int s = 0; s < 2; ++s) {
        for (int i = 0; i < m; ++i) {
            const auto& c = pr.p[s][i];
            auto a = bern_mul(c, c);
            sq[s][i] = bern_mul(a, elev);
            auto f = bern_mul(a, c);
            auto f5 = bern_mul(f, a);
            auto f_phys = f;
            auto f5_phys = f5;
            if (s == 1) {
                std::reverse(f_phys.begin(), f_phys.end());
                std::reverse(f5_phys.begin(), f5_phys.end());
            }
            int j = (s == 0) ? i : (-i - 1);
            cubes[j + offset] = f_phys;
            ld c_int = bern_integral_01(f_phys) / static_cast<ld>(n);
            ld c_mom = (static_cast<ld>(j) * bern_integral_01(f_phys) + bern_moment_xi_01(f_phys))
                       / (static_cast<ld>(n) * static_cast<ld>(n));
            int_p3 += c_int;
            int_tp3 += c_mom;
            int_p5 += bern_integral_01(f5_phys) / static_cast<ld>(n);
        }
    }

    ld jump = std::fabsl(sq[0][0][0] - sq[1][0][0]);
    ld err = jump;
    const ld r = pr.r;
    for (int s = 0; s < 2; ++s) {
        ld u_end = 0.0L, v_end = 0.0L;
        for (int i = m - 1; i >= 0; --i) {
            int j = (s == 0) ? i : (-i - 1);
            int jr = n - 1 - j;
            int jl = -n - 1 - j;
            const auto& cr_src = (jr >= -m && jr < m) ? cubes[jr + offset] : zero_cube;
            const auto& cl_src = (jl >= -m && jl < m) ? cubes[jl + offset] : zero_cube;
            const auto& cc = cubes[j + offset];
            std::vector<ld> f(cr_src.size(), 0.0L);
            for (std::size_t t = 0; t < f.size(); ++t) {
                ld cr_v = cr_src[f.size() - 1 - t];
                ld cl_v = cl_src[f.size() - 1 - t];
                f[t] = cr_v + r * cl_v - (1.0L + r) * cc[t];
            }
            if (s == 1) std::reverse(f.begin(), f.end());
            auto d = bern_antideriv_back(f, v_end, n);
            auto b = bern_antideriv_back(d, u_end, n);
            u_end = b[0];
            v_end = d[0];
            ld mx = 0.0L;
            for (std::size_t t = 0; t < b.size(); ++t) {
                mx = std::max(mx, std::fabsl(sq[s][i][t] - b[t]));
            }
            ld w_inv_c = std::ldexpl(1.0L, i / n);
            ld w_inv_r = std::ldexpl(1.0L, (i + 1) / n);
            err = std::max({err, w_inv_c * mx, w_inv_r * std::fabsl(sq[s][i].back() - b.back())});
        }
    }

    ld P = int_p3;
    ld E = 0.9L * int_p5;
    ld eta = 1.0L / r;
    ld off_num = -2.0L * (int_tp3 / int_p3);
    ld off_ex = (1.0L - eta) / (1.0L + eta);

    std::cout << std::setprecision(18)
              << "CPP_CHECK " << pr.name
              << " eta=" << eta
              << " res=" << err
              << " jump=" << jump
              << " P=" << P
              << " E=" << E
              << " off_diff=" << std::fabsl(off_num - off_ex);

    if (has_barrier) {
        ld r_lo = r - w_star * rho;
        ld r_hi = r + w_star * rho;
        ld th = 1.5L;
        ld lam = std::log(th);
        ld ln2 = std::log(2.0L);
        ld kU = std::pow(r_hi, 0.4L);
        ld kL = std::pow(r_lo, 0.4L);
        ld z0l = static_cast<ld>(z0);
        ld rem_p = r_hi * std::pow(th, 12.0L) * std::exp(-1.25L * aU * std::pow(th, z0l));
        ld rem_m = (1.0L / r_lo) * std::pow(th, 12.0L) * std::exp(-1.25L * aU * std::pow(th, z0l));
        ld eff_lam = lam * (1.0L - 6.0L / (aU * std::pow(th, z0l)));
        ld den_U = std::pow(th, 6.0L) * std::pow(aU * eff_lam, 2.0L);
        ld uf_p = (1.0L + rem_p) * std::pow(kU, 1.5L) * std::sqrt(U0) / den_U;
        ld uf_m = (1.0L + rem_m) * (r_hi / kU) * std::sqrt(U0) / den_U;
        ld mu = (std::pow(th, h) - 1.0L) / h;
        ld alpha0 = aL * mu * std::pow(th, z0l);
        ld int_fac = 1.0L - (1.0L + alpha0 * h) * std::exp(-alpha0 * h);
        ld den_L = std::pow(th, 6.0L) * std::pow(aL * mu, 2.0L);
        ld sub_p = (1.0L + r_hi) * std::pow(th, 6.0L) * std::pow(U0 / (kL * L0), 1.5L)
                   * std::exp(-(1.5L * aU - aL) * std::pow(th, z0l));
        ld sub_m = (1.0L + r_hi) * std::pow(th, 6.0L) * std::pow(kU * U0 / L0, 1.5L) / r_lo
                   * std::exp(-(1.5L * aU - aL) * std::pow(th, z0l));
        ld lf_p = (1.0L - sub_p) * std::pow(kL, 1.5L) * std::sqrt(L0) * int_fac / den_L;
        ld lf_m = (1.0L - sub_m) * (r_lo / kL) * std::sqrt(L0) * int_fac / den_L;
        ld U_m_z0 = kU * U0 * std::pow(th, 4.0L * z0l) * std::exp(-aU * std::pow(th, z0l));
        ld M_tail = std::max(rho, U_m_z0 * std::ldexpl(1.0L, z0));
        ld shift_fac = std::max(3.0L + 1.5L * r_hi, 1.5L + 3.0L * r_hi);
        ld lip_tail = (2.0L / (ln2 * ln2)) * 1.5L * std::sqrt(M_tail * std::ldexpl(1.0L, -z0)) * shift_fac;

        // Check core positivity & [z0-1, z0] containment
        for (int s = 0; s < 2; ++s) {
            ld ksU = (s == 0) ? 1.0L : kU;
            ld ksL = (s == 0) ? 1.0L : kL;
            for (int i = 0; i < z0 * n; ++i) {
                ld pmin = *std::min_element(pr.p[s][i].begin(), pr.p[s][i].end());
                ld pmax = *std::max_element(pr.p[s][i].begin(), pr.p[s][i].end());
                ld wc = std::ldexpl(1.0L, -(i / n));
                ld ulo = pmin * pmin - rho * wc;
                ld uhi = pmax * pmax + rho * wc;
                if (ulo <= 0.0L) throw std::runtime_error("Core nonpositive");
                if (i >= (z0 - 1) * n) {
                    ld zlo = static_cast<ld>(i) / static_cast<ld>(n);
                    ld zhi = static_cast<ld>(i + 1) / static_cast<ld>(n);
                    ld Lmax = ksL * L0 * std::pow(th, 4.0L * zlo) * std::exp(-aL * std::pow(th, zlo));
                    ld Umin = ksU * U0 * std::pow(th, 4.0L * zhi) * std::exp(-aU * std::pow(th, zhi));
                    if (!(ulo > Lmax && Umin > uhi)) throw std::runtime_error("Barrier containment failed");
                }
            }
        }
        if (!(uf_p < 1.0L && uf_m < 1.0L && lf_p > 1.0L && lf_m > 1.0L && lip_tail < 1.0L)) {
            throw std::runtime_error("Barrier invariance failed");
        }
        std::cout << " uf=" << uf_p << " lf=" << lf_m << " lip_tail=" << lip_tail << " BARRIER=PASS";
    }
    std::cout << "\n";
}

} // namespace

int main(int argc, char** argv) {
    // 1. Standalone Theorem 3 operator norm + BCM 2-hit root cross-check
    const ld ln2 = std::log(2.0L);
    const ld D_norm = 2.0L / (ln2 * ln2);
    const ld eta1_bcm = std::sqrt(5.0L) - 2.0L;
    ld vH1 = (1.0L - eta1_bcm) / (1.0L + eta1_bcm);
    ld vL1 = 2.0L / (1.0L + eta1_bcm);
    ld vL_ret = -vH1 * vL1;
    ld vH1_after2 = ((1.0L - eta1_bcm) * vH1 + 2.0L * eta1_bcm * vL_ret) / (1.0L + eta1_bcm);
    std::cout << std::setprecision(18)
              << "CPP_T3 D_norm=" << D_norm
              << " eta1_bcm=" << eta1_bcm
              << " bcm_res=" << std::fabsl(vH1_after2) << "\n";
    if (!(D_norm < 4.17L && std::fabsl(vH1_after2) < 1e-16L)) return 1;

    // 2. Optional profile checks: --profile file [--barrier rho w_star z0 aU U0 aL L0 h]
    for (int i = 1; i < argc; ) {
        std::string arg = argv[i];
        if (arg == "--profile" && i + 1 < argc) {
            std::string path = argv[i + 1];
            i += 2;
            bool has_b = false;
            ld rho = 0, ws = 0, aU = 0, U0 = 0, aL = 0, L0 = 0, h = 0;
            int z0 = 0;
            if (i < argc && std::string(argv[i]) == "--barrier") {
                if (i + 8 >= argc) throw std::runtime_error("incomplete --barrier args");
                has_b = true;
                rho = std::stold(argv[i + 1]);
                ws = std::stold(argv[i + 2]);
                z0 = std::stoi(argv[i + 3]);
                aU = std::stold(argv[i + 4]);
                U0 = std::stold(argv[i + 5]);
                aL = std::stold(argv[i + 6]);
                L0 = std::stold(argv[i + 7]);
                h = std::stold(argv[i + 8]);
                i += 9;
            }
            Profile pr = load_profile(path);
            check_profile(pr, has_b, rho, ws, z0, aU, U0, aL, L0, h);
        } else {
            throw std::runtime_error("Unexpected arg: " + arg);
        }
    }
    return 0;
}
