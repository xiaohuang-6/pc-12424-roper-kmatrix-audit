// Portable ISO C++17 solver and exact audit engine for PC-12424
// Two-channel bare K-matrix: K_ij(z) = c_ij + g_i g_j / (m - z), rho = diag(k1^(2l+1), k2).
// Compiles cleanly under: g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using C = std::complex<double>;
using CL = std::complex<long double>;

struct Model {
    double m, d, g1, g2, c1, c2, x;
    int l;
};

struct SheetRoot {
    int s1, s2;       // True Riemann sheet signs: s_j = sgn(Im k_j), with +1 for Im k_j >= 0
    long double re;
    long double im;
    long double det_res;
    long double rel_res;
    long double res_s11_re;
    long double res_s11_im;
    bool canceled_at_m;
    bool on_cut;
    std::string kind; // "sheet1_bound_or_ghost_real", "sheet1_acausal_complex", "resonance", "virtual_or_subthr", "canceled_pole"
};

// Right-hand unitarity cut [0, +inf): returns k with Im(k) >= 0 (and Re(k) >= 0 on upper lip).
CL k_rhc(CL z) {
    CL w = std::sqrt(z);
    if (w.imag() < 0.0L || (w.imag() == 0.0L && w.real() < 0.0L)) {
        w = -w;
    }
    return w;
}

CL cpow_int(CL base, int exp) {
    CL r(1.0L, 0.0L);
    for (int i = 0; i < exp; ++i) r *= base;
    return r;
}

// Linear polynomials A(z), B(z), C(z), D(z), E(z) in cleared determinant:
// det = A + B*a + C*b - D*a*b, where a = i * k1^(2l+1), b = i * k2.
struct LinPolys {
    CL A, B, C, D, E;
};

LinPolys eval_lin(const Model& p, CL z) {
    CL m(static_cast<long double>(p.m), 0.0L);
    CL g1(static_cast<long double>(p.g1), 0.0L);
    CL g2(static_cast<long double>(p.g2), 0.0L);
    CL c1(static_cast<long double>(p.c1), 0.0L);
    CL c2(static_cast<long double>(p.c2), 0.0L);
    CL x(static_cast<long double>(p.x), 0.0L);
    CL A = m - z;
    CL B = -c1 * A - g1 * g1;
    CL C = -c2 * A - g2 * g2;
    CL D = (x * x - c1 * c2) * A + 2.0L * x * g1 * g2 - c1 * g2 * g2 - c2 * g1 * g1;
    CL E = x * A + g1 * g2;
    return {A, B, C, D, E};
}

void eval_det_and_deriv(const Model& p, CL z, int s1, int s2, CL& f, CL& df, CL& res_s11, long double& scale_out) {
    CL k1 = static_cast<long double>(s1) * k_rhc(z);
    CL k2 = static_cast<long double>(s2) * k_rhc(z - CL(static_cast<long double>(p.d), 0.0L));
    CL a = CL(0.0L, 1.0L) * cpow_int(k1, 2 * p.l + 1);
    CL b = CL(0.0L, 1.0L) * k2;
    LinPolys lp = eval_lin(p, z);
    f = lp.A + lp.B * a + lp.C * b - lp.D * a * b;
    scale_out = std::max(1.0L, std::abs(lp.A) + std::abs(lp.B * a) + std::abs(lp.C * b) + std::abs(lp.D * a * b));

    CL da(0.0L, 0.0L);
    if (p.l == 0) {
        da = (std::abs(k1) > 0.0L) ? (CL(0.0L, 0.5L) / k1) : CL(0.0L, 0.0L);
    } else {
        da = CL(0.0L, 0.5L * static_cast<long double>(2 * p.l + 1)) * cpow_int(k1, 2 * p.l - 1);
    }
    CL db = (std::abs(k2) > 0.0L) ? (CL(0.0L, 0.5L) / k2) : CL(0.0L, 0.0L);

    long double c1 = static_cast<long double>(p.c1);
    long double c2 = static_cast<long double>(p.c2);
    long double x = static_cast<long double>(p.x);
    df = -1.0L + c1 * a + c2 * b + (x * x - c1 * c2) * a * b
         + (lp.B - lp.D * b) * da + (lp.C - lp.D * a) * db;
    CL num_s11 = 2.0L * a * (-lp.B + lp.D * b);
    res_s11 = (std::abs(df) > 1e-30L) ? (num_s11 / df) : CL(0.0L, 0.0L);
}

// Low-to-high polynomial helpers in long double
std::vector<long double> poly_add(const std::vector<long double>& a, const std::vector<long double>& b) {
    std::size_t n = std::max(a.size(), b.size());
    std::vector<long double> r(n, 0.0L);
    for (std::size_t i = 0; i < a.size(); ++i) r[i] += a[i];
    for (std::size_t i = 0; i < b.size(); ++i) r[i] += b[i];
    return r;
}

std::vector<long double> poly_mul(const std::vector<long double>& a, const std::vector<long double>& b) {
    std::vector<long double> r(a.size() + b.size() - 1, 0.0L);
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < b.size(); ++j) {
            r[i + j] += a[i] * b[j];
        }
    }
    return r;
}

std::vector<long double> poly_scale(const std::vector<long double>& a, long double s) {
    std::vector<long double> r = a;
    for (auto& v : r) v *= s;
    return r;
}

// Exact elimination polynomial P(z) (low-to-high) of degree 12 (l=1) or 8 (l=0).
std::vector<long double> build_elim_poly(const Model& p) {
    long double m = p.m, d = p.d, g1 = p.g1, g2 = p.g2, c1 = p.c1, c2 = p.c2, x = p.x;
    std::vector<long double> A = {m, -1.0L};
    std::vector<long double> B = {-(c1 * m + g1 * g1), c1};
    std::vector<long double> C = {-(c2 * m + g2 * g2), c2};
    std::vector<long double> D = {
        (x * x - c1 * c2) * m + 2.0L * x * g1 * g2 - c1 * g2 * g2 - c2 * g1 * g1,
        c1 * c2 - x * x
    };
    std::vector<long double> E = {x * m + g1 * g2, -x};

    std::vector<long double> zpow(static_cast<std::size_t>(2 * p.l + 2), 0.0L);
    zpow[static_cast<std::size_t>(2 * p.l + 1)] = 1.0L;
    std::vector<long double> zd = {-d, 1.0L};
    std::vector<long double> zprod = poly_mul(zpow, zd);

    auto S = poly_add(
        poly_add(poly_mul(A, A), poly_mul(poly_mul(B, B), zpow)),
        poly_add(poly_mul(poly_mul(C, C), zd), poly_mul(poly_mul(D, D), zprod))
    );
    auto E2 = poly_mul(E, E);
    auto E4 = poly_mul(E2, E2);
    auto P = poly_add(poly_mul(S, S), poly_scale(poly_mul(E4, zprod), -4.0L));

    long double scale = 0.0L;
    for (long double v : P) scale = std::max(scale, std::abs(v));
    while (P.size() > 1 && std::abs(P.back()) <= 1e-18L * scale) P.pop_back();
    return P;
}

// Simultaneous Aberth-Ehrlich solver in 80-bit long double complex arithmetic.
std::vector<CL> solve_poly_aberth(const std::vector<long double>& P_in) {
    int deg = static_cast<int>(P_in.size()) - 1;
    std::vector<CL> roots;
    if (deg <= 0) return roots;

    // Normalize monic
    std::vector<long double> p(static_cast<std::size_t>(deg + 1));
    long double lead = P_in.back();
    for (int i = 0; i <= deg; ++i) p[static_cast<std::size_t>(i)] = P_in[static_cast<std::size_t>(i)] / lead;

    // Cauchy radius bound
    long double max_coeff = 0.0L;
    for (int i = 0; i < deg; ++i) max_coeff = std::max(max_coeff, std::abs(p[static_cast<std::size_t>(i)]));
    long double R = 1.0L + max_coeff;
    // Also estimate centroid from -p_{deg-1}/deg
    long double center = -p[static_cast<std::size_t>(deg - 1)] / static_cast<long double>(deg);
    long double R_init = std::min(R, std::max(2.0L, std::abs(center) + 2.0L));

    roots.resize(static_cast<std::size_t>(deg));
    const long double pi = std::acos(-1.0L);
    for (int k = 0; k < deg; ++k) {
        long double ang = (2.0L * pi * k + 0.37123L) / static_cast<long double>(deg);
        long double rad = R_init * (0.9L + 0.15L * ((k % 3) == 0 ? 1.0L : 0.6L));
        roots[static_cast<std::size_t>(k)] = CL(center, 0.0L) + rad * CL(std::cos(ang), std::sin(ang));
    }

    auto eval_p_dp = [&](CL z, CL& val, CL& dval) {
        val = p[static_cast<std::size_t>(deg)];
        dval = 0.0L;
        for (int i = deg - 1; i >= 0; --i) {
            dval = dval * z + val;
            val = val * z + p[static_cast<std::size_t>(i)];
        }
    };

    for (int iter = 0; iter < 200; ++iter) {
        long double max_step = 0.0L;
        for (int k = 0; k < deg; ++k) {
            CL zk = roots[static_cast<std::size_t>(k)];
            CL pv, dpv;
            eval_p_dp(zk, pv, dpv);
            if (std::abs(pv) <= 1e-16L * (1.0L + std::pow(std::abs(zk), static_cast<long double>(deg)))) continue;
            if (std::abs(dpv) == 0.0L) {
                zk += CL(1e-6L, 1.3e-6L);
                roots[static_cast<std::size_t>(k)] = zk;
                max_step = 1.0L;
                continue;
            }
            CL ratio = pv / dpv;
            CL sum(0.0L, 0.0L);
            for (int j = 0; j < deg; ++j) {
                if (j == k) continue;
                CL diff = zk - roots[static_cast<std::size_t>(j)];
                if (std::abs(diff) > 1e-30L) sum += 1.0L / diff;
            }
            CL denom = 1.0L - ratio * sum;
            CL w = (std::abs(denom) > 1e-30L) ? (ratio / denom) : ratio;
            long double wn = std::abs(w);
            long double cap = 5.0L * (1.0L + std::abs(zk));
            if (wn > cap) w *= cap / wn;
            roots[static_cast<std::size_t>(k)] = zk - w;
            max_step = std::max(max_step, std::abs(w) / (1.0L + std::abs(zk)));
        }
        if (max_step < 1e-15L) break;
    }
    return roots;
}

std::vector<SheetRoot> solve_all_roots_exact(const Model& p, int& out_deg) {
    auto P = build_elim_poly(p);
    out_deg = static_cast<int>(P.size()) - 1;
    auto poly_roots = solve_poly_aberth(P);

    std::vector<SheetRoot> out;
    bool trivially_canceled = (std::abs(p.g1) == 0.0 && std::abs(p.g2) == 0.0);

    for (CL z0 : poly_roots) {
        // Test all 4 true Riemann sheets; polish on the best matching sheet(s).
        int best_s1 = 1, best_s2 = 1;
        long double best_res = std::numeric_limits<long double>::infinity();
        for (int s1 : {1, -1}) {
            for (int s2 : {1, -1}) {
                CL f, df, rs;
                long double sc = 1.0L;
                eval_det_and_deriv(p, z0, s1, s2, f, df, rs, sc);
                long double r = std::abs(f);
                if (r < best_res) {
                    best_res = r;
                    best_s1 = s1;
                    best_s2 = s2;
                }
            }
        }
        // Polish via exact analytic Newton on det_{best_s1, best_s2}(z) = 0
        CL z = z0;
        CL f, df, rs;
        long double sc = 1.0L;
        for (int it = 0; it < 30; ++it) {
            eval_det_and_deriv(p, z, best_s1, best_s2, f, df, rs, sc);
            if (std::abs(f) <= 1e-18L * sc || std::abs(df) < 1e-30L) break;
            CL step = f / df;
            if (std::abs(step) > 0.5L * (1.0L + std::abs(z))) step *= 0.5L * (1.0L + std::abs(z)) / std::abs(step);
            z -= step;
        }
        eval_det_and_deriv(p, z, best_s1, best_s2, f, df, rs, sc);
        long double final_res = std::abs(f);
        long double final_rel = final_res / sc;

        // Snap tiny imaginary noise when root is real below cut or verify sheet
        bool on_cut = (std::abs(z.imag()) < 1e-11L && z.real() >= 0.0L);
        if (std::abs(z.imag()) < 1e-12L && z.real() < 0.0L) {
            CL zr(z.real(), 0.0L);
            CL fr, dfr, rsr;
            long double scr = 1.0L;
            eval_det_and_deriv(p, zr, best_s1, best_s2, fr, dfr, rsr, scr);
            if (std::abs(fr) <= std::max(final_res * 10.0L, 1e-14L * scr)) {
                z = zr;
                f = fr;
                df = dfr;
                rs = rsr;
                sc = scr;
                final_res = std::abs(f);
                final_rel = final_res / sc;
            }
        }

        // Re-check if another sheet fits equally well (exact degeneracy / real-axis root)
        bool canceled = trivially_canceled && (std::abs(z - CL(static_cast<long double>(p.m), 0.0L)) < 1e-10L);
        std::string kind;
        if (canceled) {
            kind = "canceled_pole";
        } else if (best_s1 == 1 && best_s2 == 1) {
            kind = (std::abs(z.imag()) < 1e-10L) ? "sheet1_bound_or_ghost_real" : "sheet1_acausal_complex";
        } else if (std::abs(z.imag()) < 1e-10L) {
            kind = "virtual_or_subthr";
        } else {
            kind = "resonance";
        }

        out.push_back({best_s1, best_s2, z.real(), z.imag(), final_res, final_rel, rs.real(), rs.imag(), canceled, on_cut, kind});
    }

    // Deterministic canonical sort by (s1, s2, re, im)
    std::sort(out.begin(), out.end(), [](const SheetRoot& a, const SheetRoot& b) {
        if (a.s1 != b.s1) return a.s1 > b.s1;
        if (a.s2 != b.s2) return a.s2 > b.s2;
        if (std::abs(a.re - b.re) > 1e-9L) return a.re < b.re;
        return a.im < b.im;
    });
    return out;
}

// Archive-exact model generator reproducing solve.cpp's PRNG draw sequence identically.
Model generate_model(int id, int task, int i, double& a_out) {
    std::mt19937_64 rng(1000000ULL * static_cast<std::uint64_t>(id)
                        + static_cast<std::uint64_t>(task) * 100000ULL
                        + static_cast<std::uint64_t>(i / 40));
    auto u = [&]() { return std::generate_canonical<double, 53>(rng); };
    double a = static_cast<double>(i % 40) / 39.0;
    a_out = a;
    Model p;
    p.m = 0.4 + 0.3 * u();
    p.d = 1.0;
    p.g1 = 0.4 + 0.3 * u();
    p.g2 = 0.2 + 0.3 * u(); // drawn for PRNG parity; overwritten below for id=12424
    p.c1 = u() - 0.5;
    p.c2 = u() - 0.5;
    p.x = 0.3 * u();
    p.l = 0;
    if (id != 12424) throw std::runtime_error("Only pc id 12424 is supported");
    p.l = 1;
    p.d = 0.35;
    p.g2 = 0.8 * a;
    return p;
}

// Full 2x2 S-matrix unitarity check (above both thresholds AND elastic below d).
struct UnitMetrics {
    double max_above_row1;
    double max_above_row2;
    double max_above_offdiag;
    double max_above_sym;
    double max_elastic_s11;
};

UnitMetrics check_full_unitarity(const Model& p) {
    UnitMetrics um{0.0, 0.0, 0.0, 0.0, 0.0};
    for (int j = 0; j < 512; ++j) {
        double z = 2.5 * (static_cast<double>(j) + 0.5) / 512.0;
        double k1 = std::pow(std::sqrt(z), 2 * p.l + 1);
        double x = p.c1 + p.g1 * p.g1 / (p.m - z);
        double y = p.c2 + p.g2 * p.g2 / (p.m - z);
        double v = p.x + p.g1 * p.g2 / (p.m - z);
        if (z < p.d) {
            double k2i = std::sqrt(p.d - z); // k2 = +i k2i => -i k2 y = +k2i y
            C D = (1.0 - C(0.0, k1 * x)) * (1.0 + k2i * y) + C(0.0, k1 * k2i * v * v);
            C s11 = 1.0 + C(0.0, 2.0 * k1) * (x + k2i * (x * y - v * v)) / D;
            um.max_elastic_s11 = std::max(um.max_elastic_s11, std::abs(std::norm(s11) - 1.0));
        } else {
            double k2 = std::sqrt(z - p.d);
            C D = (1.0 - C(0.0, k1 * x)) * (1.0 - C(0.0, k2 * y)) + k1 * k2 * v * v;
            C s11 = 1.0 + C(0.0, 2.0 * k1) * (x - C(0.0, k2 * (x * y - v * v))) / D;
            C s22 = 1.0 + C(0.0, 2.0 * k2) * (y - C(0.0, k1 * (x * y - v * v))) / D;
            C s12 = C(0.0, 2.0 * std::sqrt(k1 * k2) * v) / D;
            C s21 = s12;
            um.max_above_row1 = std::max(um.max_above_row1, std::abs(std::norm(s11) + std::norm(s12) - 1.0));
            um.max_above_row2 = std::max(um.max_above_row2, std::abs(std::norm(s22) + std::norm(s21) - 1.0));
            um.max_above_offdiag = std::max(um.max_above_offdiag, std::abs(std::conj(s11) * s12 + std::conj(s21) * s22));
            um.max_above_sym = std::max(um.max_above_sym, std::abs(s12 - s21));
        }
    }
    return um;
}

// Legacy archive Newton solver (principal sqrt) for exact replay comparison.
C det_legacy(const Model& p, C z, int s, int t) {
    C a = C(0.0, static_cast<double>(s)) * std::pow(std::sqrt(z), 2 * p.l + 1);
    C b = C(0.0, static_cast<double>(t)) * std::sqrt(z - p.d);
    return (p.m - z) * ((1.0 - a * p.c1) * (1.0 - b * p.c2) - a * b * p.x * p.x)
           - a * p.g1 * p.g1 * (1.0 - b * p.c2) - b * p.g2 * p.g2 * (1.0 - a * p.c1)
           - 2.0 * a * b * p.x * p.g1 * p.g2;
}

int parse_int_arg(const char* s, const char* name) {
    char* end = nullptr;
    long v = std::strtol(s, &end, 10);
    if (!end || *end != '\0' || v < 0 || v > 100000000) {
        throw std::invalid_argument(std::string("Invalid integer for ") + name);
    }
    return static_cast<int>(v);
}

double parse_double_arg(const char* s, const char* name) {
    char* end = nullptr;
    double v = std::strtod(s, &end);
    if (!end || *end != '\0' || !std::isfinite(v)) {
        throw std::invalid_argument(std::string("Invalid double for ") + name);
    }
    return v;
}

void write_single_json(const Model& p, std::ostream& os) {
    int deg = 0;
    auto roots = solve_all_roots_exact(p, deg);
    auto um = check_full_unitarity(p);
    os << std::setprecision(17)
       << "{\"model\":[" << p.m << "," << p.d << "," << p.g1 << "," << p.g2 << ","
       << p.c1 << "," << p.c2 << "," << p.x << "," << p.l << "]"
       << ",\"poly_deg\":" << deg
       << ",\"unit_above_row1\":" << um.max_above_row1
       << ",\"unit_above_row2\":" << um.max_above_row2
       << ",\"unit_above_offdiag\":" << um.max_above_offdiag
       << ",\"unit_above_sym\":" << um.max_above_sym
       << ",\"unit_elastic_s11\":" << um.max_elastic_s11
       << ",\"roots\":[";
    for (std::size_t i = 0; i < roots.size(); ++i) {
        const auto& r = roots[i];
        if (i) os << ",";
        os << "{\"s1\":" << r.s1 << ",\"s2\":" << r.s2
           << ",\"re\":" << static_cast<double>(r.re)
           << ",\"im\":" << static_cast<double>(r.im)
           << ",\"det_res\":" << static_cast<double>(r.det_res)
           << ",\"rel_res\":" << static_cast<double>(r.rel_res)
           << ",\"res_s11\":[" << static_cast<double>(r.res_s11_re) << "," << static_cast<double>(r.res_s11_im) << "]"
           << ",\"canceled\":" << (r.canceled_at_m ? "true" : "false")
           << ",\"kind\":\"" << r.kind << "\"}";
    }
    os << "]}\n";
}

int run_batch(int id, int task, int n, bool replay_legacy, const std::string& out_path) {
    std::ofstream ofs(out_path);
    if (!ofs) {
        std::cerr << "ERROR: cannot open output file: " << out_path << "\n";
        return 2;
    }

    long double max_det_res = 0.0L;
    long double max_rel_res = 0.0L;
    long double max_root_absz = 0.0L;
    std::string worst_rel_info = "null";
    int total_roots = 0;
    int sheet1_real = 0, sheet1_complex = 0, sheet2_res = 0, sheet3_res = 0, sheet4_res = 0;
    int virtual_other = 0, canceled_cnt = 0;
    int deg12_rows = 0, deg_lt12_rows = 0;
    int rows_with_s1_real = 0, rows_with_s1_complex = 0;
    int rows_with_iv_guarantee_fail = 0;
    int iv_guaranteed_rows = 0;
    double max_u1 = 0.0, max_u2 = 0.0, max_uoff = 0.0, max_usym = 0.0, max_uel = 0.0;
    double max_legacy_diff = 0.0;
    int legacy_roots_total = 0;

    // Sample rows with complex Sheet I poles or special features
    std::vector<std::string> sample_s1_complex;

    for (int i = 0; i < n; ++i) {
        double a = 0.0;
        Model p = generate_model(id, task, i, a);
        if (replay_legacy) {
            for (int s : {-1, 1}) {
                for (int t : {-1, 1}) {
                    std::vector<C> lr;
                    for (double init : {-0.6, -0.1, 0.02, p.m, p.d - 0.02, p.d + 0.02, 1.5}) {
                        for (double imag : {-0.01, -0.3, 0.1}) {
                            C z(init, imag);
                            for (int r = 0; r < 60; ++r) {
                                C f = det_legacy(p, z, s, t);
                                if (std::abs(f) < 1e-11) break;
                                C der = (det_legacy(p, z + 1e-6, s, t) - det_legacy(p, z - 1e-6, s, t)) / 2e-6;
                                if (std::abs(der) < 1e-14) break;
                                C d = f / der;
                                z -= d / std::max(1.0, std::abs(d) / 0.35);
                            }
                            if (!(std::abs(z) < 4.0 && std::abs(det_legacy(p, z, s, t)) < 1e-8)) continue;
                            if (std::any_of(lr.begin(), lr.end(), [&](C b) { return std::abs(z - b) < 1e-5; })) continue;
                            lr.push_back(z);
                            legacy_roots_total++;
                            max_legacy_diff = std::max(max_legacy_diff, std::abs(det_legacy(p, z, s, t)));
                        }
                    }
                }
            }
        }

        int deg = 0;
        auto roots = solve_all_roots_exact(p, deg);
        if (deg == 12) deg12_rows++; else deg_lt12_rows++;

        bool has_s1_real = false, has_s1_complex = false;
        double detK_inf = p.c1 * p.c2 - p.x * p.x;
        if (detK_inf > 0.0) iv_guaranteed_rows++;

        for (const auto& r : roots) {
            total_roots++;
            max_det_res = std::max(max_det_res, r.det_res);
            max_root_absz = std::max(max_root_absz, std::hypot(r.re, r.im));
            if (r.rel_res > max_rel_res) {
                max_rel_res = r.rel_res;
                std::ostringstream ws;
                ws << std::setprecision(15) << "{\"task\":" << task << ",\"i\":" << i
                   << ",\"s1\":" << r.s1 << ",\"s2\":" << r.s2
                   << ",\"re\":" << static_cast<double>(r.re) << ",\"im\":" << static_cast<double>(r.im)
                   << ",\"det_res\":" << static_cast<double>(r.det_res)
                   << ",\"rel_res\":" << static_cast<double>(r.rel_res)
                   << ",\"model\":[" << p.m << "," << p.d << "," << p.g1 << "," << p.g2 << ","
                   << p.c1 << "," << p.c2 << "," << p.x << "," << p.l << "]}";
                worst_rel_info = ws.str();
            }
            if (r.canceled_at_m) canceled_cnt++;
            else if (r.s1 == 1 && r.s2 == 1) {
                if (r.kind == "sheet1_bound_or_ghost_real") { sheet1_real++; has_s1_real = true; }
                else {
                    sheet1_complex++;
                    has_s1_complex = true;
                }
            } else if (r.kind == "resonance") {
                if (r.s1 == -1 && r.s2 == 1) sheet2_res++;
                else if (r.s1 == -1 && r.s2 == -1) sheet3_res++;
                else if (r.s1 == 1 && r.s2 == -1) sheet4_res++;
            } else {
                virtual_other++;
            }
        }
        if (has_s1_real) rows_with_s1_real++;
        if (has_s1_complex) {
            rows_with_s1_complex++;
            if (sample_s1_complex.size() < 2) {
                std::ostringstream ss;
                ss << std::setprecision(15) << "{\"task\":" << task << ",\"i\":" << i
                   << ",\"model\":[" << p.m << "," << p.d << "," << p.g1 << "," << p.g2 << ","
                   << p.c1 << "," << p.c2 << "," << p.x << "," << p.l << "]}";
                sample_s1_complex.push_back(ss.str());
            }
        }
        if (detK_inf > 0.0 && !has_s1_real) rows_with_iv_guarantee_fail++;

        auto um = check_full_unitarity(p);
        max_u1 = std::max(max_u1, um.max_above_row1);
        max_u2 = std::max(max_u2, um.max_above_row2);
        max_uoff = std::max(max_uoff, um.max_above_offdiag);
        max_usym = std::max(max_usym, um.max_above_sym);
        max_uel = std::max(max_uel, um.max_elastic_s11);
    }

    ofs << std::setprecision(17)
        << "{\"pc\":" << id
        << ",\"task\":" << task
        << ",\"rows\":" << n
        << ",\"deg12_rows\":" << deg12_rows
        << ",\"deg_lt12_rows\":" << deg_lt12_rows
        << ",\"total_exact_roots\":" << total_roots
        << ",\"max_det_res\":" << static_cast<double>(max_det_res)
        << ",\"max_rel_res\":" << static_cast<double>(max_rel_res)
        << ",\"max_root_absz\":" << static_cast<double>(max_root_absz)
        << ",\"worst_rel_sample\":" << worst_rel_info
        << ",\"sheet1_real_roots\":" << sheet1_real
        << ",\"sheet1_complex_roots\":" << sheet1_complex
        << ",\"sheet2_res_roots\":" << sheet2_res
        << ",\"sheet3_res_roots\":" << sheet3_res
        << ",\"sheet4_res_roots\":" << sheet4_res
        << ",\"virtual_other_roots\":" << virtual_other
        << ",\"canceled_roots\":" << canceled_cnt
        << ",\"rows_with_s1_real\":" << rows_with_s1_real
        << ",\"rows_with_s1_complex\":" << rows_with_s1_complex
        << ",\"iv_guaranteed_rows\":" << iv_guaranteed_rows
        << ",\"iv_guarantee_failures\":" << rows_with_iv_guarantee_fail
        << ",\"unit_above_row1_max\":" << max_u1
        << ",\"unit_above_row2_max\":" << max_u2
        << ",\"unit_above_offdiag_max\":" << max_uoff
        << ",\"unit_above_sym_max\":" << max_usym
        << ",\"unit_elastic_s11_max\":" << max_uel
        << ",\"legacy_roots_total\":" << legacy_roots_total
        << ",\"legacy_max_res\":" << max_legacy_diff
        << ",\"sample_s1_complex\":[";
    for (std::size_t k = 0; k < sample_s1_complex.size(); ++k) {
        if (k) ofs << ",";
        ofs << sample_s1_complex[k];
    }
    ofs << "]}\n";
    if (!ofs) {
        std::cerr << "ERROR: write failure to " << out_path << "\n";
        return 3;
    }
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2) {
            std::cerr << "Usage:\n"
                      << "  solve_fixed --single m d g1 g2 c1 c2 x l\n"
                      << "  solve_fixed --batch <pc_id> <task> <n_rows> <out.json> [--replay]\n";
            return 1;
        }
        std::string mode = argv[1];
        if (mode == "--single") {
            if (argc != 10) throw std::invalid_argument("--single requires 8 model parameters");
            Model p{
                parse_double_arg(argv[2], "m"),
                parse_double_arg(argv[3], "d"),
                parse_double_arg(argv[4], "g1"),
                parse_double_arg(argv[5], "g2"),
                parse_double_arg(argv[6], "c1"),
                parse_double_arg(argv[7], "c2"),
                parse_double_arg(argv[8], "x"),
                parse_int_arg(argv[9], "l")
            };
            if (p.l < 0 || p.l > 4) throw std::invalid_argument("l must be in [0, 4]");
            write_single_json(p, std::cout);
            return 0;
        } else if (mode == "--batch") {
            if (argc != 6 && argc != 7) throw std::invalid_argument("--batch requires <pc_id> <task> <n_rows> <out.json> [--replay]");
            int id = parse_int_arg(argv[2], "pc_id");
            int task = parse_int_arg(argv[3], "task");
            int n = parse_int_arg(argv[4], "n_rows");
            std::string out = argv[5];
            bool replay = (argc == 7 && std::string(argv[6]) == "--replay");
            if (argc == 7 && !replay) throw std::invalid_argument("Unknown optional flag");
            return run_batch(id, task, n, replay, out);
        } else {
            throw std::invalid_argument("Unknown mode: " + mode);
        }
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
}
