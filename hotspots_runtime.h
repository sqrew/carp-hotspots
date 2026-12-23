#ifndef CARP_HOTSPOTS_RUNTIME_H
#define CARP_HOTSPOTS_RUNTIME_H

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * carp-hotspots / hotspots_runtime.h
 * Zero-GC C99 Spectral Solver, IFT Reverse-Mode Discrete Adjoint Optimizer,
 * Isotonic Starlike PAVA Projector, 2D Convex-Barrel Probe, & Outward-Rounded
 * IEEE-754 Interval LDL^T Proof Certifier (`fesetround`).
 * ============================================================================ */

#define CH_MAX_N 512

/* ----------------------------------------------------------------------------
 * 1. Compiler-Barrier IEEE-754 Directed-Rounding Interval Arithmetic (`[lo, hi]`)
 *    `noinline` + `volatile` prevents GCC/Clang from hoisting ops across
 *    `fesetround(FE_DOWNWARD / FE_UPWARD)` even under `-O3`.
 * ---------------------------------------------------------------------------- */
typedef struct {
    double lo;
    double hi;
} ChIv;

static inline ChIv ch_iv_point(double x) {
    ChIv r;
    r.lo = x;
    r.hi = x;
    return r;
}

static inline ChIv ch_iv_make(double lo, double hi) {
    ChIv r;
    r.lo = lo;
    r.hi = hi;
    return r;
}

__attribute__((noinline)) static double ch_op_add_dn(double a, double b) {
    volatile double va = a, vb = b;
    fesetround(FE_DOWNWARD);
    volatile double vr = va + vb;
    fesetround(FE_TONEAREST);
    return vr;
}

__attribute__((noinline)) static double ch_op_add_up(double a, double b) {
    volatile double va = a, vb = b;
    fesetround(FE_UPWARD);
    volatile double vr = va + vb;
    fesetround(FE_TONEAREST);
    return vr;
}

__attribute__((noinline)) static double ch_op_sub_dn(double a, double b) {
    volatile double va = a, vb = b;
    fesetround(FE_DOWNWARD);
    volatile double vr = va - vb;
    fesetround(FE_TONEAREST);
    return vr;
}

__attribute__((noinline)) static double ch_op_sub_up(double a, double b) {
    volatile double va = a, vb = b;
    fesetround(FE_UPWARD);
    volatile double vr = va - vb;
    fesetround(FE_TONEAREST);
    return vr;
}

__attribute__((noinline)) static double ch_op_mul_dn(double a, double b) {
    volatile double va = a, vb = b;
    fesetround(FE_DOWNWARD);
    volatile double vr = va * vb;
    fesetround(FE_TONEAREST);
    return vr;
}

__attribute__((noinline)) static double ch_op_mul_up(double a, double b) {
    volatile double va = a, vb = b;
    fesetround(FE_UPWARD);
    volatile double vr = va * vb;
    fesetround(FE_TONEAREST);
    return vr;
}

__attribute__((noinline)) static double ch_op_div_dn(double a, double b) {
    volatile double va = a, vb = b;
    fesetround(FE_DOWNWARD);
    volatile double vr = va / vb;
    fesetround(FE_TONEAREST);
    return vr;
}

__attribute__((noinline)) static double ch_op_div_up(double a, double b) {
    volatile double va = a, vb = b;
    fesetround(FE_UPWARD);
    volatile double vr = va / vb;
    fesetround(FE_TONEAREST);
    return vr;
}

__attribute__((noinline)) static double ch_op_sqrt_dn(double a) {
    if (a <= 0.0) return 0.0;
    volatile double va = a;
    fesetround(FE_DOWNWARD);
    volatile double vr = sqrt(va);
    fesetround(FE_TONEAREST);
    return vr;
}

__attribute__((noinline)) static double ch_op_sqrt_up(double a) {
    if (a <= 0.0) return 0.0;
    volatile double va = a;
    fesetround(FE_UPWARD);
    volatile double vr = sqrt(va);
    fesetround(FE_TONEAREST);
    return vr;
}

static inline ChIv ch_iv_add(ChIv a, ChIv b) {
    return ch_iv_make(ch_op_add_dn(a.lo, b.lo), ch_op_add_up(a.hi, b.hi));
}

static inline ChIv ch_iv_sub(ChIv a, ChIv b) {
    return ch_iv_make(ch_op_sub_dn(a.lo, b.hi), ch_op_sub_up(a.hi, b.lo));
}

static inline ChIv ch_iv_mul(ChIv a, ChIv b) {
    double p1 = ch_op_mul_dn(a.lo, b.lo);
    double p2 = ch_op_mul_dn(a.lo, b.hi);
    double p3 = ch_op_mul_dn(a.hi, b.lo);
    double p4 = ch_op_mul_dn(a.hi, b.hi);
    double lo = p1;
    if (p2 < lo) lo = p2;
    if (p3 < lo) lo = p3;
    if (p4 < lo) lo = p4;

    double q1 = ch_op_mul_up(a.lo, b.lo);
    double q2 = ch_op_mul_up(a.lo, b.hi);
    double q3 = ch_op_mul_up(a.hi, b.lo);
    double q4 = ch_op_mul_up(a.hi, b.hi);
    double hi = q1;
    if (q2 > hi) hi = q2;
    if (q3 > hi) hi = q3;
    if (q4 > hi) hi = q4;
    return ch_iv_make(lo, hi);
}

/* Exact outward-rounded interval square a^2 >= 0 (never negative even if a straddles 0!) */
static inline ChIv ch_iv_sqr(ChIv a) {
    if (a.lo >= 0.0) {
        return ch_iv_make(ch_op_mul_dn(a.lo, a.lo), ch_op_mul_up(a.hi, a.hi));
    } else if (a.hi <= 0.0) {
        return ch_iv_make(ch_op_mul_dn(a.hi, a.hi), ch_op_mul_up(a.lo, a.lo));
    } else {
        double q1 = ch_op_mul_up(a.lo, a.lo);
        double q2 = ch_op_mul_up(a.hi, a.hi);
        return ch_iv_make(0.0, (q1 > q2) ? q1 : q2);
    }
}

/* Outward-rounded power x^p for x in [0, 1] and integer/real p >= 0 */
static inline ChIv ch_iv_pow_unit(ChIv x, int p) {
    if (p <= 0) return ch_iv_point(1.0);
    ChIv acc = ch_iv_point(1.0);
    ChIv base = x;
    int e = p;
    while (e > 0) {
        if (e & 1) acc = ch_iv_mul(acc, base);
        e >>= 1;
        if (e > 0) base = ch_iv_mul(base, base);
    }
    return acc;
}

static inline ChIv ch_iv_div_pos(ChIv a, ChIv b) {
    /* Requires b.lo > 0 */
    double lo = (a.lo >= 0.0) ? ch_op_div_dn(a.lo, b.hi) : ch_op_div_dn(a.lo, b.lo);
    double hi = (a.hi >= 0.0) ? ch_op_div_up(a.hi, b.lo) : ch_op_div_up(a.hi, b.hi);
    return ch_iv_make(lo, hi);
}

/* ----------------------------------------------------------------------------
 * 2. Symmetric Tridiagonal QL Eigensolver (O(N^2), Zero External Dependencies)
 *    Computes all eigenvalues & eigenvectors of diag(d) + offdiag(e).
 * ---------------------------------------------------------------------------- */
static int ch_tridiag_ql(int n, double* d, double* e, double* Z) {
    /* Z is n x n row-major: Z[row * n + col] = col-th eigenvector at row */
    for (int i = 0; i < n * n; i++) Z[i] = 0.0;
    for (int i = 0; i < n; i++) Z[i * n + i] = 1.0;
    e[n - 1] = 0.0;

    for (int l = 0; l < n; l++) {
        int iter = 0;
        int m;
        do {
            for (m = l; m < n - 1; m++) {
                double dd = fabs(d[m]) + fabs(d[m + 1]);
                if (fabs(e[m]) <= 1e-15 * dd) break;
            }
            if (m != l) {
                if (++iter > 120) return -1;
                double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                double r = hypot(g, 1.0);
                g = d[m] - d[l] + e[l] / (g + (g >= 0.0 ? fabs(r) : -fabs(r)));
                double s = 1.0, c = 1.0, p = 0.0;
                int i;
                for (i = m - 1; i >= l; i--) {
                    double f = s * e[i];
                    double b = c * e[i];
                    r = hypot(f, g);
                    e[i + 1] = r;
                    if (r == 0.0) {
                        d[i + 1] -= p;
                        e[m] = 0.0;
                        break;
                    }
                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                    for (int k = 0; k < n; k++) {
                        double fz = Z[k * n + (i + 1)];
                        Z[k * n + (i + 1)] = s * Z[k * n + i] + c * fz;
                        Z[k * n + i] = c * Z[k * n + i] - s * fz;
                    }
                }
                if (r == 0.0 && i >= l) continue;
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        } while (m != l);
    }

    /* Sort eigenvalues ascending */
    for (int i = 0; i < n - 1; i++) {
        int k = i;
        double p = d[i];
        for (int j = i + 1; j < n; j++) {
            if (d[j] < p) {
                k = j;
                p = d[j];
            }
        }
        if (k != i) {
            d[k] = d[i];
            d[i] = p;
            for (int row = 0; row < n; row++) {
                double tmp = Z[row * n + i];
                Z[row * n + i] = Z[row * n + k];
                Z[row * n + k] = tmp;
            }
        }
    }
    return 0;
}

/* ----------------------------------------------------------------------------
 * 3. Exact d-Dimensional Starlike/Convex-Homotopy Radial & Dipole FVM Model
 *
 *    Domain Omega_d(R, m) subset R^d (for any continuous d >= 3.0):
 *      - Inner ball r in [0, 1]: m(r) = 1.0 (full solid angle)
 *      - Outer shell r in [1, R]: monotone non-increasing solid-angle fill
 *        1.0 >= m(r_1) >= m(r_2) >= ... >= theta_min > 0 (100% starlike;
 *        m(r) == 1.0 everywhere is the 100% convex d-ball B_d(R)).
 *      - Effective tangential conductivity on S^{d-1} uses the exact isotropic
 *        Maxwell / Hashin-Shtrikman homogenization law:
 *          A_HS(m; d) = m * (d - 2) / ((d - 1) - m)
 *        which reduces to Atar-Burdzy's 0.5*theta as m->0 at d=3 and 1.0 at m=1!
 * ---------------------------------------------------------------------------- */
static void ch_build_starball_ops(
    int N, double dim_d, double R_max, const double* m_prof,
    double* mc_out, double* mf_out, double* ma_out, int* ibnd_out
) {
    double dr = R_max / (double)N;
    int ib = N - 1;
    for (int i = 0; i < N; i++) {
        if (m_prof[i] < 0.999999 && i < ib) ib = i;
        double rn_lo = ((double)i * dr) / R_max;
        double rn_hi = ((double)(i + 1) * dr) / R_max;
        /* Cell measure int_{r_lo}^{r_hi} (r/R)^{d-1} dr = R * (rn_hi^d - rn_lo^d)/d */
        double geom_c = R_max * (pow(rn_hi, dim_d) - pow(rn_lo, dim_d)) / dim_d;
        if (geom_c < 1e-290) geom_c = 1e-290;
        mc_out[i] = m_prof[i] * geom_c;

        /* Angular Hashin-Shtrikman stiffness on S^{d-1}:
         * int (d-1) * A_HS(m) * (r/R)^{d-3} / R^2 dr */
        double mp = m_prof[i];
        double denom = (dim_d - 1.0) - mp;
        if (denom < 1e-12) denom = 1e-12;
        double a_hs = mp * (dim_d - 2.0) / denom;
        double geom_a = (pow(rn_hi, dim_d - 2.0) - pow(rn_lo, dim_d - 2.0)) / (dim_d - 2.0);
        ma_out[i] = ((dim_d - 1.0) * a_hs / R_max) * geom_a;
    }
    for (int i = 0; i < N - 1; i++) {
        double rn_hi = ((double)(i + 1) * dr) / R_max;
        double mp_f = 0.5 * (m_prof[i] + m_prof[i + 1]);
        double c = mp_f * pow(rn_hi, dim_d - 1.0) / dr;
        if (c < 1e-290) c = 1e-290;
        mf_out[i] = c;
    }
    *ibnd_out = ib;
}

/* Out[0] = mu_rad1, Out[1] = mu_rad2, Out[2] = mu_dip1,
 * Out[3] = hs_ratio_pos (u(0) / max_{r>=r_bnd} u),
 * Out[4] = hs_ratio_abs (u(0) / max_{r>=r_bnd} |u|),
 * Out[5] = 1.0 if (mu_rad1 < mu_dip1 && hs_ratio_pos > 1.0) else 0.0 */
static int ch_solve_starball_c(
    int N, double dim_d, double R_max, const double* m_prof,
    double* u_rad_out, double* u_dip_out, double* summary_out
) {
    if (N < 8 || N > CH_MAX_N) return -1;
    double mc[CH_MAX_N], mf[CH_MAX_N], ma[CH_MAX_N];
    int ibnd = N - 1;
    ch_build_starball_ops(N, dim_d, R_max, m_prof, mc, mf, ma, &ibnd);

    double inv_sq[CH_MAX_N];
    for (int i = 0; i < N; i++) inv_sq[i] = 1.0 / sqrt(mc[i]);

    double* Z = (double*)malloc((size_t)(N * N) * sizeof(double));
    if (!Z) return -1;

    /* 1. Radial l=0 problem */
    double d0[CH_MAX_N], e0[CH_MAX_N];
    for (int i = 0; i < N; i++) {
        double diag = 0.0;
        if (i > 0) diag += mf[i - 1];
        if (i < N - 1) diag += mf[i];
        d0[i] = diag * inv_sq[i] * inv_sq[i];
        e0[i] = (i < N - 1) ? (-mf[i] * inv_sq[i] * inv_sq[i + 1]) : 0.0;
    }
    if (ch_tridiag_ql(N, d0, e0, Z) != 0) {
        free(Z);
        return -1;
    }
    double mu_rad1 = d0[1];
    double mu_rad2 = d0[2];
    for (int i = 0; i < N; i++) u_rad_out[i] = Z[i * N + 1] * inv_sq[i];
    if (u_rad_out[0] < 0.0) {
        for (int i = 0; i < N; i++) u_rad_out[i] = -u_rad_out[i];
    }

    /* 2. Dipole l=1 problem */
    double d1[CH_MAX_N], e1[CH_MAX_N];
    for (int i = 0; i < N; i++) {
        double diag = ma[i];
        if (i > 0) diag += mf[i - 1];
        if (i < N - 1) diag += mf[i];
        d1[i] = diag * inv_sq[i] * inv_sq[i];
        e1[i] = (i < N - 1) ? (-mf[i] * inv_sq[i] * inv_sq[i + 1]) : 0.0;
    }
    if (ch_tridiag_ql(N, d1, e1, Z) != 0) {
        free(Z);
        return -1;
    }
    double mu_dip1 = d1[0];
    for (int i = 0; i < N; i++) u_dip_out[i] = Z[i * N + 0] * inv_sq[i];
    if (u_dip_out[N - 1] < 0.0) {
        for (int i = 0; i < N; i++) u_dip_out[i] = -u_dip_out[i];
    }
    free(Z);

    double max_bnd_pos = -1e300;
    double max_bnd_abs = 0.0;
    double max_all_pos = -1e300;
    for (int i = 0; i < N; i++) {
        if (u_rad_out[i] > max_all_pos) max_all_pos = u_rad_out[i];
        if (i >= ibnd) {
            if (u_rad_out[i] > max_bnd_pos) max_bnd_pos = u_rad_out[i];
            if (fabs(u_rad_out[i]) > max_bnd_abs) max_bnd_abs = fabs(u_rad_out[i]);
        }
    }
    double hs_pos = (max_bnd_pos > 1e-15) ? (max_all_pos / max_bnd_pos) : 99.0;
    double hs_abs = (max_bnd_abs > 1e-15) ? (max_all_pos / max_bnd_abs) : 99.0;

    summary_out[0] = mu_rad1;
    summary_out[1] = mu_rad2;
    summary_out[2] = mu_dip1;
    summary_out[3] = hs_pos;
    summary_out[4] = hs_abs;
    summary_out[5] = (mu_rad1 < mu_dip1 - 1e-7 && hs_pos > 1.00001) ? 1.0 : 0.0;
    return 0;
}

/* ----------------------------------------------------------------------------
 * 4. Reverse-Mode Discrete IFT Eigenvalue + Eigenfunction Adjoint Optimizer
 *    & Pool-Adjacent-Violators (PAVA) Monotone Starlike Projector!
 *
 *    Smooth Objective maximized wrt outer profile m[i] (i >= i_core):
 *      J(m) = u(0) / S_tau(u_bnd) - pen_w * softplus(mu_rad1 + gap_tgt - mu_dip1)
 *    where S_tau(u_bnd) = (1/tau) * log( sum_{i >= i_core} exp(tau * u_i) )
 *    is the smooth LogSumExp boundary maximum!
 *
 *    IFT Discrete Adjoint:
 *      Given A0(m) u = mu_rad M(m) u  with u^T M u = 1:
 *      1) Solve singular-projected adjoint linear system:
 *           (A0 - mu_rad M) lam_u = P_u (dJ / du),   with lam_u^T M u = 0
 *      2) Accumulate exact parameter gradient dJ/dm_k from:
 *           -lam_u^T (dA0/dm_k - mu_rad dM/dm_k) u
 *           - 0.5 * (u^T dM/dm_k u) * (u^T (dJ/du))
 *           + (dJ/dmu_rad) * u^T (dA0/dm_k - mu_rad dM/dm_k) u
 *           + (dJ/dmu_dip) * v^T (dA1/dm_k - mu_dip dM/dm_k) v
 * ---------------------------------------------------------------------------- */
static void ch_pava_monotone_decreasing(int n, double* x, double lo_bnd, double hi_bnd) {
    /* Projects x[0..n-1] in L2 onto hi_bnd >= y[0] >= y[1] >= ... >= y[n-1] >= lo_bnd */
    double val[CH_MAX_N];
    int cnt[CH_MAX_N];
    int start[CH_MAX_N];
    int top = 0;
    for (int i = 0; i < n; i++) {
        val[top] = x[i];
        cnt[top] = 1;
        start[top] = i;
        while (top > 0 && val[top - 1] < val[top]) {
            int c_tot = cnt[top - 1] + cnt[top];
            val[top - 1] = (val[top - 1] * cnt[top - 1] + val[top] * cnt[top]) / (double)c_tot;
            cnt[top - 1] = c_tot;
            top--;
        }
        top++;
    }
    for (int b = 0; b < top; b++) {
        double v = val[b];
        if (v > hi_bnd) v = hi_bnd;
        if (v < lo_bnd) v = lo_bnd;
        for (int j = 0; j < cnt[b]; j++) {
            x[start[b] + j] = v;
        }
    }
}

static double ch_adjoint_grad_starball_c(
    int N, double dim_d, double R_max, int i_core,
    double tau_lse, double gap_tgt, double pen_w,
    const double* m_prof, double* grad_m_out
) {
    for (int i = 0; i < N; i++) grad_m_out[i] = 0.0;
    if (N < 8 || N > CH_MAX_N || i_core < 1 || i_core >= N) return 0.0;

    double dr = R_max / (double)N;
    double geom_c[CH_MAX_N], geom_f[CH_MAX_N], geom_a[CH_MAX_N];
    double mc[CH_MAX_N], mf[CH_MAX_N], ma[CH_MAX_N], d_ma_dm[CH_MAX_N];

    for (int i = 0; i < N; i++) {
        double rn_lo = ((double)i * dr) / R_max;
        double rn_hi = ((double)(i + 1) * dr) / R_max;
        double gc = R_max * (pow(rn_hi, dim_d) - pow(rn_lo, dim_d)) / dim_d;
        if (gc < 1e-290) gc = 1e-290;
        geom_c[i] = gc;
        mc[i] = m_prof[i] * gc;

        double mp = m_prof[i];
        double D1 = dim_d - 1.0;
        double D2 = dim_d - 2.0;
        double den = D1 - mp;
        if (den < 1e-12) den = 1e-12;
        double a_hs = mp * D2 / den;
        /* d/dm [ m*(d-2)/((d-1)-m) ] = (d-2)*(d-1) / ((d-1)-m)^2 */
        double da_hs = (D2 * D1) / (den * den);
        double ga = ((D1 / R_max) * (pow(rn_hi, D2) - pow(rn_lo, D2)) / D2);
        geom_a[i] = ga;
        ma[i] = ga * a_hs;
        d_ma_dm[i] = ga * da_hs;
    }
    for (int i = 0; i < N - 1; i++) {
        double rn_hi = ((double)(i + 1) * dr) / R_max;
        geom_f[i] = pow(rn_hi, dim_d - 1.0) / dr;
        mf[i] = 0.5 * (m_prof[i] + m_prof[i + 1]) * geom_f[i];
    }

    double u[CH_MAX_N], v[CH_MAX_N], sum[6];
    if (ch_solve_starball_c(N, dim_d, R_max, m_prof, u, v, sum) != 0) return 0.0;
    double mu_rad = sum[0];
    double mu_dip = sum[2];
    /* Note: ch_solve_starball_c already returns M-orthonormal u (u^T M u = 1) and v (v^T M v = 1) */

    /* 1. Forward Smooth Objective J */
    double u_max_b = -1e300;
    for (int i = i_core; i < N; i++) {
        if (u[i] > u_max_b) u_max_b = u[i];
    }
    double lse_sum = 0.0;
    for (int i = i_core; i < N; i++) {
        lse_sum += exp(tau_lse * (u[i] - u_max_b));
    }
    double S_bnd = u_max_b + log(lse_sum) / tau_lse;
    /* Guard positivity of S_bnd using soft shift if needed; for R in [1.4..6], S_bnd > 0 */
    double S_safe = (S_bnd > 1e-8) ? S_bnd : 1e-8;
    double ratio_smooth = u[0] / S_safe;

    double viol = (mu_rad + gap_tgt) - mu_dip;
    double sp_beta = 25.0;
    double pen = 0.0;
    double dpen_dviol = 0.0;
    if (sp_beta * viol > 40.0) {
        pen = pen_w * viol;
        dpen_dviol = pen_w;
    } else if (sp_beta * viol > -40.0) {
        double ez = exp(sp_beta * viol);
        pen = pen_w * log(1.0 + ez) / sp_beta;
        dpen_dviol = pen_w * (ez / (1.0 + ez));
    }
    double J = ratio_smooth - pen;

    /* 2. Partial derivatives dJ/du, dJ/dmu_rad, dJ/dmu_dip */
    double dJ_du[CH_MAX_N];
    for (int i = 0; i < N; i++) dJ_du[i] = 0.0;
    dJ_du[0] += 1.0 / S_safe;
    for (int i = i_core; i < N; i++) {
        double w_i = exp(tau_lse * (u[i] - u_max_b)) / lse_sum;
        dJ_du[i] -= (u[0] / (S_safe * S_safe)) * w_i;
    }
    double dJ_dmu_rad = -dpen_dviol;
    double dJ_dmu_dip = +dpen_dviol;

    /* 3. Solve singular IFT system (A0 - mu_rad M) lam_u = rhs_proj
     *    using full spectral pseudoinverse of A0 (exact to machine precision, O(N^2)!) */
    double u_dot_dJ = 0.0;
    for (int i = 0; i < N; i++) u_dot_dJ += u[i] * dJ_du[i];

    double inv_sq[CH_MAX_N];
    for (int i = 0; i < N; i++) inv_sq[i] = 1.0 / sqrt(mc[i]);
    double d0[CH_MAX_N], e0[CH_MAX_N];
    for (int i = 0; i < N; i++) {
        double diag = 0.0;
        if (i > 0) diag += mf[i - 1];
        if (i < N - 1) diag += mf[i];
        d0[i] = diag * inv_sq[i] * inv_sq[i];
        e0[i] = (i < N - 1) ? (-mf[i] * inv_sq[i] * inv_sq[i + 1]) : 0.0;
    }
    double* Z = (double*)malloc((size_t)(N * N) * sizeof(double));
    if (!Z) return J;
    ch_tridiag_ql(N, d0, e0, Z);

    /* In M-orthonormal basis phi_a[i] = Z[i*N + a] * inv_sq[i]:
     * lam_u = sum_{a != 1} (phi_a^T dJ_du) / (mu_a - mu_rad) * phi_a */
    double lam_u[CH_MAX_N];
    for (int i = 0; i < N; i++) lam_u[i] = 0.0;
    for (int a = 0; a < N; a++) {
        if (a == 1) continue;
        double diff = d0[a] - mu_rad;
        if (fabs(diff) < 1e-11) continue;
        double proj = 0.0;
        for (int i = 0; i < N; i++) {
            double phi_ai = Z[i * N + a] * inv_sq[i];
            proj += phi_ai * dJ_du[i];
        }
        double coef = proj / diff;
        for (int i = 0; i < N; i++) {
            lam_u[i] += coef * Z[i * N + a] * inv_sq[i];
        }
    }
    free(Z);

    /* 4. Exact parameter sensitivities dJ / dm[k] for all k = 0..N-1 */
    for (int k = 0; k < N; k++) {
        double g = 0.0;
        /* Contribution from dM/dm_k (diagonal entry k has d(mc_k)/dm_k = geom_c[k]):
         *   + mu_rad * lam_u[k] * geom_c[k] * u[k]
         *   - 0.5 * u_dot_dJ * geom_c[k] * u[k]^2
         *   - dJ_dmu_rad * mu_rad * geom_c[k] * u[k]^2
         *   - dJ_dmu_dip * mu_dip * geom_c[k] * v[k]^2 */
        g += mu_rad * lam_u[k] * geom_c[k] * u[k];
        g -= 0.5 * u_dot_dJ * geom_c[k] * u[k] * u[k];
        g -= dJ_dmu_rad * mu_rad * geom_c[k] * u[k] * u[k];
        g -= dJ_dmu_dip * mu_dip * geom_c[k] * v[k] * v[k];

        /* Contribution from d(ma_k)/dm_k in dipole stiffness A1: */
        g += dJ_dmu_dip * d_ma_dm[k] * v[k] * v[k];

        /* Contribution from face conductances mf[f] where f = k-1 and f = k:
         * Each face f has d(mf[f])/dm_k = 0.5 * geom_f[f], contributing:
         *   0.5 * geom_f[f] * [ -(lam_u[f] - lam_u[f+1])*(u[f] - u[f+1])
         *                       + dJ_dmu_rad * (u[f] - u[f+1])^2
         *                       + dJ_dmu_dip * (v[f] - v[f+1])^2 ] */
        if (k > 0) {
            int f = k - 1;
            double du = u[f] - u[f + 1];
            double dv = v[f] - v[f + 1];
            double dl = lam_u[f] - lam_u[f + 1];
            g += 0.5 * geom_f[f] * (-dl * du + dJ_dmu_rad * du * du + dJ_dmu_dip * dv * dv);
        }
        if (k < N - 1) {
            int f = k;
            double du = u[f] - u[f + 1];
            double dv = v[f] - v[f + 1];
            double dl = lam_u[f] - lam_u[f + 1];
            g += 0.5 * geom_f[f] * (-dl * du + dJ_dmu_rad * du * du + dJ_dmu_dip * dv * dv);
        }
        grad_m_out[k] = (k < i_core) ? 0.0 : g;
    }
    return J;
}

static double ch_optimize_starball_adjoint_c(
    int N, double dim_d, double R_max, double theta_min,
    int steps, double lr, double gap_tgt,
    double* m_prof_inout, double* summary_out
) {
    double dr = R_max / (double)N;
    int i_core = 0;
    for (int i = 0; i < N; i++) {
        if (((double)i + 0.5) * dr < 1.0) {
            m_prof_inout[i] = 1.0;
            i_core = i + 1;
        }
    }
    double grad[CH_MAX_N], m_try[CH_MAX_N], u_tmp[CH_MAX_N], v_tmp[CH_MAX_N];
    double J_curr = ch_adjoint_grad_starball_c(N, dim_d, R_max, i_core, 24.0, gap_tgt, 6.0, m_prof_inout, grad);

    for (int it = 0; it < steps; it++) {
        double gmax = 1e-12;
        for (int i = i_core; i < N; i++) {
            if (fabs(grad[i]) > gmax) gmax = fabs(grad[i]);
        }
        double step = lr / gmax;
        bool accepted = false;
        for (int ls = 0; ls < 8; ls++) {
            for (int i = 0; i < i_core; i++) m_try[i] = 1.0;
            for (int i = i_core; i < N; i++) m_try[i] = m_prof_inout[i] + step * grad[i];
            ch_pava_monotone_decreasing(N - i_core, &m_try[i_core], theta_min, 0.98);
            double sum_try[6];
            if (ch_solve_starball_c(N, dim_d, R_max, m_try, u_tmp, v_tmp, sum_try) != 0 ||
                sum_try[0] + 0.25 * gap_tgt >= sum_try[2]) {
                step *= 0.5;
                continue;
            }
            double g_try[CH_MAX_N];
            double J_try = ch_adjoint_grad_starball_c(N, dim_d, R_max, i_core, 24.0, gap_tgt, 6.0, m_try, g_try);
            if (J_try >= J_curr) {
                memcpy(m_prof_inout, m_try, (size_t)N * sizeof(double));
                memcpy(grad, g_try, (size_t)N * sizeof(double));
                J_curr = J_try;
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if (!accepted) break;
    }
    ch_solve_starball_c(N, dim_d, R_max, m_prof_inout, u_tmp, v_tmp, summary_out);
    return J_curr;
}

/* ----------------------------------------------------------------------------
 * 5. Rigorous Outward-Rounded IEEE-754 Interval Proof Certifier (`fesetround`)
 *
 *    Proves mathematically on the discrete conservative operator (A0, A1, M):
 *      (1) Interval Rayleigh quotient enclosure [mu_rad_lo, mu_rad_hi] on
 *          exact M-projected u_orth = u - (1^T M u / 1^T M 1) * 1.
 *      (2) Interval LDL^T Sylvester Inertia Proof that A1 - mu_dip_lo * M > 0
 *          (0 negative pivots => ALL dipole eigenvalues > mu_dip_lo > mu_rad_hi!).
 *      (3) Interval LDL^T Sylvester Inertia Proof that A0 - mu_rad2_lo * M
 *          has AT MOST 2 negative pivots (since mu0=0 and mu_rad1 < mu_rad2_lo,
 *          proves simplicity mu_rad2 > mu_rad2_lo > mu_rad_hi!).
 *      (4) Davis-Kahan / Kato-Temple L_inf eigenfunction error bound:
 *            ||u_true - u_orth||_M <= ||(A0 - mu_mid M) u_orth||_{M^{-1}} / gap_lo
 *            => err_inf = err_M / sqrt(min_i M_i.lo)
 *          and verifies:
 *            u_orth[0] - err_inf  >  max_{i >= i_bnd} (u_orth[i] + err_inf)!
 *
 *    cert_out[0] = 1.0 if 100% CERTIFIED, 0.0 otherwise
 *    cert_out[1] = mu_rad_hi   (rigorous upper bound on radial eigenvalue)
 *    cert_out[2] = mu_dip_lo   (rigorous lower bound on dipole eigenvalue)
 *    cert_out[3] = mu_rad2_lo  (rigorous lower bound on 2nd radial eigenvalue)
 *    cert_out[4] = u0_cert_lo  (rigorous lower bound on interior origin u(0))
 *    cert_out[5] = bnd_cert_hi (rigorous upper bound on max_{partial Omega} u)
 *    cert_out[6] = hs_cert_lo  (rigorous lower bound on Hot-Spots Ratio > 1.0!)
 *    cert_out[7] = err_inf_hi  (rigorous L_infinity eigenvector enclosure radius)
 * ---------------------------------------------------------------------------- */
static int ch_interval_ldlt_neg_pivots(
    int N, const ChIv* diag_A, const ChIv* off_A, const ChIv* diag_M, double shift, bool* clean_out
) {
    /* Counts negative interval pivots of (A - shift * M).
     * If any pivot straddles 0.0 (d.lo <= 0.0 && d.hi >= 0.0), sets *clean_out = false. */
    *clean_out = true;
    int neg_cnt = 0;
    ChIv s_iv = ch_iv_point(shift);
    ChIv d_prev = ch_iv_sub(diag_A[0], ch_iv_mul(s_iv, diag_M[0]));
    if (d_prev.lo <= 0.0 && d_prev.hi >= 0.0) {
        *clean_out = false;
        return -1;
    }
    if (d_prev.hi < 0.0) neg_cnt++;

    for (int i = 1; i < N; i++) {
        ChIv a_ii = ch_iv_sub(diag_A[i], ch_iv_mul(s_iv, diag_M[i]));
        ChIv e2 = ch_iv_mul(off_A[i - 1], off_A[i - 1]);
        /* Divide e2 >= 0 by d_prev (strictly positive or strictly negative) */
        ChIv quot;
        if (d_prev.lo > 0.0) {
            quot = ch_iv_make(ch_op_div_dn(e2.lo, d_prev.hi), ch_op_div_up(e2.hi, d_prev.lo));
        } else {
            /* d_prev.hi < 0.0 => quotient is negative: [e2.hi / d_prev.hi, e2.lo / d_prev.lo] */
            quot = ch_iv_make(ch_op_div_dn(e2.hi, d_prev.hi), ch_op_div_up(e2.lo, d_prev.lo));
        }
        ChIv d_curr = ch_iv_sub(a_ii, quot);
        if (d_curr.lo <= 0.0 && d_curr.hi >= 0.0) {
            *clean_out = false;
            return -1;
        }
        if (d_curr.hi < 0.0) neg_cnt++;
        d_prev = d_curr;
    }
    return neg_cnt;
}

static int ch_certify_starball_interval_c(
    int N, int dim_d_int, double R_max, const double* m_prof, double* cert_out
) {
    for (int k = 0; k < 8; k++) cert_out[k] = 0.0;
    if (N < 8 || N > CH_MAX_N || dim_d_int < 3) return -1;

    /* First obtain floating-point candidate eigenpair */
    double u_cand[CH_MAX_N], v_cand[CH_MAX_N], sum_fp[6];
    if (ch_solve_starball_c(N, (double)dim_d_int, R_max, m_prof, u_cand, v_cand, sum_fp) != 0) {
        return -1;
    }

    /* Construct outward-rounded interval matrices M, A0, A1 */
    ChIv iv_R = ch_iv_point(R_max);
    ChIv iv_N = ch_iv_point((double)N);
    ChIv iv_dr = ch_iv_div_pos(iv_R, iv_N);
    ChIv iv_d = ch_iv_point((double)dim_d_int);
    ChIv iv_d1 = ch_iv_point((double)(dim_d_int - 1));
    ChIv iv_d2 = ch_iv_point((double)(dim_d_int - 2));

    ChIv M_iv[CH_MAX_N], mf_iv[CH_MAX_N], diag0_iv[CH_MAX_N], diag1_iv[CH_MAX_N], off_iv[CH_MAX_N];
    int ibnd = N - 1;
    double min_M_lo = 1e300;

    for (int i = 0; i < N; i++) {
        if (m_prof[i] < 0.999999 && i < ibnd) ibnd = i;
        ChIv rn_lo = ch_iv_div_pos(ch_iv_point((double)i), iv_N);
        ChIv rn_hi = ch_iv_div_pos(ch_iv_point((double)(i + 1)), iv_N);
        ChIv p_hi_d = ch_iv_pow_unit(rn_hi, dim_d_int);
        ChIv p_lo_d = ch_iv_pow_unit(rn_lo, dim_d_int);
        ChIv gc = ch_iv_div_pos(ch_iv_mul(iv_R, ch_iv_sub(p_hi_d, p_lo_d)), iv_d);
        ChIv mp = ch_iv_point(m_prof[i]);
        M_iv[i] = ch_iv_mul(mp, gc);
        if (M_iv[i].lo <= 0.0) return -1;
        if (M_iv[i].lo < min_M_lo) min_M_lo = M_iv[i].lo;

        /* Angular Hashin-Shtrikman interval term */
        ChIv den = ch_iv_sub(iv_d1, mp);
        ChIv a_hs = ch_iv_div_pos(ch_iv_mul(mp, iv_d2), den);
        ChIv p_hi_d2 = ch_iv_pow_unit(rn_hi, dim_d_int - 2);
        ChIv p_lo_d2 = ch_iv_pow_unit(rn_lo, dim_d_int - 2);
        ChIv ga = ch_iv_div_pos(ch_iv_sub(p_hi_d2, p_lo_d2), ch_iv_mul(iv_R, iv_d2));
        diag1_iv[i] = ch_iv_mul(iv_d1, ch_iv_mul(a_hs, ga));
    }

    for (int i = 0; i < N - 1; i++) {
        ChIv rn_hi = ch_iv_div_pos(ch_iv_point((double)(i + 1)), iv_N);
        ChIv p_hi_d1 = ch_iv_pow_unit(rn_hi, dim_d_int - 1);
        ChIv mp_f = ch_iv_mul(ch_iv_point(0.5), ch_iv_add(ch_iv_point(m_prof[i]), ch_iv_point(m_prof[i + 1])));
        mf_iv[i] = ch_iv_div_pos(ch_iv_mul(mp_f, p_hi_d1), iv_dr);
        off_iv[i] = ch_iv_make(-mf_iv[i].hi, -mf_iv[i].lo);
    }
    off_iv[N - 1] = ch_iv_point(0.0);

    for (int i = 0; i < N; i++) {
        ChIv d = ch_iv_point(0.0);
        if (i > 0) d = ch_iv_add(d, mf_iv[i - 1]);
        if (i < N - 1) d = ch_iv_add(d, mf_iv[i]);
        diag0_iv[i] = d;
        diag1_iv[i] = ch_iv_add(diag1_iv[i], d);
    }

    /* Project u_cand orthogonal to constant mode 1 in interval arithmetic:
     * u_iv[i] = u_cand[i] - c_shift, where c_shift = (sum M_i u_i) / (sum M_i) */
    ChIv sum_Mu = ch_iv_point(0.0);
    ChIv sum_M = ch_iv_point(0.0);
    for (int i = 0; i < N; i++) {
        sum_Mu = ch_iv_add(sum_Mu, ch_iv_mul(M_iv[i], ch_iv_point(u_cand[i])));
        sum_M = ch_iv_add(sum_M, M_iv[i]);
    }
    ChIv c_shift = ch_iv_div_pos(sum_Mu, sum_M);
    ChIv u_iv[CH_MAX_N];
    ChIv norm2 = ch_iv_point(0.0);
    for (int i = 0; i < N; i++) {
        u_iv[i] = ch_iv_sub(ch_iv_point(u_cand[i]), c_shift);
        norm2 = ch_iv_add(norm2, ch_iv_mul(M_iv[i], ch_iv_mul(u_iv[i], u_iv[i])));
    }
    if (norm2.lo <= 0.0) return -1;
    ChIv inv_norm = ch_iv_make(ch_op_div_dn(1.0, ch_op_sqrt_up(norm2.hi)),
                               ch_op_div_up(1.0, ch_op_sqrt_dn(norm2.lo)));
    for (int i = 0; i < N; i++) u_iv[i] = ch_iv_mul(u_iv[i], inv_norm);

    /* 1. Interval Rayleigh Quotient rq = (u^T A0 u) / (u^T M u) */
    ChIv rq_num = ch_iv_point(0.0);
    ChIv rq_den = ch_iv_point(0.0);
    for (int i = 0; i < N; i++) {
        rq_den = ch_iv_add(rq_den, ch_iv_mul(M_iv[i], ch_iv_mul(u_iv[i], u_iv[i])));
        if (i < N - 1) {
            ChIv du = ch_iv_sub(u_iv[i], u_iv[i + 1]);
            rq_num = ch_iv_add(rq_num, ch_iv_mul(mf_iv[i], ch_iv_mul(du, du)));
        }
    }
    ChIv rq = ch_iv_div_pos(rq_num, rq_den);
    double mu_rad_hi = rq.hi;

    /* 2. Certify mu_dip_lo via Sylvester LDL^T (0 negative pivots of A1 - mu_dip_lo * M) */
    double mu_dip_target = sum_fp[2] - 0.15 * (sum_fp[2] - sum_fp[0]);
    if (mu_dip_target <= mu_rad_hi) mu_dip_target = 0.5 * (sum_fp[2] + mu_rad_hi);
    bool clean_dip = false;
    int neg_dip = ch_interval_ldlt_neg_pivots(N, diag1_iv, off_iv, M_iv, mu_dip_target, &clean_dip);
    if (!clean_dip || neg_dip != 0) return 0;

    /* 3. Certify mu_rad2_lo via Sylvester LDL^T (exactly 2 negative pivots: mu0=0 and mu_rad1) */
    double mu_rad2_target = sum_fp[1] - 0.15 * (sum_fp[1] - sum_fp[0]);
    if (mu_rad2_target <= mu_rad_hi) mu_rad2_target = 0.5 * (sum_fp[1] + mu_rad_hi);
    bool clean_r2 = false;
    int neg_r2 = ch_interval_ldlt_neg_pivots(N, diag0_iv, off_iv, M_iv, mu_rad2_target, &clean_r2);
    if (!clean_r2 || neg_r2 != 2) return 0;

    /* 4. Residual ||(A0 - rq M) u_iv||_{M^{-1}} in outward-rounded arithmetic */
    ChIv res2 = ch_iv_point(0.0);
    for (int i = 0; i < N; i++) {
        ChIv row_u = ch_iv_mul(diag0_iv[i], u_iv[i]);
        if (i > 0) row_u = ch_iv_add(row_u, ch_iv_mul(off_iv[i - 1], u_iv[i - 1]));
        if (i < N - 1) row_u = ch_iv_add(row_u, ch_iv_mul(off_iv[i], u_iv[i + 1]));
        ChIv r_i = ch_iv_sub(row_u, ch_iv_mul(rq, ch_iv_mul(M_iv[i], u_iv[i])));
        ChIv r2_i = ch_iv_div_pos(ch_iv_mul(r_i, r_i), M_iv[i]);
        res2 = ch_iv_add(res2, r2_i);
    }
    double res_norm_hi = ch_op_sqrt_up(res2.hi);

    /* Kato-Temple lower bound on mu_rad1 (using u_tilde perp_M 1 => zero l=0 component!):
     *   mu_rad1 >= rq.lo - res^2 / ((mu_rad2_lo - rq.hi) * ||u_tilde||_M^2) */
    double gap_rad_lo = ch_op_sub_dn(mu_rad2_target, mu_rad_hi);
    double gap_all_lo = ch_op_sub_dn((mu_dip_target < mu_rad2_target) ? mu_dip_target : mu_rad2_target, mu_rad_hi);
    if (gap_rad_lo <= 0.0 || gap_all_lo <= 0.0) return 0;

    double kt_den_lo = ch_op_mul_dn(gap_rad_lo, rq_den.lo);
    if (kt_den_lo <= 0.0) return 0;
    double kt_shift_hi = ch_op_div_up(res2.hi, kt_den_lo);
    double mu_rad_lo = ch_op_sub_dn(rq.lo, kt_shift_hi);
    if (mu_rad_lo <= 0.0) return 0;
    ChIv mu_rad_iv = ch_iv_make(mu_rad_lo, mu_rad_hi);

    /* Davis-Kahan M-norm error of unit-M-norm radial eigenvector u_true:
     * Since u_tilde perp_M 1, only radial modes k >= 2 contribute to u_tilde - c_1 phi_1! */
    double inv_u_norm_lo = ch_op_div_dn(1.0, ch_op_sqrt_up(rq_den.hi));
    double inv_u_norm_hi = ch_op_div_up(1.0, ch_op_sqrt_dn(rq_den.lo));
    ChIv inv_u_norm_iv = ch_iv_make(inv_u_norm_lo, inv_u_norm_hi);

    double sin_theta_hi = ch_op_mul_up(ch_op_div_up(res_norm_hi, gap_rad_lo), inv_u_norm_hi);
    if (sin_theta_hi >= 0.5) return 0;
    double cos_lo = ch_op_sqrt_dn(ch_op_sub_dn(1.0, ch_op_mul_up(sin_theta_hi, sin_theta_hi)));
    double err_M_hi = ch_op_div_up(sin_theta_hi, cos_lo);

    ChIv u_unit_iv[CH_MAX_N];
    for (int i = 0; i < N; i++) {
        u_unit_iv[i] = ch_iv_mul(u_iv[i], inv_u_norm_iv);
    }

    /* Componentwise boundary upper bound for all outer cells i >= ibnd (r >= 1.0 => M_iv[i] large!) */
    double bnd_hi = -1e300;
    double max_err_used = 0.0;
    for (int i = ibnd; i < N; i++) {
        double ei = ch_op_div_up(err_M_hi, ch_op_sqrt_dn(M_iv[i].lo));
        if (ei > max_err_used) max_err_used = ei;
        double ui_hi = ch_op_add_up(u_unit_iv[i].hi, ei);
        if (ui_hi > bnd_hi) bnd_hi = ui_hi;
    }

    /* Origin lower bound u_true[0]:
     * Combine direct Cauchy-Schwarz at j=0 with exact outward 3-term Sturm-Liouville
     * interval recurrence u_hat[0] = [1, 1] -> u_hat[j] = u_true[j] / u_true[0]
     * using non-underflowing normalized ratios (j / (j+1))^{d-1} in [0, 1]! */
    double e0 = ch_op_div_up(err_M_hi, ch_op_sqrt_dn(M_iv[0].lo));
    double u0_lo = ch_op_sub_dn(u_unit_iv[0].lo, e0);
    double best_u0_err = e0;

    int j_max = (ibnd < 32) ? ibnd : 32;
    ChIv dr2_over_d = ch_iv_div_pos(ch_iv_mul(iv_dr, iv_dr), iv_d);
    ChIv uhat_prev = ch_iv_point(1.0);
    /* j = 0 -> 1: M_0 / mf_0 = (m_0 / mf_0) * dr^2 / d */
    ChIv mp0 = ch_iv_point(m_prof[0]);
    ChIv mpf0 = ch_iv_mul(ch_iv_point(0.5), ch_iv_add(ch_iv_point(m_prof[0]), ch_iv_point(m_prof[1])));
    ChIv coef_M0 = ch_iv_mul(ch_iv_div_pos(mp0, mpf0), dr2_over_d);
    ChIv uhat_curr = ch_iv_sub(uhat_prev, ch_iv_mul(mu_rad_iv, coef_M0));

    for (int j = 1; j <= j_max; j++) {
        if (uhat_curr.lo > 0.0) {
            double ej = ch_op_div_up(err_M_hi, ch_op_sqrt_dn(M_iv[j].lo));
            double uj_lo = ch_op_sub_dn(u_unit_iv[j].lo, ej);
            double uj_hi = ch_op_add_up(u_unit_iv[j].hi, ej);
            if (uj_lo > 0.0) {
                double cand_u0_lo = ch_op_div_dn(uj_lo, uhat_curr.hi);
                double cand_u0_hi = ch_op_div_up(uj_hi, uhat_curr.lo);
                if (cand_u0_lo > u0_lo) {
                    u0_lo = cand_u0_lo;
                    best_u0_err = 0.5 * ch_op_sub_up(cand_u0_hi, cand_u0_lo);
                }
            }
        }
        if (j == j_max || j >= N - 1) break;
        /* Advance j -> j+1 using exact normalized ratio q = (j / (j+1))^{d-1} in [0, 1] */
        ChIv q_base = ch_iv_div_pos(ch_iv_point((double)j), ch_iv_point((double)(j + 1)));
        ChIv q_d1 = ch_iv_pow_unit(q_base, dim_d_int - 1);
        ChIv mpf_prev = ch_iv_mul(ch_iv_point(0.5), ch_iv_add(ch_iv_point(m_prof[j - 1]), ch_iv_point(m_prof[j])));
        ChIv mpf_curr = ch_iv_mul(ch_iv_point(0.5), ch_iv_add(ch_iv_point(m_prof[j]), ch_iv_point(m_prof[j + 1])));
        ChIv mf_ratio = ch_iv_mul(ch_iv_div_pos(mpf_prev, mpf_curr), q_d1);

        /* M_j / mf_j = (m_j / mpf_curr) * (dr^2 / d) * ((j + 1) - j * q_d1) */
        ChIv bracket = ch_iv_sub(ch_iv_point((double)(j + 1)), ch_iv_mul(ch_iv_point((double)j), q_d1));
        ChIv coef_Mj = ch_iv_mul(ch_iv_div_pos(ch_iv_point(m_prof[j]), mpf_curr),
                                 ch_iv_mul(dr2_over_d, bracket));

        ChIv diff_u = ch_iv_sub(uhat_curr, uhat_prev);
        ChIv term1 = ch_iv_add(uhat_curr, ch_iv_mul(mf_ratio, diff_u));
        ChIv uhat_next = ch_iv_sub(term1, ch_iv_mul(mu_rad_iv, ch_iv_mul(coef_Mj, uhat_curr)));
        uhat_prev = uhat_curr;
        uhat_curr = uhat_next;
    }
    double err_inf_hi = (best_u0_err > max_err_used) ? best_u0_err : max_err_used;

    bool ok = (mu_rad_hi < mu_dip_target) && (u0_lo > bnd_hi) && (bnd_hi > 0.0);
    double hs_cert_lo = (bnd_hi > 0.0) ? ch_op_div_dn(u0_lo, bnd_hi) : 0.0;

    cert_out[0] = ok ? 1.0 : 0.0;
    cert_out[1] = mu_rad_hi;
    cert_out[2] = mu_dip_target;
    cert_out[3] = mu_rad2_target;
    cert_out[4] = u0_lo;
    cert_out[5] = bnd_hi;
    cert_out[6] = hs_cert_lo;
    cert_out[7] = err_inf_hi;
    return ok ? 1 : 0;
}

/* ----------------------------------------------------------------------------
 * 6. Fast 2D Convex-Barrel Log-Concave Power/Inverse-Iteration Probe
 *    Tests strictly convex potentials V(x,y) = max_k(a_k x + b_k y + c_k)
 *    on [-Lx, Lx] x [-Ly, Ly] to verify low-d convex Brascamp-Lieb resilience!
 * ---------------------------------------------------------------------------- */
static double ch_probe_2d_convex_potential_c(
    int Nx, int Ny, double Lx, double Ly,
    int n_planes, const double* ax, const double* by, const double* cz,
    double* mu1_out
) {
    int N = Nx * Ny;
    if (Nx < 8 || Ny < 8 || N > 4096) return 1.0;
    double dx = 2.0 * Lx / (double)Nx;
    double dy = 2.0 * Ly / (double)Ny;

    double* V = (double*)malloc((size_t)N * sizeof(double));
    double* w = (double*)malloc((size_t)N * sizeof(double));
    double* u = (double*)malloc((size_t)N * sizeof(double));
    double* r = (double*)malloc((size_t)N * sizeof(double));
    if (!V || !w || !u || !r) {
        free(V); free(w); free(u); free(r);
        return 1.0;
    }

    double vmin = 1e300;
    for (int i = 0; i < Nx; i++) {
        double x = -Lx + ((double)i + 0.5) * dx;
        for (int j = 0; j < Ny; j++) {
            double y = -Ly + ((double)j + 0.5) * dy;
            double vmax = 0.0;
            for (int p = 0; p < n_planes; p++) {
                double val = ax[p] * x + by[p] * y + cz[p];
                if (p == 0 || val > vmax) vmax = val;
            }
            V[i * Ny + j] = vmax;
            if (vmax < vmin) vmin = vmax;
        }
    }
    for (int k = 0; k < N; k++) {
        double vn = V[k] - vmin;
        if (vn > 24.0) vn = 24.0;
        V[k] = vn;
        w[k] = exp(-vn);
    }

    /* Initialize x-dipole guess & run damped preconditioned LOBPCG / Rayleigh quotient descent */
    for (int i = 0; i < Nx; i++) {
        double x = -Lx + ((double)i + 0.5) * dx;
        for (int j = 0; j < Ny; j++) u[i * Ny + j] = x;
    }

    double inv_dx2 = 1.0 / (dx * dx);
    double inv_dy2 = 1.0 / (dy * dy);
    double mu = 1.0;

    for (int it = 0; it < 220; it++) {
        /* Project orthogonal to 1 under weight w */
        double swu = 0.0, sw = 0.0;
        for (int k = 0; k < N; k++) { swu += w[k] * u[k]; sw += w[k]; }
        double mean = swu / sw;
        double nrm2 = 0.0;
        for (int k = 0; k < N; k++) {
            u[k] -= mean;
            nrm2 += w[k] * u[k] * u[k];
        }
        double inv_n = 1.0 / sqrt(nrm2 + 1e-30);
        for (int k = 0; k < N; k++) u[k] *= inv_n;

        /* Compute A u and Rayleigh quotient */
        double uAu = 0.0;
        for (int k = 0; k < N; k++) r[k] = 0.0;
        for (int i = 0; i < Nx; i++) {
            for (int j = 0; j < Ny; j++) {
                int id = i * Ny + j;
                if (i + 1 < Nx) {
                    int nb = (i + 1) * Ny + j;
                    double cf = exp(-0.5 * (V[id] + V[nb])) * inv_dx2;
                    double du = u[id] - u[nb];
                    r[id] += cf * du;
                    r[nb] -= cf * du;
                    uAu += cf * du * du;
                }
                if (j + 1 < Ny) {
                    int nb = i * Ny + (j + 1);
                    double cf = exp(-0.5 * (V[id] + V[nb])) * inv_dy2;
                    double du = u[id] - u[nb];
                    r[id] += cf * du;
                    r[nb] -= cf * du;
                    uAu += cf * du * du;
                }
            }
        }
        mu = uAu;
        /* Preconditioned gradient descent step on Rayleigh quotient */
        double dt = 0.22 / (inv_dx2 + inv_dy2);
        for (int k = 0; k < N; k++) {
            double grad_k = (r[k] - mu * w[k] * u[k]) / (w[k] + 1e-18);
            u[k] -= dt * grad_k;
        }
    }

    double max_all_p = -1e300, max_bnd_p = -1e300;
    double max_all_n = -1e300, max_bnd_n = -1e300;
    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny; j++) {
            double val = u[i * Ny + j];
            if (val > max_all_p) max_all_p = val;
            if (-val > max_all_n) max_all_n = -val;
            if (i == 0 || i == Nx - 1 || j == 0 || j == Ny - 1) {
                if (val > max_bnd_p) max_bnd_p = val;
                if (-val > max_bnd_n) max_bnd_n = -val;
            }
        }
    }
    double r1 = (max_bnd_p > 1e-12) ? (max_all_p / max_bnd_p) : 1.0;
    double r2 = (max_bnd_n > 1e-12) ? (max_all_n / max_bnd_n) : 1.0;
    *mu1_out = mu;
    free(V); free(w); free(u); free(r);
    return (r1 > r2) ? r1 : r2;
}

/* ============================================================================
 * 7. Full-3D Unhomogenized Starlike Orthogonal Polyhedra (K = 1, 2, 3 Fins)
 *    8-Sector Banded Shift-Invert Eigensolver & Outward-Rounded IEEE-754
 *    Interval Banded LDL^T Sylvester-Inertia + Davis-Kahan Proof Certifier!
 *
 *    Covers TWO new explicit 3D polyhedral counterexample families (0 curves!):
 *      - b_core >= 0.9999 -> 4-Box 54-Face Polyhedron P_4(R, w):
 *          [-1, 1]^3  U  K_fins orthogonal square plates [-R, R]^2 x [-w, w]
 *      - b_core <  0.9999 -> 6-Box Swiss-Cross Polyhedron P_6(b, R, w):
 *          Core_3(b)  U  K_fins orthogonal square plates [-R, R]^2 x [-w, w]
 * ============================================================================ */
typedef struct {
    int N;
    int N_dof;
    int N_edges;
    int max_bw;
    int n_x0, n_y0, n_z0;
    double* M_fp;
    ChIv*   M_iv;
    uint8_t* is_bnd;
    int*    ea;
    int*    eb;
    double* ec_fp;
    ChIv*   ec_iv;
    int*    x0_idx;
    double* cx0_fp;
    ChIv*   cx0_iv;
    int*    y0_idx;
    double* cy0_fp;
    ChIv*   cy0_iv;
    int*    z0_idx;
    double* cz0_fp;
    ChIv*   cz0_iv;
    double* base_diag_fp;
    ChIv*   base_diag_iv;
    int*    c_ix;
    int*    c_iy;
    int*    c_iz;
} ChPoly3DMesh;

static void ch_poly3d_free(ChPoly3DMesh* m) {
    if (!m) return;
    free(m->M_fp); free(m->M_iv); free(m->is_bnd);
    free(m->ea); free(m->eb); free(m->ec_fp); free(m->ec_iv);
    free(m->x0_idx); free(m->cx0_fp); free(m->cx0_iv);
    free(m->y0_idx); free(m->cy0_fp); free(m->cy0_iv);
    free(m->z0_idx); free(m->cz0_fp); free(m->cz0_iv);
    free(m->base_diag_fp); free(m->base_diag_iv);
    free(m->c_ix); free(m->c_iy); free(m->c_iz);
    memset(m, 0, sizeof(*m));
}

static int ch_poly3d_build(
    int K_fins, double b_core, double R_fin, double w_fin, int scale, ChPoly3DMesh* out
) {
    memset(out, 0, sizeof(*out));
    if (K_fins < 1 || K_fins > 3 || R_fin <= 1.05 || w_fin <= 1e-5 || w_fin >= 0.45) return -1;
    if (scale < 1) scale = 1;
    if (scale > 2) scale = 2;

    double edges[128];
    int N = 0;
    if (b_core >= 0.9999) {
        int n1 = 2 * scale, n2 = 7 * scale, n3 = 6 * scale;
        N = n1 + n2 + n3;
        for (int i = 0; i <= n1; i++) edges[i] = w_fin * ((double)i / (double)n1);
        for (int i = 1; i <= n2; i++) edges[n1 + i] = w_fin + (1.0 - w_fin) * ((double)i / (double)n2);
        for (int i = 1; i <= n3; i++) edges[n1 + n2 + i] = 1.0 + (R_fin - 1.0) * ((double)i / (double)n3);
    } else {
        int n1 = 2 * scale, n2 = 5 * scale, n3 = 3 * scale, n4 = 6 * scale;
        N = n1 + n2 + n3 + n4;
        for (int i = 0; i <= n1; i++) edges[i] = w_fin * ((double)i / (double)n1);
        for (int i = 1; i <= n2; i++) edges[n1 + i] = w_fin + (b_core - w_fin) * ((double)i / (double)n2);
        for (int i = 1; i <= n3; i++) edges[n1 + n2 + i] = b_core + (1.0 - b_core) * ((double)i / (double)n3);
        for (int i = 1; i <= n4; i++) edges[n1 + n2 + n3 + i] = 1.0 + (R_fin - 1.0) * ((double)i / (double)n4);
    }
    out->N = N;

    double dx_fp[128], xc_fp[128], dist_fp[128];
    ChIv   dx_iv[128], xc_iv[128], dist_iv[128];
    for (int i = 0; i < N; i++) {
        dx_fp[i] = edges[i + 1] - edges[i];
        xc_fp[i] = 0.5 * (edges[i] + edges[i + 1]);
        ChIv e_lo = ch_iv_point(edges[i]);
        ChIv e_hi = ch_iv_point(edges[i + 1]);
        dx_iv[i] = ch_iv_sub(e_hi, e_lo);
        xc_iv[i] = ch_iv_mul(ch_iv_point(0.5), ch_iv_add(e_lo, e_hi));
    }
    for (int i = 0; i < N - 1; i++) {
        dist_fp[i] = xc_fp[i + 1] - xc_fp[i];
        dist_iv[i] = ch_iv_sub(xc_iv[i + 1], xc_iv[i]);
    }
    dist_fp[N - 1] = dx_fp[N - 1];
    dist_iv[N - 1] = dx_iv[N - 1];
    double wall0_fp = 2.0 * xc_fp[0];
    ChIv   wall0_iv = ch_iv_mul(ch_iv_point(2.0), xc_iv[0]);

    int N3 = N * N * N;
    int* idx_map = (int*)malloc((size_t)N3 * sizeof(int));
    uint8_t* act = (uint8_t*)calloc((size_t)N3, sizeof(uint8_t));
    if (!idx_map || !act) { free(idx_map); free(act); return -1; }

    int ndof = 0;
    for (int ix = 0; ix < N; ix++) {
        double x = xc_fp[ix];
        for (int iy = 0; iy < N; iy++) {
            double y = xc_fp[iy];
            for (int iz = 0; iz < N; iz++) {
                double z = xc_fp[iz];
                bool in_core;
                if (b_core >= 0.9999) {
                    in_core = (x <= 1.0 && y <= 1.0 && z <= 1.0);
                } else {
                    in_core = (x <= 1.0 && y <= b_core && z <= b_core) ||
                              (x <= b_core && y <= 1.0 && z <= b_core) ||
                              (x <= b_core && y <= b_core && z <= 1.0);
                }
                bool in_fin = false;
                if (K_fins == 1) in_fin = (z <= w_fin);
                else if (K_fins == 2) in_fin = (x <= w_fin) || (y <= w_fin);
                else in_fin = (x <= w_fin) || (y <= w_fin) || (z <= w_fin);

                int flat = (ix * N + iy) * N + iz;
                if (in_core || in_fin) {
                    act[flat] = 1;
                    idx_map[flat] = ndof++;
                } else {
                    idx_map[flat] = -1;
                }
            }
        }
    }

    out->N_dof = ndof;
    out->M_fp = (double*)malloc((size_t)ndof * sizeof(double));
    out->M_iv = (ChIv*)malloc((size_t)ndof * sizeof(ChIv));
    out->is_bnd = (uint8_t*)calloc((size_t)ndof, sizeof(uint8_t));
    out->ea = (int*)malloc((size_t)(3 * ndof) * sizeof(int));
    out->eb = (int*)malloc((size_t)(3 * ndof) * sizeof(int));
    out->ec_fp = (double*)malloc((size_t)(3 * ndof) * sizeof(double));
    out->ec_iv = (ChIv*)malloc((size_t)(3 * ndof) * sizeof(ChIv));
    out->x0_idx = (int*)malloc((size_t)ndof * sizeof(int));
    out->cx0_fp = (double*)malloc((size_t)ndof * sizeof(double));
    out->cx0_iv = (ChIv*)malloc((size_t)ndof * sizeof(ChIv));
    out->y0_idx = (int*)malloc((size_t)ndof * sizeof(int));
    out->cy0_fp = (double*)malloc((size_t)ndof * sizeof(double));
    out->cy0_iv = (ChIv*)malloc((size_t)ndof * sizeof(ChIv));
    out->z0_idx = (int*)malloc((size_t)ndof * sizeof(int));
    out->cz0_fp = (double*)malloc((size_t)ndof * sizeof(double));
    out->cz0_iv = (ChIv*)malloc((size_t)ndof * sizeof(ChIv));
    out->base_diag_fp = (double*)calloc((size_t)ndof, sizeof(double));
    out->base_diag_iv = (ChIv*)malloc((size_t)ndof * sizeof(ChIv));
    out->c_ix = (int*)malloc((size_t)ndof * sizeof(int));
    out->c_iy = (int*)malloc((size_t)ndof * sizeof(int));
    out->c_iz = (int*)malloc((size_t)ndof * sizeof(int));

    if (!out->M_fp || !out->M_iv || !out->is_bnd || !out->ea || !out->eb ||
        !out->ec_fp || !out->ec_iv || !out->x0_idx || !out->cx0_fp || !out->cx0_iv ||
        !out->y0_idx || !out->cy0_fp || !out->cy0_iv || !out->z0_idx || !out->cz0_fp ||
        !out->cz0_iv || !out->base_diag_fp || !out->base_diag_iv ||
        !out->c_ix || !out->c_iy || !out->c_iz) {
        free(idx_map); free(act); ch_poly3d_free(out); return -1;
    }
    for (int i = 0; i < ndof; i++) out->base_diag_iv[i] = ch_iv_point(0.0);

    int ned = 0, nx0 = 0, ny0 = 0, nz0 = 0, max_bw = 0;
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            for (int iz = 0; iz < N; iz++) {
                int flat = (ix * N + iy) * N + iz;
                int u = idx_map[flat];
                if (u < 0) continue;

                out->c_ix[u] = ix; out->c_iy[u] = iy; out->c_iz[u] = iz;
                out->M_fp[u] = dx_fp[ix] * dx_fp[iy] * dx_fp[iz];
                out->M_iv[u] = ch_iv_mul(dx_iv[ix], ch_iv_mul(dx_iv[iy], dx_iv[iz]));

                bool bnd = (ix == N - 1) || (iy == N - 1) || (iz == N - 1);
                if (ix + 1 < N && !act[((ix + 1) * N + iy) * N + iz]) bnd = true;
                if (ix > 0     && !act[((ix - 1) * N + iy) * N + iz]) bnd = true;
                if (iy + 1 < N && !act[(ix * N + (iy + 1)) * N + iz]) bnd = true;
                if (iy > 0     && !act[(ix * N + (iy - 1)) * N + iz]) bnd = true;
                if (iz + 1 < N && !act[(ix * N + iy) * N + (iz + 1)]) bnd = true;
                if (iz > 0     && !act[(ix * N + iy) * N + (iz - 1)]) bnd = true;
                out->is_bnd[u] = bnd ? 1 : 0;

                if (ix + 1 < N) {
                    int v = idx_map[((ix + 1) * N + iy) * N + iz];
                    if (v >= 0) {
                        double c_fp = (dx_fp[iy] * dx_fp[iz]) / dist_fp[ix];
                        ChIv   c_iv = ch_iv_div_pos(ch_iv_mul(dx_iv[iy], dx_iv[iz]), dist_iv[ix]);
                        out->ea[ned] = u; out->eb[ned] = v;
                        out->ec_fp[ned] = c_fp; out->ec_iv[ned] = c_iv;
                        out->base_diag_fp[u] += c_fp; out->base_diag_fp[v] += c_fp;
                        out->base_diag_iv[u] = ch_iv_add(out->base_diag_iv[u], c_iv);
                        out->base_diag_iv[v] = ch_iv_add(out->base_diag_iv[v], c_iv);
                        int bw = (v > u) ? (v - u) : (u - v);
                        if (bw > max_bw) max_bw = bw;
                        ned++;
                    }
                }
                if (iy + 1 < N) {
                    int v = idx_map[(ix * N + (iy + 1)) * N + iz];
                    if (v >= 0) {
                        double c_fp = (dx_fp[ix] * dx_fp[iz]) / dist_fp[iy];
                        ChIv   c_iv = ch_iv_div_pos(ch_iv_mul(dx_iv[ix], dx_iv[iz]), dist_iv[iy]);
                        out->ea[ned] = u; out->eb[ned] = v;
                        out->ec_fp[ned] = c_fp; out->ec_iv[ned] = c_iv;
                        out->base_diag_fp[u] += c_fp; out->base_diag_fp[v] += c_fp;
                        out->base_diag_iv[u] = ch_iv_add(out->base_diag_iv[u], c_iv);
                        out->base_diag_iv[v] = ch_iv_add(out->base_diag_iv[v], c_iv);
                        int bw = (v > u) ? (v - u) : (u - v);
                        if (bw > max_bw) max_bw = bw;
                        ned++;
                    }
                }
                if (iz + 1 < N) {
                    int v = idx_map[(ix * N + iy) * N + (iz + 1)];
                    if (v >= 0) {
                        double c_fp = (dx_fp[ix] * dx_fp[iy]) / dist_fp[iz];
                        ChIv   c_iv = ch_iv_div_pos(ch_iv_mul(dx_iv[ix], dx_iv[iy]), dist_iv[iz]);
                        out->ea[ned] = u; out->eb[ned] = v;
                        out->ec_fp[ned] = c_fp; out->ec_iv[ned] = c_iv;
                        out->base_diag_fp[u] += c_fp; out->base_diag_fp[v] += c_fp;
                        out->base_diag_iv[u] = ch_iv_add(out->base_diag_iv[u], c_iv);
                        out->base_diag_iv[v] = ch_iv_add(out->base_diag_iv[v], c_iv);
                        int bw = (v > u) ? (v - u) : (u - v);
                        if (bw > max_bw) max_bw = bw;
                        ned++;
                    }
                }

                if (ix == 0) {
                    out->x0_idx[nx0] = u;
                    out->cx0_fp[nx0] = 2.0 * (dx_fp[iy] * dx_fp[iz]) / wall0_fp;
                    out->cx0_iv[nx0] = ch_iv_div_pos(ch_iv_mul(ch_iv_point(2.0), ch_iv_mul(dx_iv[iy], dx_iv[iz])), wall0_iv);
                    nx0++;
                }
                if (iy == 0) {
                    out->y0_idx[ny0] = u;
                    out->cy0_fp[ny0] = 2.0 * (dx_fp[ix] * dx_fp[iz]) / wall0_fp;
                    out->cy0_iv[ny0] = ch_iv_div_pos(ch_iv_mul(ch_iv_point(2.0), ch_iv_mul(dx_iv[ix], dx_iv[iz])), wall0_iv);
                    ny0++;
                }
                if (iz == 0) {
                    out->z0_idx[nz0] = u;
                    out->cz0_fp[nz0] = 2.0 * (dx_fp[ix] * dx_fp[iy]) / wall0_fp;
                    out->cz0_iv[nz0] = ch_iv_div_pos(ch_iv_mul(ch_iv_point(2.0), ch_iv_mul(dx_iv[ix], dx_iv[iy])), wall0_iv);
                    nz0++;
                }
            }
        }
    }
    out->N_edges = ned;
    out->max_bw = max_bw;
    out->n_x0 = nx0; out->n_y0 = ny0; out->n_z0 = nz0;
    free(idx_map);
    free(act);
    return 0;
}

static int ch_banded_ldlt_factor_fp(int N, int B, double* band) {
    int stride = B + 1;
    for (int j = 0; j < N; j++) {
        double dj = band[j * stride + 0];
        if (fabs(dj) < 1e-30) return -1;
        double inv_dj = 1.0 / dj;
        int i_end = (j + B < N) ? (j + B) : (N - 1);
        for (int i = j + 1; i <= i_end; i++) {
            double aij = band[i * stride + (i - j)];
            if (aij == 0.0) continue;
            double lij = aij * inv_dj;
            band[i * stride + (i - j)] = lij;
            for (int r = j + 1; r < i; r++) {
                double lrj = band[r * stride + (r - j)];
                if (lrj == 0.0) continue;
                band[i * stride + (i - r)] -= lij * (lrj * dj);
            }
            band[i * stride + 0] -= lij * aij;
        }
    }
    return 0;
}

static void ch_banded_ldlt_solve_fp(int N, int B, const double* band, const double* rhs, double* x) {
    int stride = B + 1;
    for (int i = 0; i < N; i++) {
        double s = rhs[i];
        int j0 = (i > B) ? (i - B) : 0;
        for (int j = j0; j < i; j++) s -= band[i * stride + (i - j)] * x[j];
        x[i] = s;
    }
    for (int i = 0; i < N; i++) x[i] /= band[i * stride + 0];
    for (int i = N - 1; i >= 0; i--) {
        double s = x[i];
        int k1 = (i + B < N) ? (i + B) : (N - 1);
        for (int k = i + 1; k <= k1; k++) s -= band[k * stride + (k - i)] * x[k];
        x[i] = s;
    }
}

static void ch_jacobi_sym_small(int q, double* S, double* Q, double* evals) {
    for (int i = 0; i < q * q; i++) Q[i] = 0.0;
    for (int i = 0; i < q; i++) Q[i * q + i] = 1.0;
    for (int sw = 0; sw < 10; sw++) {
        for (int p = 0; p < q - 1; p++) {
            for (int r = p + 1; r < q; r++) {
                double app = S[p * q + p], arr = S[r * q + r], apr = S[p * q + r];
                if (fabs(apr) <= 1e-15 * (fabs(app) + fabs(arr))) continue;
                double tau = (arr - app) / (2.0 * apr);
                double t = (tau >= 0.0) ? (1.0 / (tau + hypot(1.0, tau))) : (-1.0 / (-tau + hypot(1.0, tau)));
                double c = 1.0 / hypot(1.0, t), s = t * c;
                S[p * q + p] = app - t * apr;
                S[r * q + r] = arr + t * apr;
                S[p * q + r] = S[r * q + p] = 0.0;
                for (int k = 0; k < q; k++) {
                    if (k != p && k != r) {
                        double skp = S[k * q + p], skr = S[k * q + r];
                        S[k * q + p] = S[p * q + k] = c * skp - s * skr;
                        S[k * q + r] = S[r * q + k] = s * skp + c * skr;
                    }
                    double qkp = Q[k * q + p], qkr = Q[k * q + r];
                    Q[k * q + p] = c * qkp - s * qkr;
                    Q[k * q + r] = s * qkp + c * qkr;
                }
            }
        }
    }
    for (int i = 0; i < q; i++) evals[i] = S[i * q + i];
    for (int i = 0; i < q - 1; i++) {
        int m = i;
        for (int j = i + 1; j < q; j++) if (evals[j] < evals[m]) m = j;
        if (m != i) {
            double tmp = evals[i]; evals[i] = evals[m]; evals[m] = tmp;
            for (int k = 0; k < q; k++) {
                double tq = Q[k * q + i]; Q[k * q + i] = Q[k * q + m]; Q[k * q + m] = tq;
            }
        }
    }
}

static int ch_poly3d_solve_sector_fp(
    const ChPoly3DMesh* m, int sx, int sy, int sz, int q_sub,
    double* evals_out, double* vec0_out
) {
    int N = m->N_dof, B = m->max_bw, stride = B + 1;
    double sigma = 0.25;
    double* band = (double*)calloc((size_t)N * (size_t)stride, sizeof(double));
    double* V = (double*)malloc((size_t)q_sub * (size_t)N * sizeof(double));
    double* W = (double*)malloc((size_t)q_sub * (size_t)N * sizeof(double));
    double* rhs = (double*)malloc((size_t)N * sizeof(double));
    double* AW = (double*)malloc((size_t)N * sizeof(double));
    if (!band || !V || !W || !rhs || !AW) {
        free(band); free(V); free(W); free(rhs); free(AW); return -1;
    }

    for (int i = 0; i < N; i++) band[i * stride + 0] = m->base_diag_fp[i] + sigma * m->M_fp[i];
    if (sx == -1) for (int k = 0; k < m->n_x0; k++) band[m->x0_idx[k] * stride + 0] += m->cx0_fp[k];
    if (sy == -1) for (int k = 0; k < m->n_y0; k++) band[m->y0_idx[k] * stride + 0] += m->cy0_fp[k];
    if (sz == -1) for (int k = 0; k < m->n_z0; k++) band[m->z0_idx[k] * stride + 0] += m->cz0_fp[k];
    for (int e = 0; e < m->N_edges; e++) {
        int u = m->ea[e], v = m->eb[e];
        if (u > v) band[u * stride + (u - v)] = -m->ec_fp[e];
        else       band[v * stride + (v - u)] = -m->ec_fp[e];
    }

    if (ch_banded_ldlt_factor_fp(N, B, band) != 0) {
        free(band); free(V); free(W); free(rhs); free(AW); return -1;
    }

    bool proj_const = (sx == 1 && sy == 1 && sz == 1);
    double sum_M = 0.0;
    for (int i = 0; i < N; i++) sum_M += m->M_fp[i];

    /* Deterministic rich multi-harmonic seed vectors */
    for (int a = 0; a < q_sub; a++) {
        for (int i = 0; i < N; i++) {
            double s = (double)(i + 1) / (double)(N + 1);
            V[a * N + i] = cos((double)(a + 1) * 3.141592653589793 * s) + 0.13 * sin((double)(2 * a + 3) * 7.1 * s);
        }
    }

    double S[16], Q[16], th[4];
    for (int it = 0; it < 48; it++) {
        for (int a = 0; a < q_sub; a++) {
            double* va = &V[a * N];
            double* wa = &W[a * N];
            if (proj_const) {
                double sm = 0.0;
                for (int i = 0; i < N; i++) sm += m->M_fp[i] * va[i];
                double mean = sm / sum_M;
                for (int i = 0; i < N; i++) va[i] -= mean;
            }
            for (int i = 0; i < N; i++) rhs[i] = m->M_fp[i] * va[i];
            ch_banded_ldlt_solve_fp(N, B, band, rhs, wa);
            if (proj_const) {
                double sm = 0.0;
                for (int i = 0; i < N; i++) sm += m->M_fp[i] * wa[i];
                double mean = sm / sum_M;
                for (int i = 0; i < N; i++) wa[i] -= mean;
            }
            /* Modified Gram-Schmidt under M-inner product */
            for (int b = 0; b < a; b++) {
                double* wb = &W[b * N];
                double dot = 0.0;
                for (int i = 0; i < N; i++) dot += m->M_fp[i] * wa[i] * wb[i];
                for (int i = 0; i < N; i++) wa[i] -= dot * wb[i];
            }
            double nrm2 = 0.0;
            for (int i = 0; i < N; i++) nrm2 += m->M_fp[i] * wa[i] * wa[i];
            double inv_n = 1.0 / sqrt(nrm2 + 1e-300);
            for (int i = 0; i < N; i++) wa[i] *= inv_n;
        }

        /* Rayleigh-Ritz q_sub x q_sub stiffness matrix S_{a,b} = <W_a, A W_b> */
        for (int b = 0; b < q_sub; b++) {
            const double* wb = &W[b * N];
            for (int i = 0; i < N; i++) AW[i] = 0.0;
            if (sx == -1) for (int k = 0; k < m->n_x0; k++) AW[m->x0_idx[k]] += m->cx0_fp[k] * wb[m->x0_idx[k]];
            if (sy == -1) for (int k = 0; k < m->n_y0; k++) AW[m->y0_idx[k]] += m->cy0_fp[k] * wb[m->y0_idx[k]];
            if (sz == -1) for (int k = 0; k < m->n_z0; k++) AW[m->z0_idx[k]] += m->cz0_fp[k] * wb[m->z0_idx[k]];
            for (int e = 0; e < m->N_edges; e++) {
                int u = m->ea[e], v = m->eb[e];
                double c = m->ec_fp[e];
                double du = wb[u] - wb[v];
                AW[u] += c * du;
                AW[v] -= c * du;
            }
            for (int a = 0; a <= b; a++) {
                const double* wa = &W[a * N];
                double sab = 0.0;
                for (int i = 0; i < N; i++) sab += wa[i] * AW[i];
                S[a * q_sub + b] = S[b * q_sub + a] = sab;
            }
        }
        ch_jacobi_sym_small(q_sub, S, Q, th);
        for (int a = 0; a < q_sub; a++) {
            for (int i = 0; i < N; i++) {
                double acc = 0.0;
                for (int b = 0; b < q_sub; b++) acc += W[b * N + i] * Q[b * q_sub + a];
                V[a * N + i] = acc;
            }
        }
    }

    for (int a = 0; a < q_sub; a++) evals_out[a] = th[a];
    if (vec0_out) memcpy(vec0_out, &V[0], (size_t)N * sizeof(double));
    free(band); free(V); free(W); free(rhs); free(AW);
    return 0;
}

/* summary_out[0] = mu_sym1, summary_out[1] = mu_sym2, summary_out[2] = min_odd_mu,
 * summary_out[3] = hs_pos (u(0) / max_{bnd} u), summary_out[4] = max_all / u(0),
 * summary_out[5] = (double)N_dof, summary_out[6] = 1.0 if valid 3D interior hot-spot else 0.0 */
static int ch_solve_3d_polyhedron_c(
    int K_fins, double b_core, double R_fin, double w_fin, int scale, double* summary_out
) {
    for (int k = 0; k < 7; k++) summary_out[k] = 0.0;
    ChPoly3DMesh mesh;
    if (ch_poly3d_build(K_fins, b_core, R_fin, w_fin, scale, &mesh) != 0) return -1;

    double ev_sym[4];
    double* u1 = (double*)malloc((size_t)mesh.N_dof * sizeof(double));
    if (!u1 || ch_poly3d_solve_sector_fp(&mesh, 1, 1, 1, 4, ev_sym, u1) != 0) {
        free(u1); ch_poly3d_free(&mesh); return -1;
    }
    if (u1[0] < 0.0) {
        for (int i = 0; i < mesh.N_dof; i++) u1[i] = -u1[i];
    }

    static const int odd_all[7][3] = {
        {-1,1,1}, {1,-1,1}, {1,1,-1}, {-1,-1,1}, {-1,1,-1}, {1,-1,-1}, {-1,-1,-1}
    };
    static const int odd_s3[3][3] = { {-1,1,1}, {-1,-1,1}, {-1,-1,-1} };
    int n_odd = (K_fins == 3) ? 3 : 7;
    double min_odd = 1e300;
    for (int s = 0; s < n_odd; s++) {
        const int* p = (K_fins == 3) ? odd_s3[s] : odd_all[s];
        double ev_o[2];
        if (ch_poly3d_solve_sector_fp(&mesh, p[0], p[1], p[2], 2, ev_o, NULL) != 0) {
            free(u1); ch_poly3d_free(&mesh); return -1;
        }
        if (ev_o[0] < min_odd) min_odd = ev_o[0];
    }

    double u0 = u1[0];
    double max_all = -1e300, max_bnd = -1e300;
    for (int i = 0; i < mesh.N_dof; i++) {
        if (u1[i] > max_all) max_all = u1[i];
        if (mesh.is_bnd[i] && u1[i] > max_bnd) max_bnd = u1[i];
    }
    double hs_pos = (max_bnd > 1e-15) ? (u0 / max_bnd) : 0.0;
    bool valid = (ev_sym[0] < min_odd - 1e-6) && (ev_sym[0] < ev_sym[1] - 1e-6) && (hs_pos > 1.0001);

    summary_out[0] = ev_sym[0];
    summary_out[1] = ev_sym[1];
    summary_out[2] = min_odd;
    summary_out[3] = hs_pos;
    summary_out[4] = (u0 > 1e-15) ? (max_all / u0) : 99.0;
    summary_out[5] = (double)mesh.N_dof;
    summary_out[6] = valid ? 1.0 : 0.0;

    free(u1);
    ch_poly3d_free(&mesh);
    return 0;
}

static int ch_banded_ldlt_neg_pivots_iv(
    const ChPoly3DMesh* m, int sx, int sy, int sz, double shift, bool* clean_out
) {
    *clean_out = true;
    int N = m->N_dof, B = m->max_bw, stride = B + 1;
    ChIv* band = (ChIv*)malloc((size_t)N * (size_t)stride * sizeof(ChIv));
    ChIv* col_a = (ChIv*)malloc((size_t)(B + 1) * sizeof(ChIv));
    if (!band || !col_a) {
        free(band); free(col_a); *clean_out = false; return -1;
    }
    for (size_t k = 0; k < (size_t)N * (size_t)stride; k++) band[k] = ch_iv_point(0.0);

    ChIv s_iv = ch_iv_point(shift);
    for (int i = 0; i < N; i++) {
        ChIv d = m->base_diag_iv[i];
        band[i * stride + 0] = ch_iv_sub(d, ch_iv_mul(s_iv, m->M_iv[i]));
    }
    if (sx == -1) {
        for (int k = 0; k < m->n_x0; k++) {
            int u = m->x0_idx[k];
            band[u * stride + 0] = ch_iv_add(band[u * stride + 0], m->cx0_iv[k]);
        }
    }
    if (sy == -1) {
        for (int k = 0; k < m->n_y0; k++) {
            int u = m->y0_idx[k];
            band[u * stride + 0] = ch_iv_add(band[u * stride + 0], m->cy0_iv[k]);
        }
    }
    if (sz == -1) {
        for (int k = 0; k < m->n_z0; k++) {
            int u = m->z0_idx[k];
            band[u * stride + 0] = ch_iv_add(band[u * stride + 0], m->cz0_iv[k]);
        }
    }
    for (int e = 0; e < m->N_edges; e++) {
        int u = m->ea[e], v = m->eb[e];
        ChIv neg_c = ch_iv_make(-m->ec_iv[e].hi, -m->ec_iv[e].lo);
        if (u > v) band[u * stride + (u - v)] = neg_c;
        else       band[v * stride + (v - u)] = neg_c;
    }

    int neg_cnt = 0;
    for (int j = 0; j < N; j++) {
        ChIv dj = band[j * stride + 0];
        if (dj.lo <= 0.0 && dj.hi >= 0.0) {
            *clean_out = false;
            free(band); free(col_a);
            return -1;
        }
        bool dj_pos = (dj.lo > 0.0);
        if (!dj_pos) neg_cnt++;

        int i_end = (j + B < N) ? (j + B) : (N - 1);
        int span = i_end - j;
        for (int off = 1; off <= span; off++) {
            col_a[off] = band[(j + off) * stride + off];
        }
        for (int off = 1; off <= span; off++) {
            ChIv aij = col_a[off];
            if (aij.lo == 0.0 && aij.hi == 0.0) continue;
            int i = j + off;
            ChIv lij;
            if (dj_pos) {
                lij = ch_iv_div_pos(aij, dj);
            } else {
                ChIv neg_a = ch_iv_make(-aij.hi, -aij.lo);
                ChIv pos_d = ch_iv_make(-dj.hi, -dj.lo);
                lij = ch_iv_div_pos(neg_a, pos_d);
            }
            band[i * stride + off] = lij;

            /* Strict off-diagonal Schur updates r = j+1 .. i-1 */
            for (int roff = 1; roff < off; roff++) {
                ChIv arj = col_a[roff];
                if (arj.lo == 0.0 && arj.hi == 0.0) continue;
                int idx = i * stride + (off - roff);
                band[idx] = ch_iv_sub(band[idx], ch_iv_mul(lij, arj));
            }
            /* Diagonal Schur update r == i using guaranteed non-negative ch_iv_sqr(aij)! */
            ChIv a2 = ch_iv_sqr(aij);
            ChIv q_diag;
            if (dj_pos) {
                q_diag = ch_iv_make(ch_op_div_dn(a2.lo, dj.hi), ch_op_div_up(a2.hi, dj.lo));
            } else {
                q_diag = ch_iv_make(ch_op_div_dn(a2.hi, dj.hi), ch_op_div_up(a2.lo, dj.lo));
            }
            band[i * stride + 0] = ch_iv_sub(band[i * stride + 0], q_diag);
        }
    }

    free(band);
    free(col_a);
    return neg_cnt;
}

/* Outward-rounded S_3 representation-split simplicity proof for K_fins == 3:
 *   Spec(A_{(+++)}, M) = Spec(A_{A1g}, M_{A1g}) U Spec(A_{xy-anti}, M_{xy-anti}).
 *   1) A_{xy-anti} (strict half-octant ix < iy with Dirichlet u=0 on ix==iy) captures
 *      100% of both E_g (quadrupole) and A_{2g}: pure Stiltjes matrix => 0 neg pivots!
 *   2) A_{A1g} (canonical sorted S_3 orbits 0 <= a <= b <= c < N) captures all totally
 *      symmetric modes: exactly 2 neg pivots (mu_0 = 0 and mu_{sym,1})! */
static bool ch_certify_s3_sym2_iv(const ChPoly3DMesh* m, double shift) {
    int N_grid = m->N, N_dof = m->N_dof;
    ChIv s_iv = ch_iv_point(shift);

    /* --- Part A: P_{xy}-antisymmetric half-octant {u : c_ix[u] < c_iy[u]} --- */
    int* sub_map = (int*)malloc((size_t)N_dof * sizeof(int));
    if (!sub_map) return false;
    int n_anti = 0;
    for (int u = 0; u < N_dof; u++) {
        sub_map[u] = (m->c_ix[u] < m->c_iy[u]) ? (n_anti++) : -1;
    }
    int bw_anti = 0;
    for (int e = 0; e < m->N_edges; e++) {
        int su = sub_map[m->ea[e]], sv = sub_map[m->eb[e]];
        if (su >= 0 && sv >= 0) {
            int d = (su > sv) ? (su - sv) : (sv - su);
            if (d > bw_anti) bw_anti = d;
        }
    }
    int st_a = bw_anti + 1;
    ChIv* band_a = (ChIv*)malloc((size_t)n_anti * (size_t)st_a * sizeof(ChIv));
    ChIv* col_a  = (ChIv*)malloc((size_t)(bw_anti + 1) * sizeof(ChIv));
    if (!band_a || !col_a) { free(sub_map); free(band_a); free(col_a); return false; }
    for (size_t k = 0; k < (size_t)n_anti * (size_t)st_a; k++) band_a[k] = ch_iv_point(0.0);

    for (int u = 0; u < N_dof; u++) {
        int su = sub_map[u];
        if (su < 0) continue;
        band_a[su * st_a + 0] = ch_iv_sub(m->base_diag_iv[u], ch_iv_mul(s_iv, m->M_iv[u]));
    }
    for (int e = 0; e < m->N_edges; e++) {
        int su = sub_map[m->ea[e]], sv = sub_map[m->eb[e]];
        if (su >= 0 && sv >= 0) {
            ChIv neg_c = ch_iv_make(-m->ec_iv[e].hi, -m->ec_iv[e].lo);
            if (su > sv) band_a[su * st_a + (su - sv)] = neg_c;
            else         band_a[sv * st_a + (sv - su)] = neg_c;
        }
    }
    free(sub_map);

    for (int j = 0; j < n_anti; j++) {
        ChIv dj = band_a[j * st_a + 0];
        if (dj.lo <= 0.0) { free(band_a); free(col_a); return false; } /* Must have 0 neg pivots! */
        int i_end = (j + bw_anti < n_anti) ? (j + bw_anti) : (n_anti - 1);
        int span = i_end - j;
        for (int off = 1; off <= span; off++) col_a[off] = band_a[(j + off) * st_a + off];
        for (int off = 1; off <= span; off++) {
            ChIv aij = col_a[off];
            if (aij.lo == 0.0 && aij.hi == 0.0) continue;
            int i = j + off;
            ChIv lij = ch_iv_div_pos(aij, dj);
            for (int roff = 1; roff < off; roff++) {
                ChIv arj = col_a[roff];
                if (arj.lo == 0.0 && arj.hi == 0.0) continue;
                int idx = i * st_a + (off - roff);
                band_a[idx] = ch_iv_sub(band_a[idx], ch_iv_mul(lij, arj));
            }
            ChIv a2 = ch_iv_sqr(aij);
            ChIv qd = ch_iv_make(ch_op_div_dn(a2.lo, dj.hi), ch_op_div_up(a2.hi, dj.lo));
            band_a[i * st_a + 0] = ch_iv_sub(band_a[i * st_a + 0], qd);
        }
    }
    free(band_a);
    free(col_a);

    /* --- Part B: S_3-invariant A_{1g} simplex {0 <= a <= b <= c < N_grid} --- */
    int N3 = N_grid * N_grid * N_grid;
    int* orb_map = (int*)malloc((size_t)N3 * sizeof(int));
    int* u_orb   = (int*)malloc((size_t)N_dof * sizeof(int));
    if (!orb_map || !u_orb) { free(orb_map); free(u_orb); return false; }
    for (int k = 0; k < N3; k++) orb_map[k] = -1;

    int nd1 = 0;
    for (int u = 0; u < N_dof; u++) {
        int a = m->c_ix[u], b = m->c_iy[u], c = m->c_iz[u], t;
        if (a > b) { t = a; a = b; b = t; }
        if (b > c) { t = b; b = c; c = t; }
        if (a > b) { t = a; a = b; b = t; }
        int key = (a * N_grid + b) * N_grid + c;
        if (orb_map[key] < 0) orb_map[key] = nd1++;
        u_orb[u] = orb_map[key];
    }
    free(orb_map);

    ChIv* M1 = (ChIv*)malloc((size_t)nd1 * sizeof(ChIv));
    ChIv* D1 = (ChIv*)malloc((size_t)nd1 * sizeof(ChIv));
    ChIv* H1 = (ChIv*)malloc((size_t)nd1 * (size_t)nd1 * sizeof(ChIv));
    if (!M1 || !D1 || !H1) { free(u_orb); free(M1); free(D1); free(H1); return false; }
    for (int i = 0; i < nd1; i++) { M1[i] = ch_iv_point(0.0); D1[i] = ch_iv_point(0.0); }
    for (int k = 0; k < nd1 * nd1; k++) H1[k] = ch_iv_point(0.0);

    for (int u = 0; u < N_dof; u++) {
        int ou = u_orb[u];
        M1[ou] = ch_iv_add(M1[ou], m->M_iv[u]);
    }
    int bw1 = 0;
    for (int e = 0; e < m->N_edges; e++) {
        int ou = u_orb[m->ea[e]], ov = u_orb[m->eb[e]];
        if (ou == ov) continue;
        ChIv c = m->ec_iv[e];
        D1[ou] = ch_iv_add(D1[ou], c);
        D1[ov] = ch_iv_add(D1[ov], c);
        H1[ou * nd1 + ov] = ch_iv_sub(H1[ou * nd1 + ov], c);
        H1[ov * nd1 + ou] = ch_iv_sub(H1[ov * nd1 + ou], c);
        int d = (ou > ov) ? (ou - ov) : (ov - ou);
        if (d > bw1) bw1 = d;
    }
    free(u_orb);

    for (int i = 0; i < nd1; i++) {
        H1[i * nd1 + i] = ch_iv_sub(D1[i], ch_iv_mul(s_iv, M1[i]));
    }
    free(M1);
    free(D1);

    int neg1 = 0;
    for (int j = 0; j < nd1; j++) {
        ChIv dj = H1[j * nd1 + j];
        if (dj.lo <= 0.0 && dj.hi >= 0.0) { free(H1); return false; }
        bool pos = (dj.lo > 0.0);
        if (!pos) neg1++;
        int i_end = (j + bw1 < nd1) ? (j + bw1) : (nd1 - 1);
        for (int i = j + 1; i <= i_end; i++) {
            ChIv aij = H1[i * nd1 + j];
            if (aij.lo == 0.0 && aij.hi == 0.0) continue;
            ChIv lij = pos ? ch_iv_div_pos(aij, dj)
                           : ch_iv_div_pos(ch_iv_make(-aij.hi, -aij.lo), ch_iv_make(-dj.hi, -dj.lo));
            for (int r = j + 1; r < i; r++) {
                ChIv arj = H1[r * nd1 + j];
                if (arj.lo == 0.0 && arj.hi == 0.0) continue;
                H1[i * nd1 + r] = ch_iv_sub(H1[i * nd1 + r], ch_iv_mul(lij, arj));
            }
            ChIv a2 = ch_iv_sqr(aij);
            ChIv qd = pos ? ch_iv_make(ch_op_div_dn(a2.lo, dj.hi), ch_op_div_up(a2.hi, dj.lo))
                          : ch_iv_make(ch_op_div_dn(a2.hi, dj.hi), ch_op_div_up(a2.lo, dj.lo));
            H1[i * nd1 + i] = ch_iv_sub(H1[i * nd1 + i], qd);
        }
    }
    free(H1);
    return (neg1 == 2);
}

/* Outward-rounded IEEE-754 Interval Proof Certifier on Full-3D Orthogonal Polyhedra!
 * cert_out[0] = 1.0 if CERTIFIED Q.E.D., 0.0 otherwise
 * cert_out[1] = mu_sym1_hi, cert_out[2] = mu_odd_lo, cert_out[3] = mu_sym2_lo,
 * cert_out[4] = u0_lo, cert_out[5] = bnd_hi, cert_out[6] = hs_cert_lo, cert_out[7] = max_err_inf */
static int ch_certify_3d_polyhedron_interval_c(
    int K_fins, double b_core, double R_fin, double w_fin, double* cert_out
) {
    for (int k = 0; k < 8; k++) cert_out[k] = 0.0;
    ChPoly3DMesh m;
    if (ch_poly3d_build(K_fins, b_core, R_fin, w_fin, 1, &m) != 0) return -1;

    int N = m.N_dof;
    double ev_sym[4];
    double* u_cand = (double*)malloc((size_t)N * sizeof(double));
    if (!u_cand || ch_poly3d_solve_sector_fp(&m, 1, 1, 1, 4, ev_sym, u_cand) != 0) {
        free(u_cand); ch_poly3d_free(&m); return -1;
    }
    if (u_cand[0] < 0.0) {
        for (int i = 0; i < N; i++) u_cand[i] = -u_cand[i];
    }

    static const int odd_all[7][3] = {
        {-1,1,1}, {1,-1,1}, {1,1,-1}, {-1,-1,1}, {-1,1,-1}, {1,-1,-1}, {-1,-1,-1}
    };
    static const int odd_s3[3][3] = { {-1,1,1}, {-1,-1,1}, {-1,-1,-1} };
    int n_odd = (K_fins == 3) ? 3 : 7;
    double min_odd_fp = 1e300;
    for (int s = 0; s < n_odd; s++) {
        const int* p = (K_fins == 3) ? odd_s3[s] : odd_all[s];
        double ev_o[2];
        if (ch_poly3d_solve_sector_fp(&m, p[0], p[1], p[2], 2, ev_o, NULL) != 0) {
            free(u_cand); ch_poly3d_free(&m); return -1;
        }
        if (ev_o[0] < min_odd_fp) min_odd_fp = ev_o[0];
    }

    ChIv* u_iv = (ChIv*)malloc((size_t)N * sizeof(ChIv));
    ChIv* Au_iv = (ChIv*)malloc((size_t)N * sizeof(ChIv));
    if (!u_iv || !Au_iv) {
        free(u_cand); free(u_iv); free(Au_iv); ch_poly3d_free(&m); return -1;
    }

    /* 1. Exact M-orthogonal projection u_tilde perp_M 1 enclosed in u_iv */
    ChIv sum_Mu = ch_iv_point(0.0), sum_M = ch_iv_point(0.0);
    for (int i = 0; i < N; i++) {
        sum_Mu = ch_iv_add(sum_Mu, ch_iv_mul(m.M_iv[i], ch_iv_point(u_cand[i])));
        sum_M  = ch_iv_add(sum_M, m.M_iv[i]);
    }
    ChIv c_shift = ch_iv_div_pos(sum_Mu, sum_M);
    ChIv rq_den = ch_iv_point(0.0);
    for (int i = 0; i < N; i++) {
        u_iv[i] = ch_iv_sub(ch_iv_point(u_cand[i]), c_shift);
        rq_den = ch_iv_add(rq_den, ch_iv_mul(m.M_iv[i], ch_iv_sqr(u_iv[i])));
        Au_iv[i] = ch_iv_point(0.0);
    }
    free(u_cand);
    if (rq_den.lo <= 0.0) { free(u_iv); free(Au_iv); ch_poly3d_free(&m); return -1; }

    /* 2. Interval Rayleigh Quotient rq = (u^T A_{(+++)} u) / (u^T M u) & A_{(+++)} u */
    ChIv rq_num = ch_iv_point(0.0);
    for (int e = 0; e < m.N_edges; e++) {
        int u = m.ea[e], v = m.eb[e];
        ChIv du = ch_iv_sub(u_iv[u], u_iv[v]);
        ChIv flux = ch_iv_mul(m.ec_iv[e], du);
        Au_iv[u] = ch_iv_add(Au_iv[u], flux);
        Au_iv[v] = ch_iv_sub(Au_iv[v], flux);
        rq_num = ch_iv_add(rq_num, ch_iv_mul(m.ec_iv[e], ch_iv_sqr(du)));
    }
    ChIv rq = ch_iv_div_pos(rq_num, rq_den);
    double mu_sym1_hi = rq.hi;

    /* 3. Banded Interval LDL^T Sylvester Inertia Proof on ALL distinct odd sectors! */
    if (min_odd_fp <= mu_sym1_hi || ev_sym[1] <= mu_sym1_hi) {
        free(u_iv); free(Au_iv); ch_poly3d_free(&m); return 0;
    }
    double mu_odd_lo = min_odd_fp - 0.18 * (min_odd_fp - mu_sym1_hi);
    if (mu_odd_lo <= mu_sym1_hi) mu_odd_lo = 0.5 * (min_odd_fp + mu_sym1_hi);

    for (int s = 0; s < n_odd; s++) {
        const int* p = (K_fins == 3) ? odd_s3[s] : odd_all[s];
        bool clean_o = false;
        int neg_o = ch_banded_ldlt_neg_pivots_iv(&m, p[0], p[1], p[2], mu_odd_lo, &clean_o);
        if (!clean_o || neg_o != 0) {
            free(u_iv); free(Au_iv); ch_poly3d_free(&m); return 0;
        }
    }

    /* 4. Outward-rounded Interval LDL^T Sylvester Inertia Proof of simplicity mu_sym2 > mu_sym2_lo > mu_sym1_hi! */
    double mu_sym2_lo = ev_sym[1] - 0.18 * (ev_sym[1] - mu_sym1_hi);
    if (mu_sym2_lo <= mu_sym1_hi) mu_sym2_lo = 0.5 * (ev_sym[1] + mu_sym1_hi);
    if (K_fins == 3) {
        if (!ch_certify_s3_sym2_iv(&m, mu_sym2_lo)) {
            free(u_iv); free(Au_iv); ch_poly3d_free(&m); return 0;
        }
    } else {
        bool clean_s2 = false;
        int neg_s2 = ch_banded_ldlt_neg_pivots_iv(&m, 1, 1, 1, mu_sym2_lo, &clean_s2);
        if (!clean_s2 || neg_s2 != 2) {
            free(u_iv); free(Au_iv); ch_poly3d_free(&m); return 0;
        }
    }

    /* 5. Outward-rounded 3D Residual & Davis-Kahan Pointwise L_infinity Hot-Spot Bound */
    ChIv res2 = ch_iv_point(0.0);
    for (int i = 0; i < N; i++) {
        ChIv ri = ch_iv_sub(Au_iv[i], ch_iv_mul(rq, ch_iv_mul(m.M_iv[i], u_iv[i])));
        res2 = ch_iv_add(res2, ch_iv_div_pos(ch_iv_sqr(ri), m.M_iv[i]));
    }
    double res_norm_hi = ch_op_sqrt_up(res2.hi);
    double gap_sym_lo = ch_op_sub_dn(mu_sym2_lo, mu_sym1_hi);
    if (gap_sym_lo <= 0.0) { free(u_iv); free(Au_iv); ch_poly3d_free(&m); return 0; }

    ChIv inv_unorm = ch_iv_make(ch_op_div_dn(1.0, ch_op_sqrt_up(rq_den.hi)),
                                ch_op_div_up(1.0, ch_op_sqrt_dn(rq_den.lo)));
    double sin_th_hi = ch_op_mul_up(ch_op_div_up(res_norm_hi, gap_sym_lo), inv_unorm.hi);
    if (sin_th_hi >= 0.5) { free(u_iv); free(Au_iv); ch_poly3d_free(&m); return 0; }
    double cos_th_lo = ch_op_sqrt_dn(ch_op_sub_dn(1.0, ch_op_mul_up(sin_th_hi, sin_th_hi)));
    double err_M_hi = ch_op_div_up(sin_th_hi, cos_th_lo);

    ChIv u0_unit = ch_iv_mul(u_iv[0], inv_unorm);
    double e0 = ch_op_div_up(err_M_hi, ch_op_sqrt_dn(m.M_iv[0].lo));
    double u0_lo = ch_op_sub_dn(u0_unit.lo, e0);

    double bnd_hi = -1e300;
    double max_err_inf = e0;
    for (int i = 0; i < N; i++) {
        if (!m.is_bnd[i]) continue;
        ChIv ui_unit = ch_iv_mul(u_iv[i], inv_unorm);
        double ei = ch_op_div_up(err_M_hi, ch_op_sqrt_dn(m.M_iv[i].lo));
        if (ei > max_err_inf) max_err_inf = ei;
        double u_up = ch_op_add_up(ui_unit.hi, ei);
        if (u_up > bnd_hi) bnd_hi = u_up;
    }

    free(u_iv);
    free(Au_iv);
    ch_poly3d_free(&m);

    bool ok = (mu_sym1_hi < mu_odd_lo) && (u0_lo > bnd_hi) && (bnd_hi > 0.0);
    double hs_cert_lo = (bnd_hi > 0.0) ? ch_op_div_dn(u0_lo, bnd_hi) : 0.0;

    cert_out[0] = ok ? 1.0 : 0.0;
    cert_out[1] = mu_sym1_hi;
    cert_out[2] = mu_odd_lo;
    cert_out[3] = mu_sym2_lo;
    cert_out[4] = u0_lo;
    cert_out[5] = bnd_hi;
    cert_out[6] = hs_cert_lo;
    cert_out[7] = max_err_inf;
    return ok ? 1 : 0;
}

#endif /* CARP_HOTSPOTS_RUNTIME_H */
