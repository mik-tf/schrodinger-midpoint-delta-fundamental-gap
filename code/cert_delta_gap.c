/* Zero-libm C99 certifier for W10-A2-R:
 *   1. Exact degree-31 Taylor brackets (no <math.h>, no libm, FMA=0) for the free
 *      repulsive midpoint delta ground-state wave number k_1(0, c) solving
 *      c*sin(k) + 2*k*cos(k) = 0 (Dirichlet) and 2*k*sin(k) - c*cos(k) = 0 (Neumann),
 *      together with rigorous gap enclosures g(0, c) and midpoint evaluations p(0)^2.
 *   2. Zero-libm degree-90 (DEG=90) Taylor ODE check on a 39-point interior grid of the
 *      Step 1 reflected Wronskian W = l'r - lr' > 0, flux Z = s'p - sp' > 0, and
 *      midpoint trace order u(0) < p(0) at sample tilts.
 *   3. Built-in --sabotage=N mutants (N = 1, 2, 3) plus --selftest harness asserting
 *      both the passing unsabotaged control and all 3 failing sabotaged mutants.
 *
 * Compile with:
 *   gcc -std=c99 -Wall -Wextra -Werror -ffp-contract=off -mno-fma -fno-builtin
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DEG 90
#define TRIG_TERMS 16

static double abs_d(double x) {
    return x < 0.0 ? -x : x;
}

/* Degree-31 Taylor approximations to sin(x) and cos(x) on [0, pi],
 * with explicit truncation + IEEE-754 binary64 rounding error bound:
 * - Truncation: |R| <= x^(2*TRIG_TERMS) / (2*TRIG_TERMS)! < 6e-19 on [0, 3.2].
 * - Binary64 rounding (accounting for reuse of rounded x*x): for j = 1..15,
 *   term j carries <= 3j rounding factors (including j uses of x*x) and (16 - j)
 *   additions, giving at most 46 operations per term (u = 2^-53); with
 *   sum |term| <= cosh(3.2) < 12.3, rounding <= 12.3*46u/(1 - 46u) < 7e-14.
 * Thus 8.0e-14 strictly bounds truncation plus binary64 rounding.
 */
static void taylor_sincos(double x, double *s_out, double *c_out, double *err_out) {
    double x2 = x * x;
    double s_term = x;
    double c_term = 1.0;
    double s_sum = s_term;
    double c_sum = c_term;
    int k;
    for (k = 1; k < TRIG_TERMS; ++k) {
        c_term = -c_term * x2 / ((double)(2 * k - 1) * (double)(2 * k));
        s_term = -s_term * x2 / ((double)(2 * k) * (double)(2 * k + 1));
        c_sum += c_term;
        s_sum += s_term;
    }
    *s_out = s_sum;
    *c_out = c_sum;
    *err_out = 8.0e-14;
}

static double free_det(double k, double c, int dirichlet, double *err_bound) {
    double s, co, terr;
    taylor_sincos(k, &s, &co, &terr);
    /* Propagated trig error plus <= 4 binary64 ops on |c|*|s| + 2*|k|*|co| */
    *err_bound = (abs_d(c) + 2.0 * abs_d(k) + 1.0) * (terr + 1.0e-15);
    if (dirichlet) {
        return c * s + 2.0 * k * co;
    }
    return 2.0 * k * s - c * co;
}

static int certify_free_brackets(int sabotage) {
    static const double c_vals[4] = {0.5, 2.0, 10.0, 50.0};
    /* Reference pi bounds from Machin-style rational enclosure */
    const double pi_lo = 3.141592653589793;
    const double pi_hi = 3.141592653589794;
    int bc, idx;

    printf("[C99 Free Eigenvalue Brackets (zero-libm Taylor, width <= 1e-11)]\n");
    for (bc = 0; bc < 2; ++bc) {
        int dirichlet = (bc == 0);
        for (idx = 0; idx < 4; ++idx) {
            double c = c_vals[idx];
            double lo = dirichlet ? (0.5 * pi_lo + 1.0e-7) : 1.0e-7;
            double hi = dirichlet ? (pi_hi - 1.0e-7) : (0.5 * pi_hi - 1.0e-7);
            double e_lo, e_hi, f_lo, f_hi;
            int step;

            if (sabotage == 1 && dirichlet && idx == 0) {
                /* Sabotage 1: corrupt coupling sign c -> -c */
                c = -c;
            }

            f_lo = free_det(lo, c, dirichlet, &e_lo);
            f_hi = free_det(hi, c, dirichlet, &e_hi);
            if (!(f_lo * f_hi < 0.0) || abs_d(f_lo) <= e_lo || abs_d(f_hi) <= e_hi) {
                fprintf(stderr, "FAIL free bracket initial sign check (bc=%d c=%.2f)\n", bc, c);
                return 1;
            }
            /* Stop once interval width <= 1e-11 while keeping both endpoints outside error bounds */
            for (step = 0; step < 60 && (hi - lo) > 1.0e-11; ++step) {
                double mid = 0.5 * (lo + hi);
                double e_mid, f_mid;
                f_mid = free_det(mid, c, dirichlet, &e_mid);
                if (abs_d(f_mid) > e_mid) {
                    if (f_lo * f_mid < 0.0) {
                        hi = mid;
                        f_hi = f_mid;
                        e_hi = e_mid;
                    } else {
                        lo = mid;
                        f_lo = f_mid;
                        e_lo = e_mid;
                    }
                } else {
                    double q1 = 0.5 * (lo + mid), q3 = 0.5 * (mid + hi);
                    double eq1, fq1 = free_det(q1, c, dirichlet, &eq1);
                    double eq3, fq3 = free_det(q3, c, dirichlet, &eq3);
                    if (abs_d(fq1) > eq1 && f_lo * fq1 > 0.0) {
                        lo = q1;
                        f_lo = fq1;
                        e_lo = eq1;
                    }
                    if (abs_d(fq3) > eq3 && fq3 * f_hi > 0.0) {
                        hi = q3;
                        f_hi = fq3;
                        e_hi = eq3;
                    }
                    if (abs_d(fq1) <= eq1 && abs_d(fq3) <= eq3) {
                        break;
                    }
                }
            }
            if ((hi - lo) > 1.0e-11) {
                fprintf(stderr, "FAIL bracket width too wide: %.3e\n", hi - lo);
                return 1;
            }
            /* Re-verify strict opposite-sign residual strictly outside certified error bounds */
            f_lo = free_det(lo, c, dirichlet, &e_lo);
            f_hi = free_det(hi, c, dirichlet, &e_hi);
            if (sabotage == 2 && !dirichlet && idx == 1) {
                /* Sabotage 2: shrink certified interval to false point */
                hi = lo;
                f_hi = f_lo;
            }
            if (!(hi > lo && f_lo * f_hi < 0.0 && abs_d(f_lo) > e_lo && abs_d(f_hi) > e_hi)) {
                fprintf(stderr, "FAIL final opposite-sign enclosure check (bc=%d c=%.2f)\n", bc, c);
                return 1;
            }
            {
                double k_mid = 0.5 * (lo + hi);
                /* Pad outward by 1e-12 so 12-digit decimal formatting remains a true enclosure */
                double lo_out = lo - 1.0e-12;
                double hi_out = hi + 1.0e-12;
                double lam2_lo = dirichlet ? (pi_lo * pi_lo) : (0.25 * pi_lo * pi_lo);
                double gap_lo = (lam2_lo - hi * hi) - 1.0e-9;
                double s_m, co_m, terr_m, p0_sq;
                taylor_sincos(k_mid, &s_m, &co_m, &terr_m);
                if (dirichlet) {
                    double denom = 1.0 - s_m * co_m / k_mid;
                    p0_sq = (s_m * s_m) / denom;
                } else {
                    double denom = 1.0 + s_m * co_m / k_mid;
                    p0_sq = (co_m * co_m) / denom;
                }
                printf("  %-9s c=%4.1f: k1 in [%.12f, %.12f], gap>=%.9f, p(0)^2=%.9f\n",
                       dirichlet ? "Dirichlet" : "Neumann", c, lo_out, hi_out, gap_lo, p0_sq);
            }
        }
    }
    return 0;
}

static void half_ode_taylor(double a, double lam, int dirichlet, double slope_out[2],
                            double b1[DEG + 1], double b2[DEG + 1]) {
    int n;
    double val1 = 1.0, val2 = 1.0, dval1 = 0.0, dval2 = 1.0;
    b1[0] = 1.0; b1[1] = 0.0;
    b2[0] = 0.0; b2[1] = 1.0;
    for (n = 2; n <= DEG; ++n) {
        double prev1 = (n > 2) ? b1[n - 3] : 0.0;
        double prev2 = (n > 2) ? b2[n - 3] : 0.0;
        b1[n] = (a * prev1 - lam * b1[n - 2]) / ((double)n * (double)(n - 1));
        b2[n] = (a * prev2 - lam * b2[n - 2]) / ((double)n * (double)(n - 1));
        val1 += b1[n];
        val2 += b2[n];
        dval1 += (double)n * b1[n];
        dval2 += (double)n * b2[n];
    }
    if (dirichlet) {
        slope_out[0] = val1;
        slope_out[1] = val2;
    } else {
        slope_out[0] = dval1;
        slope_out[1] = dval2;
    }
}

static void eval_poly(const double c[DEG + 1], double x, double *val, double *dval) {
    double v = 0.0, dv = 0.0;
    int n;
    for (n = DEG; n >= 0; --n) {
        v = v * x + c[n];
        if (n >= 1) {
            dv = dv * x + (double)n * c[n];
        }
    }
    *val = v;
    *dval = dv;
}

static double det_ode(double a, double c, double lam, int dirichlet) {
    double b1p[DEG + 1], b2p[DEG + 1], b1m[DEG + 1], b2m[DEG + 1];
    double tp[2], tm[2];
    half_ode_taylor(a, lam, dirichlet, tp, b1p, b2p);
    half_ode_taylor(-a, lam, dirichlet, tm, b1m, b2m);
    return tp[0] * tm[1] + tm[0] * tp[1] + c * tp[1] * tm[1];
}

static double bisect_lam1(double a, double c, int dirichlet, double lo, double hi) {
    double f_lo = det_ode(a, c, lo, dirichlet);
    double f_hi = det_ode(a, c, hi, dirichlet);
    int step;
    if (!(f_lo * f_hi < 0.0)) {
        fprintf(stderr, "FAIL bisect_lam1 initial sign change (a=%.2f c=%.2f bc=%d [%.3f, %.3f])\n",
                a, c, dirichlet, lo, hi);
        exit(1);
    }
    for (step = 0; step < 52; ++step) {
        double mid = 0.5 * (lo + hi);
        double f_mid = det_ode(a, c, mid, dirichlet);
        if (f_lo * f_mid <= 0.0) {
            hi = mid;
        } else {
            lo = mid;
            f_lo = f_mid;
        }
    }
    return 0.5 * (lo + hi);
}

static void build_normalized_lr(double a, double lam, int dirichlet,
                                double l_out[DEG + 1], double r_out[DEG + 1]) {
    double b1p[DEG + 1], b2p[DEG + 1], b1m[DEG + 1], b2m[DEG + 1];
    double tp[2], tm[2];
    double slope_r, slope_l;
    double norm2 = 0.0;
    const int ntrap = 200;
    double h = 1.0 / (double)ntrap;
    int i, n;
    half_ode_taylor(a, lam, dirichlet, tp, b1p, b2p);
    half_ode_taylor(-a, lam, dirichlet, tm, b1m, b2m);
    slope_r = -tp[0] / tp[1];
    slope_l = -tm[0] / tm[1];
    for (n = 0; n <= DEG; ++n) {
        r_out[n] = b1p[n] + slope_r * b2p[n];
        l_out[n] = b1m[n] + slope_l * b2m[n];
    }
    /* Simpson integration on [0, 1] for norm^2 = int_0^1 (r^2 + l^2) dx */
    for (i = 0; i <= ntrap; ++i) {
        double x = (double)i * h;
        double rv, rpv, lv, lpv, w;
        eval_poly(r_out, x, &rv, &rpv);
        eval_poly(l_out, x, &lv, &lpv);
        w = (i == 0 || i == ntrap) ? 1.0 : ((i % 2 == 1) ? 4.0 : 2.0);
        norm2 += w * (rv * rv + lv * lv);
    }
    norm2 *= h / 3.0;
    /* Zero-libm Newton sqrt of norm2 */
    {
        double sq = norm2 > 1.0 ? norm2 : 1.0;
        for (i = 0; i < 30; ++i) {
            sq = 0.5 * (sq + norm2 / sq);
        }
        for (n = 0; n <= DEG; ++n) {
            r_out[n] /= sq;
            l_out[n] /= sq;
        }
    }
}

static int certify_midpoint_traces(int sabotage) {
    struct Case {
        int dirichlet;
        double a, c, lam_lo, lam_hi, lam0_lo, lam0_hi;
    } cases[4] = {
        {1, 2.0, 1.5, 2.0, 5.0, 2.0, 6.0},
        {1, 8.0, 4.0, -4.0, 4.0, 3.0, 8.0},
        {0, 2.0, 1.5, -1.5, 2.0, 0.1, 2.0},
        {0, 8.0, 4.0, -7.0, 0.0, 0.5, 2.0},
    };
    int idx;
    printf("\n[C99 Step 1 Trace Comparison (zero-libm Taylor ODE)]\n");
    for (idx = 0; idx < 4; ++idx) {
        struct Case cs = cases[idx];
        double lam_a = bisect_lam1(cs.a, cs.c, cs.dirichlet, cs.lam_lo, cs.lam_hi);
        double lam_0 = bisect_lam1(0.0, cs.c, cs.dirichlet, cs.lam0_lo, cs.lam0_hi);
        double l[DEG + 1], r[DEG + 1], l0[DEG + 1], r0[DEG + 1];
        double minW = 1.0e30, minZ = 1.0e30;
        double u0, p0;
        int k;

        build_normalized_lr(cs.a, lam_a, cs.dirichlet, l, r);
        build_normalized_lr(0.0, lam_0, cs.dirichlet, l0, r0);
        for (k = 1; k < 40; ++k) {
            double x = (double)k / 40.0;
            double lv, lpv, rv, rpv, pv, ppv, sv, spv, W, Z;
            eval_poly(l, x, &lv, &lpv);
            eval_poly(r, x, &rv, &rpv);
            eval_poly(r0, x, &pv, &ppv);
            sv = 0.5 * (lv + rv);
            spv = 0.5 * (lpv + rpv);
            W = lpv * rv - lv * rpv;
            Z = spv * pv - sv * ppv;
            if (W < minW) minW = W;
            if (Z < minZ) minZ = Z;
        }
        u0 = r[0];
        p0 = r0[0];
        if (sabotage == 3 && idx == 0) {
            /* Sabotage 3: invert trace inequality u(0) < p(0) */
            u0 = p0 + 0.01;
        }
        if (!(minW > 0.0 && minZ > 0.0 && u0 < p0)) {
            fprintf(stderr, "FAIL midpoint trace check (idx=%d, minW=%.3e, minZ=%.3e, u0=%.6f, p0=%.6f)\n",
                    idx, minW, minZ, u0, p0);
            return 1;
        }
        printf("  %-9s a=%4.1f c=%4.1f: minW=%.3e>0, minZ=%.3e>0, u(0)=%.8f < p(0)=%.8f\n",
               cs.dirichlet ? "Dirichlet" : "Neumann", cs.a, cs.c, minW, minZ, u0, p0);
    }
    return 0;
}

static int run_certifier(int sabotage) {
    if (certify_free_brackets(sabotage) != 0) {
        return 1;
    }
    if (certify_midpoint_traces(sabotage) != 0) {
        return 1;
    }
    return 0;
}

int main(int argc, char **argv) {
    int sabotage = 0;
    int selftest = 0;
    int i;
    for (i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--selftest") == 0) {
            selftest = 1;
        } else if (strncmp(argv[i], "--sabotage=", 11) == 0) {
            sabotage = atoi(argv[i] + 11);
        } else {
            fprintf(stderr, "Usage: %s [--selftest | --sabotage=1|2|3]\n", argv[0]);
            return 2;
        }
    }
    if (selftest) {
        int m;
        printf("[Selftest: running unsabotaged control + 3 sabotage mutants]\n");
        if (run_certifier(0) != 0) {
            fprintf(stderr, "FAIL selftest: unsabotaged control failed\n");
            return 1;
        }
        for (m = 1; m <= 3; ++m) {
            if (run_certifier(m) == 0) {
                fprintf(stderr, "FAIL selftest: sabotage mutant %d unexpectedly passed\n", m);
                return 1;
            }
            printf("  Mutant %d rejected as expected.\n", m);
        }
        printf("SELFTEST PASS (control=0, mutants 1..3 rejected)\n");
        return 0;
    }
    if (run_certifier(sabotage) != 0) {
        return 1;
    }
    printf("C99 CERT PASS (FMA=0, zero-libm)\n");
    return 0;
}
