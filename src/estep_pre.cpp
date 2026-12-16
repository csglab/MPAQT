// Prequantification E-step. Use the same transcript order and clamping rules as R.

#include "mpaqt_rounding.h"
#include <Rcpp.h>
#include <cfloat>
#include <cmath>
#include <vector>

using namespace Rcpp;

// The log-likelihood floor differs from the 1e-10 update clamp.
static const double EPS_PRE = 1e-30;

// R's min()/max(): NaN propagates regardless of argument order.
static inline double rmin_pre(double a, double b) {
    if (ISNAN(a) || ISNAN(b)) return R_NaN;
    return (a < b) ? a : b;
}
static inline double rmax_pre(double a, double b) {
    if (ISNAN(a) || ISNAN(b)) return R_NaN;
    return (a > b) ? a : b;
}
// tri-state: 1 TRUE, 0 FALSE, -1 NA
static inline int cmp_lt_pre(double a, double b) {
    if (ISNAN(a) || ISNAN(b)) return -1;
    return (a < b) ? 1 : 0;
}
static inline int cmp_gt_pre(double a, double b) {
    if (ISNAN(a) || ISNAN(b)) return -1;
    return (a > b) ? 1 : 0;
}

struct ObjInfoPre {
    const double* obs;
    const double* expc;
    const double* wprobs;      // weighted_probs
    int m;
    double beta_j;
    double prior_mu;
    double prior_var;
};

// Penalized Poisson objective for a single transcript.
//   new_beta    <- beta[j] + x
//   reg_penalty <- (log(new_beta) - prior_mean)^2 / (2 * prior_variance)
//   poisson_nll <- sum(exp + weighted_probs * x - obs * log(exp + weighted_probs * x + eps))
//   reg_penalty + poisson_nll
static double mpaqt_obj_pre(double x, void* p) {
    ObjInfoPre* o = static_cast<ObjInfoPre*>(p);
    double new_beta = o->beta_j + x;
    double d = std::log(new_beta) - o->prior_mu;
    double reg = (d * d) / (2.0 * o->prior_var);
    long double nll = 0.0L;
    for (int k = 0; k < o->m; ++k) {
        double new_exp = o->expc[k] + o->wprobs[k] * x;
        nll += new_exp - o->obs[k] * std::log(new_exp + EPS_PRE);
    }
    return reg + static_cast<double>(nll);
}

// stats::optimize does NOT hand the raw objective to Brent. optimize.c's fcn1() intercepts
// every evaluation and substitutes DBL_MAX when the value is not finite (warning
// "NA/Inf replaced by maximum positive value").
//
// Load-bearing, not a curiosity: the objective is NaN wherever `exp + weighted_probs * x`
// goes negative -- log of a negative -- which includes Brent's very first probe point
// a + c*(b-a) on a large fraction of real inputs. Without the substitution `fu <= fx` is
// never true, x never leaves that first point, and the kernel returns a + 0.382*(b-a)
// instead of the minimum.
//
// The warning itself is not reproduced -- R emits one per evaluation, tens of millions at
// this scale. Only the returned value affects the result.
static double mpaqt_obj_fmin_pre(double x, void* p) {
    double v = mpaqt_obj_pre(x, p);
    if (!R_FINITE(v)) return DBL_MAX;
    return v;
}

// ---------------------------------------------------------------------------------
// R's src/appl/fmin.c, transcribed. Not linked: Brent_fmin is not exported from this R
// build (nm -D libR.so finds only Rf_fmin2).
// ---------------------------------------------------------------------------------
static double mpaqt_Brent_fmin_pre(double ax, double bx, double (*f)(double, void *),
                                   void *info, double tol) {
    /*  c is the squared inverse of the golden ratio */
    const double c = (3. - std::sqrt(5.)) * .5;
    double a, b, d, e, p, q, r, u, v, w, x;
    double t2, fu, fv, fw, fx, xm, eps, tol1, tol3;

    eps = DBL_EPSILON;
    tol1 = eps + 1.;
    eps = std::sqrt(eps);

    a = ax;
    b = bx;
    v = a + c * (b - a);
    w = v;
    x = v;

    d = 0.;
    e = 0.;
    fx = (*f)(x, info);
    fv = fx;
    fw = fx;
    tol3 = tol / 3.;

    for (;;) {
        xm = (a + b) * .5;
        tol1 = eps * std::fabs(x) + tol3;
        t2 = tol1 * 2.;

        if (std::fabs(x - xm) <= t2 - (b - a) * .5) break;
        p = 0.;
        q = 0.;
        r = 0.;
        if (std::fabs(e) > tol1) { /* fit parabola */
            r = (x - w) * (fx - fv);
            q = (x - v) * (fx - fw);
            p = (x - v) * q - (x - w) * r;
            q = (q - r) * 2.;
            if (q > 0.) p = -p; else q = -q;
            r = e;
            e = d;
        }

        if (std::fabs(p) >= std::fabs(q * .5 * r) ||
            p <= q * (a - x) || p >= q * (b - x)) { /* golden-section step */
            if (x < xm) e = b - x; else e = a - x;
            d = c * e;
        } else { /* parabolic-interpolation step */
            d = p / q;
            u = x + d;
            if (u - a < t2 || b - u < t2) {
                d = tol1;
                if (x >= xm) d = -d;
            }
        }

        if (std::fabs(d) >= tol1)
            u = x + d;
        else if (d > 0.)
            u = x + tol1;
        else
            u = x - tol1;

        fu = (*f)(u, info);

        if (fu <= fx) {
            if (u < x) b = x; else a = x;
            v = w;   w = x;   x = u;
            fv = fw; fw = fx; fx = fu;
        } else {
            if (u < x) a = u; else b = u;
            if (fu <= fw || w == x) {
                v = w; fv = fw;
                w = u; fw = fu;
            } else if (fu <= fv || v == x || v == w) {
                v = u; fv = fu;
            }
        }
    }
    return x;
}

// Probes: the Brent transcription and the objective are checked DIRECTLY against
// stats::optimize on randomised instances, not only through end-to-end equivalence.
// A transcription is a place to be wrong.

// [[Rcpp::export]]
double mpaqt_brent_probe_pre(NumericVector obs, NumericVector expc, NumericVector wprobs,
                             double beta_j, double prior_mu, double prior_var,
                             double lower, double upper) {
    ObjInfoPre info = { REAL(obs), REAL(expc), REAL(wprobs), (int) obs.size(),
                        beta_j, prior_mu, prior_var };
    return mpaqt_Brent_fmin_pre(lower, upper, mpaqt_obj_fmin_pre, &info,
                                std::pow(DBL_EPSILON, 0.25));
}

// [[Rcpp::export]]
double mpaqt_obj_probe_pre(NumericVector obs, NumericVector expc, NumericVector wprobs,
                           double beta_j, double prior_mu, double prior_var, double x) {
    ObjInfoPre info = { REAL(obs), REAL(expc), REAL(wprobs), (int) obs.size(),
                        beta_j, prior_mu, prior_var };
    return mpaqt_obj_pre(x, &info);
}

// [[Rcpp::export]]
List mpaqt_estep_prequant(
    NumericVector beta_in,
    NumericVector y_in,
    NumericVector sr_counts,
    IntegerVector ptr,                // length n+1, 0-based segment offsets
    IntegerVector ec,                 // 1-based EC index per nonzero
    NumericVector xv,                 // p_data$x per nonzero
    IntegerVector bin,                // 1-based positional-weight bin per nonzero
    NumericVector pw,                 // positional_weights
    int iter,
    double prior_mean,
    double prior_variance
) {
    const int n = ptr.size() - 1;
    if (beta_in.size() != n)
        stop("beta must have length n_transcripts (%d), got %d", n, beta_in.size());
    const R_xlen_t nnz = ec.size();
    if (xv.size() != nnz || bin.size() != nnz)
        stop("ec, x and bin must be the same length");
    if (INTEGER(ptr)[n] != nnz)
        stop("ptr[n] (%d) disagrees with the nonzero count (%d)", INTEGER(ptr)[n], (int) nnz);

    NumericVector beta = clone(beta_in);   // clone keeps names, and never mutates the caller's
    NumericVector y    = clone(y_in);

    double* B = REAL(beta);
    double* Y = REAL(y);
    const double* SR  = REAL(sr_counts);
    const int*    P   = INTEGER(ptr);
    const int*    EC  = INTEGER(ec);
    const double* X   = REAL(xv);
    const int*    BIN = INTEGER(bin);
    const double* PW  = REAL(pw);

    const int n_ecs  = sr_counts.size();
    const int n_bins = pw.size();
    const double opt_tol = std::pow(DBL_EPSILON, 0.25);   // stats::optimize default

    // Branch counters -- T3. A zero means the fixture never reached that path, so the
    // equivalence tests are blind there and say nothing about it.
    double c_gauss = 0, c_pois_unreg = 0, c_reg_analytic = 0, c_optimize = 0,
           c_nonfinite = 0, c_clamped = 0;

    int maxm = 0;
    for (int j = 0; j < n; ++j) { int m = P[j + 1] - P[j]; if (m > maxm) maxm = m; }
    std::vector<double> obs(maxm), expc(maxm), wsp(maxm);

    for (int j = 0; j < n; ++j) {
        const int lo = P[j], hi = P[j + 1];
        const int m = hi - lo;

        // obs, exp and weighted_probs for this transcript.
        for (int k = 0; k < m; ++k) {
            const int e = EC[lo + k] - 1;
            const int b = BIN[lo + k] - 1;
            if (e < 0 || e >= n_ecs)  stop("ec[%d] outside 1..%d", lo + k + 1, n_ecs);
            if (b < 0 || b >= n_bins) stop("bin[%d] outside 1..%d", lo + k + 1, n_bins);
            obs[k]  = SR[e];
            expc[k] = Y[e];
            wsp[k]  = X[lo + k] * PW[b];        // probs * weights, LEFT-ASSOCIATIVE
        }

        double delta;
        if (iter == 1) {
            // Gaussian approximation. Two sum()s, each narrowed, THEN divided.
            long double num = 0.0L, den = 0.0L;
            for (int k = 0; k < m; ++k) {
                num += (obs[k] - expc[k]) * wsp[k];
                den += wsp[k] * wsp[k];         // weighted_probs^2 -> x*x, not pow
            }
            delta = static_cast<double>(num) / static_cast<double>(den);
            c_gauss += 1;
        } else {
            // Poisson Newton step
            long double g = 0.0L, h = 0.0L;
            for (int k = 0; k < m; ++k) {
                double ratio = (obs[k] + EPS_PRE) / (expc[k] + EPS_PRE);
                g += wsp[k] * (1.0 - ratio);
                double t = wsp[k] / (expc[k] + EPS_PRE);
                h += (obs[k] + EPS_PRE) * (t * t);
            }
            double gradient = static_cast<double>(g);
            double hessian  = static_cast<double>(h);
            double delta_unreg = -gradient / hessian;

            // a bare beta[j] > 0. Prequant has no use_regularization flag.
            if (B[j] > 0) {
                // prior_mean is a SCALAR here; prequant has no per-transcript
                // prior_predictions, which is deletion 3 relative to the postquant kernel.
                double log_beta = std::log(B[j]);
                gradient = gradient + (log_beta - prior_mean) / (B[j] * prior_variance);
                hessian  = hessian +
                           (-log_beta + prior_mean + 1.0) / ((B[j] * B[j]) * prior_variance);
                double delta_reg   = -gradient / hessian;
                double delta_prior = std::exp(prior_mean) - B[j];

                double delta_min = rmin_pre(delta_unreg, delta_prior);
                double delta_max = rmax_pre(delta_unreg, delta_prior);

                // if (delta < min(...) || delta > max(...))
                bool outside;
                int c1 = cmp_lt_pre(delta_reg, delta_min);
                if (c1 == 1) {
                    outside = true;
                } else {
                    int c2 = cmp_gt_pre(delta_reg, delta_max);
                    if (c2 == 1) outside = true;
                    else if (c1 == -1 || c2 == -1)
                        stop("missing value where TRUE/FALSE needed (transcript %d)", j + 1);
                    else outside = false;
                }

                if (outside) {
                    double lower = rmax_pre(-B[j] + EPS_PRE, delta_min);
                    double upper = rmax_pre(-B[j] + EPS_PRE, delta_max);
                    // stats::optimize: lower = min(interval), upper = max(interval), and
                    // do_fmin errors rather than silently returning a bound.
                    double lo_i = rmin_pre(lower, upper), hi_i = rmax_pre(lower, upper);
                    if (!R_FINITE(lo_i)) stop("invalid 'xmin' value");
                    if (!R_FINITE(hi_i)) stop("invalid 'xmax' value");
                    if (lo_i >= hi_i) stop("'xmin' not less than 'xmax'");
                    ObjInfoPre info = { obs.data(), expc.data(), wsp.data(), m,
                                        B[j], prior_mean, prior_variance };
                    delta = mpaqt_Brent_fmin_pre(lo_i, hi_i, mpaqt_obj_fmin_pre, &info, opt_tol);
                    c_optimize += 1;
                } else {
                    delta = delta_reg;
                    c_reg_analytic += 1;
                }
            } else {
                delta = delta_unreg;
                c_pois_unreg += 1;
            }
        }

        // order matters: finite check BEFORE the clamp.
        double floor_v = -B[j] + 1e-10;
        if (!R_FINITE(delta)) { delta = 0.0; c_nonfinite += 1; }
        if (floor_v > delta)  { delta = floor_v; c_clamped += 1; }

        B[j] = B[j] + delta;

        // sequential scatter, read by transcript j+1.
        for (int k = 0; k < m; ++k) Y[EC[lo + k] - 1] += wsp[k] * delta;
    }

    NumericVector counts = NumericVector::create(
        _["gauss"] = c_gauss, _["pois_unreg"] = c_pois_unreg,
        _["reg_analytic"] = c_reg_analytic, _["optimize"] = c_optimize,
        _["nonfinite"] = c_nonfinite, _["clamped"] = c_clamped);

    return List::create(_["beta"] = beta, _["y"] = y, _["counts"] = counts);
}
