// Update transcript abundances sequentially. Each update changes the expected
// counts seen by subsequent transcripts. Keep the operation order used by R.

#include "mpaqt_rounding.h"
#include <Rcpp.h>
#include <cfloat>
#include <cmath>
#include <vector>
#include <string>
#include <cstdlib>

using namespace Rcpp;

// The log-likelihood floor differs from the 1e-10 update clamp.
static const double EPS = 1e-30;

// R's min()/max(): NaN propagates regardless of argument order.
static inline double rmin(double a, double b) {
    if (ISNAN(a) || ISNAN(b)) return R_NaN;
    return (a < b) ? a : b;
}
static inline double rmax(double a, double b) {
    if (ISNAN(a) || ISNAN(b)) return R_NaN;
    return (a > b) ? a : b;
}
// tri-state comparison: 1 TRUE, 0 FALSE, -1 NA (R's logical NA)
static inline int cmp_lt(double a, double b) {
    if (ISNAN(a) || ISNAN(b)) return -1;
    return (a < b) ? 1 : 0;
}
static inline int cmp_gt(double a, double b) {
    if (ISNAN(a) || ISNAN(b)) return -1;
    return (a > b) ? 1 : 0;
}

struct ObjInfo {
    const double* obs;
    const double* expc;
    const double* probs;
    int m;
    double beta_j;
    double prior_mu;
    double prior_var;
};

//  obj_fn
static double post_objective(double x, void* p) {
    ObjInfo* o = static_cast<ObjInfo*>(p);
    double new_beta = o->beta_j + x;
    double d = std::log(new_beta) - o->prior_mu;
    double reg = (d * d) / (2.0 * o->prior_var);
    long double nll = 0.0L;
    for (int k = 0; k < o->m; ++k) {
        double new_exp = o->expc[k] + o->probs[k] * x;
        nll += new_exp - o->obs[k] * std::log(new_exp + EPS);
    }
    return reg + static_cast<double>(nll);
}


// R's optimize() does NOT hand the raw objective to Brent. src/library/stats/src/
// optimize.c fcn1() intercepts every evaluation and, when the value is not finite,
// warns "NA/Inf replaced by maximum positive value" and substitutes DBL_MAX.
//
// This is load-bearing here, not a curiosity. The objective is NaN wherever
// `exp_counts + probs * x` goes negative (log of a negative), which includes Brent's very
// first probe point a + c*(b-a) on a large fraction of real inputs. Without the
// substitution, `fu <= fx` is false forever, x never moves off that first point, and the
// kernel returns a + 0.382*(b-a) instead of the minimum. That is exactly what the
// randomised probe caught: 19 of 400 cases, errors up to 34 in delta -- silent, and
// invisible to any test that only compared two ports of the same mistake to each other.
//
// The warning itself is not reproduced: R emits one per evaluation, and at this scale
// that is tens of millions of identical messages. Only the returned value matters to the
// result, and that is reproduced exactly.
static double post_objective_fmin(double x, void* p) {
    double v = post_objective(x, p);
    if (!R_FINITE(v)) return DBL_MAX;
    return v;
}

// ---------------------------------------------------------------------------------
// R's src/appl/fmin.c, transcribed. Not linked because this R build hides the symbol.
// ---------------------------------------------------------------------------------
static double post_brent_minimize(double ax, double bx, double (*f)(double, void *),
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

// [[Rcpp::export]]
double post_brent_probe(NumericVector obs, NumericVector expc, NumericVector probs,
                          double beta_j, double prior_mu, double prior_var,
                          double lower, double upper) {
    ObjInfo info = { REAL(obs), REAL(expc), REAL(probs), (int) obs.size(),
                     beta_j, prior_mu, prior_var };
    return post_brent_minimize(lower, upper, post_objective_fmin, &info,
                             std::pow(DBL_EPSILON, 0.25));
}

// [[Rcpp::export]]
double post_objective_probe(NumericVector obs, NumericVector expc, NumericVector probs,
                        double beta_j, double prior_mu, double prior_var, double x) {
    ObjInfo info = { REAL(obs), REAL(expc), REAL(probs), (int) obs.size(),
                     beta_j, prior_mu, prior_var };
    return post_objective(x, &info);
}

// [[Rcpp::export]]
List post_estep_weighted(
    NumericVector beta_in,            // named; cloned so names survive
    NumericVector y_in,
    NumericVector sr_counts,          // named in production; names unused here
    IntegerVector ptr,                // length n+1, 0-based segment offsets
    IntegerVector ec,                 // 1-based EC index per nnz
    NumericVector xv,                 // p_data$x per nnz
    IntegerVector bin,                // 1-based positional-weight bin per nnz
    NumericVector pw,                 // positional_weights
    bool post_umi,
    int iter,
    bool use_regularization,
    bool use_prior,
    int prior_start,
    NumericVector prior_predictions,
    double prior_mean,
    double prior_var,
    bool has_lr,
    NumericVector lr_counts,
    NumericVector lr_probs,
    CharacterVector transcripts,
    bool has_sr = true
) {

    const int n = ptr.size() - 1;
    NumericVector beta = clone(beta_in);   // clone keeps the names attribute
    NumericVector y = clone(y_in);

    double* B = REAL(beta);
    double* Y = REAL(y);
    const double* SR = REAL(sr_counts);
    const int* P = INTEGER(ptr);
    const int* EC = INTEGER(ec);
    const double* X = REAL(xv);
    const int* BIN = INTEGER(bin);
    const double* PW = REAL(pw);
    const double* PP = REAL(prior_predictions);
    const double* LRC = REAL(lr_counts);
    const double* LRP = REAL(lr_probs);

    const double opt_tol = std::pow(DBL_EPSILON, 0.25);  // stats::optimize default

    // T6 branch counters
    double c_gauss = 0, c_pois_unreg = 0, c_reg_analytic = 0, c_optimize = 0,
           c_nonfinite = 0, c_clamped = 0, c_umi = 0, c_prior_mu = 0, c_lr = 0;

    int maxm = 0;
    for (int j = 0; j < n; ++j) { int m = P[j + 1] - P[j]; if (m > maxm) maxm = m; }
    std::vector<double> obs(maxm + 1), expc(maxm + 1), probs(maxm + 1), wsp(maxm + 1);

    for (int j = 0; j < n; ++j) {
        const int lo = P[j], hi = P[j + 1];
        const int m = hi - lo;

        // obs <- sr_counts[ec_idx];  exp_counts <- y[ec_idx];  weights <- pw[bin_idx]
        for (int k = 0; k < m; ++k) {
            const int e = EC[lo + k] - 1;
            obs[k]  = SR[e];
            expc[k] = Y[e];
            wsp[k]  = X[lo + k] * PW[BIN[lo + k] - 1];   // weighted_sr_probs
        }

        // post-weight UMI renormalisation
        if (post_umi) {
            long double tot = 0.0L;
            for (int k = 0; k < m; ++k) tot += wsp[k];
            double total = static_cast<double>(tot);
            if (!R_FINITE(total) || total <= 0.0) {
                stop("Invalid weighted P matrix for UMI correction: transcript '%s' has "
                     "weighted x-sum %f",
                     std::string(transcripts[j]), total);
            }
            for (int k = 0; k < m; ++k) wsp[k] = wsp[k] / total;
            c_umi += 1;
        }

        int mm = m;
        for (int k = 0; k < m; ++k) probs[k] = wsp[k];

        // long-read contribution
        if (has_lr && (!has_sr || LRC[j] > 0)) {
            obs[m]   = LRC[j];
            expc[m]  = B[j] * LRP[j];
            probs[m] = LRP[j];
            mm = m + 1;
            c_lr += 1;
        }

        double delta;
        if (iter == 1) {
            //  Gaussian approximation
            long double num = 0.0L, den = 0.0L;
            for (int k = 0; k < mm; ++k) {
                num += (obs[k] - expc[k]) * probs[k];
                den += probs[k] * probs[k];
            }
            delta = static_cast<double>(num) / static_cast<double>(den);
            c_gauss += 1;
        } else {
            //  Poisson Newton step
            long double g = 0.0L, h = 0.0L;
            for (int k = 0; k < mm; ++k) {
                double ratio = (obs[k] + EPS) / (expc[k] + EPS);
                g += probs[k] * (1.0 - ratio);
                double t = probs[k] / (expc[k] + EPS);
                h += (obs[k] + EPS) * (t * t);
            }
            double gradient = static_cast<double>(g);
            double hessian  = static_cast<double>(h);
            double delta_unreg = -gradient / hessian;

            if (use_regularization && B[j] > 0) {
                double prior_mu;
                if (use_prior && iter >= prior_start) { prior_mu = PP[j]; c_prior_mu += 1; }
                else                                   { prior_mu = prior_mean; }

                double log_beta = std::log(B[j]);
                gradient = gradient + (log_beta - prior_mu) / (B[j] * prior_var);
                hessian  = hessian + (-log_beta + prior_mu + 1.0) / ((B[j] * B[j]) * prior_var);
                double delta_reg   = -gradient / hessian;
                double delta_prior = std::exp(prior_mu) - B[j];

                double delta_min = rmin(delta_unreg, delta_prior);
                double delta_max = rmax(delta_unreg, delta_prior);

                // R: if (delta_reg < delta_min || delta_reg > delta_max)
                bool outside;
                int c1 = cmp_lt(delta_reg, delta_min);
                if (c1 == 1) {
                    outside = true;
                } else {
                    int c2 = cmp_gt(delta_reg, delta_max);
                    if (c2 == 1) outside = true;
                    else if (c1 == -1 || c2 == -1)
                        stop("missing value where TRUE/FALSE needed (transcript %d)", j + 1);
                    else outside = false;
                }

                if (outside) {
                    double lower = rmax(-B[j] + EPS, delta_min);
                    double upper = rmax(-B[j] + EPS, delta_max);
                    // stats::optimize -> lower = min(interval), upper = max(interval)
                    double lo_i = rmin(lower, upper), hi_i = rmax(lower, upper);
                    if (!R_FINITE(lo_i)) stop("invalid 'xmin' value");
                    if (!R_FINITE(hi_i)) stop("invalid 'xmax' value");
                    if (lo_i >= hi_i) stop("'xmin' not less than 'xmax'");
                    ObjInfo info = { obs.data(), expc.data(), probs.data(), mm,
                                     B[j], prior_mu, prior_var };
                    delta = post_brent_minimize(lo_i, hi_i, post_objective_fmin, &info, opt_tol);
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

        // order matters: finite check BEFORE the clamp
        double floor_v = -B[j] + 1e-10;
            if (!R_FINITE(delta)) { delta = 0.0; c_nonfinite += 1; }
            if (floor_v > delta) { delta = floor_v; c_clamped += 1; }

        B[j] = B[j] + delta;

        // sequential scatter; feeds transcript j+1
        for (int k = 0; k < m; ++k) Y[EC[lo + k] - 1] += wsp[k] * delta;
    }

    NumericVector counts = NumericVector::create(
        _["gauss"] = c_gauss, _["pois_unreg"] = c_pois_unreg,
        _["reg_analytic"] = c_reg_analytic, _["optimize"] = c_optimize,
        _["nonfinite"] = c_nonfinite, _["clamped"] = c_clamped,
        _["umi"] = c_umi, _["prior_mu"] = c_prior_mu, _["lr"] = c_lr);

    return List::create(_["beta"] = beta, _["y"] = y, _["counts"] = counts);
}
