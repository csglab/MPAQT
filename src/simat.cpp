// Accumulate the prequantification signal matrix in transcript order.
// Keep separate multiplication and addition to match R rounding.

#include "mpaqt_rounding.h"
#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix mpaqt_simat_rcpp(const IntegerVector& ptr,
                               const IntegerVector& ec,
                               const NumericVector& x,
                               const IntegerVector& bin,
                               const IntegerVector& tr_alpha_order,
                               const NumericVector& beta,
                               const int n_ecs,
                               const int n_bins) {
    const int n_tr = tr_alpha_order.size();

    if (ptr.size() != n_tr + 1)
        stop("ptr must have length n_transcripts + 1 (%d), got %d", n_tr + 1, ptr.size());
    if (beta.size() != n_tr)
        stop("beta must have length n_transcripts (%d), got %d", n_tr, beta.size());
    const R_xlen_t nnz = ec.size();
    if (x.size() != nnz || bin.size() != nnz)
        stop("ec, x and bin must be the same length");
    if (ptr[n_tr] != nnz)
        stop("ptr[n_transcripts] (%d) disagrees with the number of nonzeros (%d)",
             ptr[n_tr], (int) nnz);
    if (n_ecs <= 0 || n_bins <= 0) stop("n_ecs and n_bins must be positive");

    // Zero-initialised by Rcpp.
    NumericMatrix out(n_ecs, n_bins);
    double* const o = REAL(out);

    for (int jo = 0; jo < n_tr; ++jo) {
        const int j1 = tr_alpha_order[jo];
        if (j1 < 1 || j1 > n_tr)
            stop("tr_alpha_order[%d] = %d is out of range 1..%d", jo + 1, j1, n_tr);
        const int j = j1 - 1;                 // R is 1-based

        const int lo = ptr[j], hi = ptr[j + 1];
        if (lo < 0 || hi < lo || hi > nnz)
            stop("ptr segment for transcript %d is malformed (%d..%d)", j1, lo, hi);

        // Hoisted: R evaluates beta[j] once per (transcript, bin); the value is identical.
        const double bj = beta[j];

        for (int t = lo; t < hi; ++t) {
            const int r = ec[t] - 1;
            const int c = bin[t] - 1;
            // Range-checked rather than trusted. An out-of-range index here is a silent
            // heap write, not an R error, and the cost is invisible next to the cache miss
            // the scatter itself pays on every iteration.
            if (r < 0 || r >= n_ecs)
                stop("ec[%d] = %d is outside 1..%d", (int) t + 1, ec[t], n_ecs);
            if (c < 0 || c >= n_bins)
                stop("bin[%d] = %d is outside 1..%d", (int) t + 1, bin[t], n_bins);

            // double, one rounding for the multiply and one for the add.
            o[(R_xlen_t) r + (R_xlen_t) n_ecs * c] += x[t] * bj;
        }
    }
    return out;
}
