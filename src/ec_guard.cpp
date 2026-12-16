// Check the ordering of equivalence classes in constant auxiliary space.

#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
double mpaqt_count_nonincreasing_ec(const IntegerVector& ptr, const IntegerVector& ec) {
    const int n = ptr.size() - 1;
    const R_xlen_t nnz = ec.size();
    if (n < 0) stop("ptr must have at least one element");
    if (ptr[n] != nnz)
        stop("ptr[n] (%d) disagrees with the nonzero count (%d)", ptr[n], (int) nnz);

    double bad = 0.0;                 // double, not int: 23.75M could not overflow int, but
                                      // the count is returned to R as a numeric anyway.
    const int* P = INTEGER(ptr);
    const int* E = INTEGER(ec);
    for (int j = 0; j < n; ++j) {
        const int lo = P[j], hi = P[j + 1];
        if (lo < 0 || hi < lo || hi > nnz)
            stop("ptr segment for transcript %d is malformed (%d..%d)", j + 1, lo, hi);
        for (int t = lo + 1; t < hi; ++t) {
            if (E[t] <= E[t - 1]) bad += 1.0;
        }
    }
    return bad;
}
