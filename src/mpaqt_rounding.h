#ifndef MPAQT_ROUNDING_H
#define MPAQT_ROUNDING_H

// Match R's separate rounding of products and sums in the numerical kernels.
#if defined(__clang__)
# pragma clang fp contract(off)
#elif defined(__GNUC__)
# pragma GCC optimize ("fp-contract=off")
#elif defined(_MSC_VER)
# pragma fp_contract(off)
#endif

#endif
