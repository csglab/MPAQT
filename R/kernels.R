.mpaqt_backend <- function(backend) {
    if (!is.character(backend) || length(backend) != 1L ||
        is.na(backend) || !backend %in% c("cpp", "R")) {
        stop('backend must be "cpp" or "R".', call. = FALSE)
    }
    unname(backend)
}

.mpaqt_k <- function(k) {
    if (!is.numeric(k) || is.object(k) || length(k) != 1L || !is.null(dim(k)) ||
        !is.finite(k) || k < 1 || k > .Machine$integer.max || k != floor(k)) {
        stop("k must be one positive integer.", call. = FALSE)
    }
    as.integer(k)
}

.mpaqt_use_cpp <- function(backend = "cpp") {
    identical(.mpaqt_backend(backend), "cpp")
}

.mpaqt_kernel_config <- function(backend = "cpp") {
    # These two kernels share the bin representation and must switch together.
    cpp <- .mpaqt_use_cpp(backend)
    list(simat = cpp, estep = cpp)
}

#' Flatten index$p_matrices to one CSR quadruple for the compiled kernels.
#'
#' Validate the sparse structure before invoking the compiled kernels.
#'   - dist_col missing from any p_matrix would silently give that transcript bin 1 for every
#'     nonzero -- a constant weight, i.e. the weighted path degenerating into the fast one.
#'   - EC indices that are not strictly increasing within a transcript would make the flat
#'     scatter disagree with R's gather/add/scatter subassignment, which keeps only the LAST
#'     write on a duplicated index where the kernels' += would sum. This is a precondition of
#'     both kernels, not a nicety.
#'
#' @keywords internal
mpaqt_flatten_pmatrices <- function(index, bias_type, distance_quantiles, verbose = FALSE,
                                    weighted = TRUE) {
    pm <- index$p_matrices
    n <- length(pm)
    t0 <- proc.time()[["elapsed"]]

    # `weighted = FALSE` serves algo-em.R's no-positional-weights branch, where every
    # transcript's probs are the raw p_matrix x values. It is a SEPARATE MODE rather than a
    # relaxed guard, deliberately. The check below exists because, on the WEIGHTED path, a
    # missing distance column would silently give every transcript bin 1 -- a constant weight,
    # i.e. the weighted path degenerating into the unweighted one, with no error. Loosening the
    # guard to let the unweighted caller through would re-open exactly that bug for the weighted
    # caller. So the caller states which path it is on, and the guard still fires for the one it
    # was written to protect.
    if (weighted) {
        dist_col <- if (identical(bias_type, "3p")) "dist_3p" else "dist_5p"
        has_d <- vapply(pm, function(p) dist_col %in% names(p), logical(1))
        if (!all(has_d)) {
            stop(sprintf("'%s' missing from %d of %d p_matrices", dist_col,
                         sum(!has_d), n), call. = FALSE)
        }
    }

    nnz <- vapply(pm, function(p) length(p$i), integer(1))
    ptr <- c(0L, cumsum(nnz))
    ec  <- as.integer(unlist(lapply(pm, `[[`, "i"), use.names = FALSE))
    xv  <- as.double(unlist(lapply(pm, `[[`, "x"), use.names = FALSE))
    if (weighted) {
        dv  <- as.double(unlist(lapply(pm, `[[`, dist_col), use.names = FALSE))

        bin <- cut(dv, breaks = distance_quantiles, labels = FALSE, include.lowest = TRUE)
        bin[is.na(bin)] <- 1L
        bin <- as.integer(bin)
        rm(dv)
    } else {
        # Every nonzero points at the single weight the caller supplies (1.0), so the kernel's
        # PW[BIN[k] - 1] resolves to PW[0] == 1.0 and estep_post.cpp's
        # `wsp[k] = X[k] * PW[...]` reduces to `X[k] * 1.0` -- exact in IEEE-754 for every
        # finite double, denormals included, and therefore the same value the interpreted
        # branch assigns via `probs <- sr_probs`.
        #
        # A constant unit weight lets both paths use the same compiled kernel.
        bin <- rep.int(1L, length(ec))
    }

    # Checked in C++, in O(1) memory. The R form -- diff(ec), a logical mask of the same
    # length, and two more temporaries -- allocates three ~95 MB vectors at full scale to
    # answer a yes/no question, and diff(ec) alone was the single largest contributor to
    # flatten's peak RSS (+0.26 GiB measured). Peak matters more than it looks: R's allocator
    # does not return freed pages, so VmHWM is the SUM of the transients rather than the
    # 380 MB actually retained. Verified against the R form on 300 randomised cases with
    # injected violations.
    bad <- mpaqt_count_nonincreasing_ec(ptr, ec)
    if (bad > 0) {
        stop(bad, " within-transcript EC indices are not strictly ",
             "increasing; the flat scatter is not equivalent to R's subassignment.",
             call. = FALSE)
    }

    el <- proc.time()[["elapsed"]] - t0
    if (verbose) {
        cat(sprintf("Flattened %d p_matrices -> %d nonzeros in %.1f s\n",
                    n, length(ec), el))
    }
    list(ptr = ptr, ec = ec, x = xv, bin = bin, nnz = length(ec), flatten_secs = el)
}
