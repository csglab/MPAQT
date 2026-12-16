# Inferred transcript counts
# Expected-information reconstruction across quantification results

#' Save Inferred Transcript Counts
#'
#' Reconstruct transcript counts from the expected Fisher information in
#' short-read or joint quantification results and save them to files.
#'
#' @param results An `mpaqt_quant_result` object or a named list of results,
#'   as returned by [mpaqt_quant_sc()]
#' @param index The original `mpaqt_index` used for quantification, or its RDS path
#' @param output_dir Output directory
#' @param prefix File name prefix (default: "mpaqt")
#'
#' @return Invisibly returns the paths to the RDS, individual count CSVs,
#'   and combined count CSV.
#'
#' @details
#' All supplied results are reconstructed together using a shared transcript
#' factor and a separate depth factor for each result. Expected information
#' uses the fitted abundances, short-read probabilities with the original
#' positional weighting and UMI correction, and fitted long-read coverage
#' probabilities when available. Prior precision is not included.
#'
#' CSV files contain rounded counts. The RDS also contains unrounded counts,
#' transcript factors (`p_meta`), depth factors (`s_meta`), and effective
#' library sizes (`N_eff`). These information-matched counts need not sum to
#' the original read totals. TPM output is saved separately with
#' [mpaqt_save_result()] or [mpaqt_save_result_sc()].
#'
#' Long-read-only results are not supported. Abundances and total expected
#' information must be positive and finite for every transcript in each result.
#'
#' @export
mpaqt_save_inferred_counts <- function(results, index, output_dir, prefix = "mpaqt") {
    if (is.character(index)) {
        index <- mpaqt_read_index(index)
    }
    validate_mpaqt_index(index)

    single_result <- inherits(results, "mpaqt_quant_result")
    if (single_result) {
        results <- setNames(list(results), prefix)
    }
    if (!is.list(results) || length(results) == 0L) {
        cli::cli_abort("results must contain at least one quantification result")
    }
    result_ids <- names(results)
    if (is.null(result_ids) || anyNA(result_ids) ||
        any(!nzchar(result_ids)) || anyDuplicated(result_ids) ||
        "transcript_id" %in% result_ids) {
        cli::cli_abort("results must have unique, non-empty names other than transcript_id")
    }

    beta <- matrix(NA_real_, nrow = length(results), ncol = length(index$transcripts),
                   dimnames = list(result_ids, index$transcripts))
    information <- beta
    for (r in seq_along(results)) {
        info <- tryCatch(
            compute_inferred_count_information(index, results[[r]]),
            error = function(e) cli::cli_abort(c(
                "Cannot reconstruct counts for {.val {result_ids[r]}}",
                "x" = conditionMessage(e)
            ))
        )
        beta[r, ] <- info$beta
        information[r, ] <- info$information
    }

    A <- log(beta * information)
    if (any(!is.finite(A))) {
        cli::cli_abort("log(beta * information) contains non-finite values")
    }
    s_meta <- exp(rowMeans(A))
    p_meta <- exp(colMeans(A) - mean(A))
    normalization_constant <- mean(p_meta)
    p_meta <- p_meta / normalization_constant
    s_meta <- s_meta * normalization_constant
    counts_unrounded <- t(outer(s_meta, p_meta) * beta)
    if (any(!is.finite(counts_unrounded)) || any(counts_unrounded < 0)) {
        cli::cli_abort("Inferred counts contain invalid values")
    }
    counts <- round(counts_unrounded)

    validate_output_dir(output_dir)
    rds_file <- file.path(output_dir, paste0(prefix, ".inferred_counts.rds"))
    saveRDS(list(
        counts = counts,
        counts_unrounded = counts_unrounded,
        p_meta = p_meta,
        s_meta = s_meta,
        N_eff = colSums(counts_unrounded)
    ), rds_file)

    csv_files <- setNames(character(length(results)), result_ids)
    for (r in seq_along(results)) {
        result_prefix <- if (single_result) prefix else paste0(prefix, ".", result_ids[r])
        csv_files[r] <- file.path(output_dir, paste0(result_prefix, ".inferred_counts.csv"))
        data.table::fwrite(data.table::data.table(
            transcript_id = rownames(counts),
            inferred_count = counts[, r]
        ), csv_files[r])
    }

    combined <- data.table::data.table(transcript_id = rownames(counts))
    for (r in seq_along(results)) {
        combined[[result_ids[r]]] <- counts[, r]
    }
    combined_file <- file.path(output_dir, paste0(prefix, ".inferred_counts.combined.csv"))
    data.table::fwrite(combined, combined_file)
    cli::cli_alert_success("Saved inferred counts: {.path {rds_file}}")
    cli::cli_alert_success("Saved combined count matrix: {.path {combined_file}}")

    invisible(list(rds = rds_file, csv = csv_files, combined = combined_file))
}

compute_inferred_count_information <- function(index, result) {
    validate_mpaqt_quant_result(result)
    if (is.null(result$sr_input) || length(result$fitted_values) == 0L) {
        cli::cli_abort("Inferred counts require short-read or joint quantification results")
    }
    beta <- result$abundances
    if (!identical(names(beta), index$transcripts)) {
        cli::cli_abort("Result transcripts must match the index in the same order")
    }
    if (any(!is.finite(beta)) || any(beta <= 0)) {
        cli::cli_abort("Final abundances must be positive and finite")
    }
    fitted_values <- result$fitted_values
    if (length(fitted_values) != length(index$ec_ids)) {
        cli::cli_abort("Fitted values must match the index EC count")
    }
    do_umi_correction <- result$parameters$do_umi_correction
    if (!is.logical(do_umi_correction) || length(do_umi_correction) != 1L ||
        is.na(do_umi_correction)) {
        cli::cli_abort("Result is missing the UMI correction setting")
    }
    weights <- result$positional_weights
    post_weight_umi_correction <- FALSE
    if (do_umi_correction && !is.null(weights)) {
        validate_umi_correction_timing(result$parameters$umi_correction_timing)
        post_weight_umi_correction <- identical(result$parameters$umi_correction_timing, "post")
    }

    use_weights <- !is.null(weights) && !is.null(index$distances)
    if (use_weights) {
        dist_col <- if (identical(result$positional_bias_type, "3p")) "dist_3p" else "dist_5p"
        distance_quantiles <- NULL
        if (dist_col %in% names(index$distances)) {
            distance_quantiles <- stats::quantile(
                index$distances[[dist_col]],
                probs = seq(0, 1, length.out = length(weights) + 1L),
                na.rm = TRUE
            )
        }
    }

    information <- setNames(numeric(length(beta)), index$transcripts)
    for (j in seq_along(beta)) {
        p_data <- index$p_matrices[[j]]
        p <- p_data$x
        if (length(p) == 0L) next
        if (do_umi_correction && !post_weight_umi_correction) {
            p <- p / sum(p)
        }
        if (use_weights) {
            if (dist_col %in% names(p_data)) {
                bin_idx <- cut(p_data[[dist_col]], breaks = distance_quantiles,
                               labels = FALSE, include.lowest = TRUE)
                bin_idx[is.na(bin_idx)] <- 1L
            } else {
                bin_idx <- rep(1L, length(p))
            }
            p <- p * weights[bin_idx]
            if (post_weight_umi_correction) {
                p <- p / sum(p)
            }
        }
        if (any(!is.finite(p)) || any(p < 0)) {
            cli::cli_abort("Invalid short-read probabilities for {.val {index$transcripts[j]}}")
        }
        lambda <- fitted_values[p_data$i]
        keep <- p > 0
        if (any(!is.finite(lambda[keep])) || any(lambda[keep] <= 0)) {
            cli::cli_abort("Invalid fitted EC counts for {.val {index$transcripts[j]}}")
        }
        information[j] <- sum(p[keep]^2 / lambda[keep])
    }

    lr_probs <- result$lr_coverage_probs
    if (!is.null(lr_probs)) {
        if (length(lr_probs) != length(beta) || any(!is.finite(lr_probs)) ||
            any(lr_probs < 0)) {
            cli::cli_abort("Invalid long-read coverage probabilities")
        }
        if (!is.null(names(lr_probs)) && !identical(names(lr_probs), index$transcripts)) {
            cli::cli_abort("Long-read coverage probabilities must match the index order")
        }
        lambda_lr <- lr_probs * beta
        keep <- lr_probs > 0
        information[keep] <- information[keep] + lr_probs[keep]^2 / lambda_lr[keep]
    }
    bad <- !is.finite(information) | information <= 0
    if (any(bad)) {
        transcript <- index$transcripts[which(bad)[1L]]
        cli::cli_abort("Expected information must be positive and finite: {.val {transcript}}")
    }

    list(beta = beta, information = information)
}
