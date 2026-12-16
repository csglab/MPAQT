#' Generate a PCA prior from transcript expression
#'
#' Write transcript scores from a principal component analysis of reference
#' TPMs. Transcripts are observations and samples are variables.
#'
#' @param tpm_file Tab-separated transcript-by-sample TPM file, optionally
#'   gzipped. The first column contains transcript IDs. A second column named
#'   \code{gene_id}, \code{gene_name}, \code{gene}, or \code{Description} is
#'   skipped; all remaining columns are samples. GCT 1.2 headers are supported.
#' @param output_file Path for the tab-separated prior file. Its first column
#'   is \code{transcript_id}, followed by \code{PC1}, \code{PC2}, etc.
#' @param n_pcs Maximum number of components to write (default: 200). Capped
#'   at the number of samples and the number of transcripts minus one.
#' @return The output file path, invisibly. Read the TSV with
#'   \code{data.table::fread()} to use it as \code{prior_model} in
#'   [mpaqt_postquant()].
#' @details PCA uses \code{log(TPM + 1e-30)} and centers and scales each
#'   sample. Constant sample columns are replaced on the log scale by normal
#'   draws with mean zero and standard deviation \code{1e-30} before scaling.
#'   Use \code{set.seed()} before calling for reproducible draws. Transcript
#'   IDs and row order are preserved. PCA uses a dense matrix; gzipped inputs
#'   also need temporary disk space for the uncompressed file.
#' @export
generate_prior <- function(tpm_file, output_file, n_pcs = 200L) {
    if (!is.character(tpm_file) || length(tpm_file) != 1L ||
        !file.exists(tpm_file) || dir.exists(tpm_file)) {
        cli::cli_abort("Supply an existing TPM file in {.arg tpm_file}.")
    }
    if (!is.character(output_file) || length(output_file) != 1L ||
        is.na(output_file) || !nzchar(output_file) || dir.exists(output_file) ||
        !dir.exists(dirname(output_file))) {
        cli::cli_abort("Supply an output file path in an existing directory.")
    }
    if (file.exists(output_file) && normalizePath(output_file) == normalizePath(tpm_file)) {
        cli::cli_abort("The input and output files must be different.")
    }
    if (!is.numeric(n_pcs) || length(n_pcs) != 1L || !is.finite(n_pcs) ||
        n_pcs < 1 || n_pcs != floor(n_pcs)) {
        cli::cli_abort("{.arg n_pcs} must be a positive integer.")
    }

    input <- tpm_file
    if (grepl("\\.gz$", tpm_file, ignore.case = TRUE)) {
        input <- tempfile(fileext = ".tsv")
        on.exit(unlink(input), add = TRUE)
        src <- gzfile(tpm_file, "rb")
        dest <- file(input, "wb")
        tryCatch({
            repeat {
                block <- readBin(src, "raw", n = 8L * 1024L * 1024L)
                if (!length(block)) break
                writeBin(block, dest)
            }
        }, finally = { close(src); close(dest) })
    }

    first_line <- readLines(input, n = 1L, warn = FALSE)
    skip <- if (identical(first_line, "#1.2")) 2L else 0L
    if (identical(first_line, "#1.3")) cli::cli_abort("Use a plain TSV or GCT 1.2 file.")
    tab <- data.table::fread(file = input, sep = "\t", header = TRUE, skip = skip,
                             colClasses = list(character = 1L))
    samples <- seq_len(ncol(tab))[-1L]
    if (length(samples) && tolower(names(tab)[2L]) %in% c("gene_id", "gene_name", "gene", "description")) {
        samples <- samples[-1L]
    }
    if (nrow(tab) < 2L || !length(samples)) {
        cli::cli_abort("PCA requires at least two transcripts and one sample.")
    }
    ids <- tab[[1L]]
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
        cli::cli_abort("Transcript IDs must be non-missing, non-empty and unique.")
    }

    expr <- matrix(NA_real_, nrow(tab), length(samples))
    n_constant <- 0L
    for (j in seq_along(samples)) {
        x <- tab[[samples[j]]]
        if (!is.numeric(x) || any(!is.finite(x)) || any(x < 0)) {
            cli::cli_abort("Sample {.val {names(tab)[samples[j]]}} must contain finite, nonnegative TPMs.")
        }
        x <- log(as.double(x) + 1e-30)
        if (stats::sd(x) == 0) {
            x <- stats::rnorm(length(x), mean = 0, sd = 1e-30)
            n_constant <- n_constant + 1L
        }
        expr[, j] <- x
    }
    rm(tab)
    if (n_constant) {
        cli::cli_alert_info("Replaced {n_constant} constant sample column{?s} before scaling.")
    }
    k <- min(n_pcs, ncol(expr), nrow(expr) - 1L)
    scores <- stats::prcomp(expr, center = TRUE, scale. = TRUE, rank. = k)$x
    prior <- cbind(data.table::data.table(transcript_id = ids), data.table::as.data.table(scores))
    data.table::fwrite(prior, file = output_file, sep = "\t")
    invisible(output_file)
}
