# Exercise 2.5.1 on small inputs without downloading reference data.

joint_test_index <- function() {
    index <- mock_mpaqt_index(n_transcripts = 12, n_ec = 8)
    # The LR Poisson fit uses the supplied design without adding an intercept.
    index$covariates <- cbind(intercept = 1, gc = seq(-1, 1, length.out = 12))
    rownames(index$covariates) <- index$transcripts
    index
}

test_that("short-read, long-read and joint estimates agree across backends", {
    set.seed(251)
    index <- joint_test_index()
    sr <- mock_short_read_counts(index)
    lr <- mock_long_read_counts(index)
    bias <- new_mpaqt_prequant(
        weights = c(0.7, 1.3), quantiles = c(0, 50, 100),
        bias_type = "3p", n_bins = 2L, converged = TRUE, iterations = 2L,
        initial_beta = setNames(rep(1, 12), index$transcripts)
    )
    run <- function(mode, backend) {
        mpaqt_postquant(
            index, sr_counts = if (mode != "lr") sr,
            lr_counts = if (mode != "sr") lr,
            prequant = if (mode == "joint") bias,
            do_umi_correction = mode == "joint",
            max_iter = 5L, convergence_start = 6L,
            backend = backend, verbose = FALSE
        )
    }
    for (mode in c("sr", "lr", "joint")) {
        cpp <- run(mode, "cpp")
        ref <- run(mode, "R")
        expect_true(cpp$diagnostics$estep_compiled)
        expect_false(ref$diagnostics$estep_compiled)
        expect_identical(cpp$diagnostics$estep_weighted, mode == "joint")
        expect_identical(names(tpm(cpp)), index$transcripts)
        expect_true(all(is.finite(tpm(cpp)) & tpm(cpp) >= 0))
        expect_equal(sum(tpm(cpp)), 1e6, tolerance = 1e-10)
        expect_equal(tpm(cpp), tpm(ref), tolerance = 1e-9)
        if (mode != "sr") {
            expect_length(cpp$lr_coverage_probs, length(index$transcripts))
            expect_true(all(is.finite(cpp$lr_coverage_probs) & cpp$lr_coverage_probs > 0))
        }
    }
})

test_that("an unsorted test index warns and reports the R fallback", {
    set.seed(255)
    index <- joint_test_index()
    first <- index$p_matrices[[1L]]
    index$p_matrices[[1L]] <- first[rev(seq_len(nrow(first))), ]
    sr <- mock_short_read_counts(index)
    expect_warning(
        fit <- mpaqt_postquant(index, sr_counts = sr, max_iter = 2L, verbose = FALSE),
        "not strictly increasing"
    )
    expect_false(fit$diagnostics$estep_compiled)
    ref <- mpaqt_postquant(index, sr_counts = sr, max_iter = 2L, backend = "R", verbose = FALSE)
    expect_equal(tpm(fit), tpm(ref), tolerance = 1e-9)
})

test_that("long reads alone work in the single-cell wrapper", {
    set.seed(252)
    index <- mock_mpaqt_index(n_transcripts = 12, n_ec = 8)
    lr <- mock_long_read_counts(index)
    by_group <- mpaqt_quant_sc(index, lr_counts_list = list(group = lr),
                               max_iter = 4L, verbose = FALSE)
    single <- mpaqt_quant(index, lr_counts = lr, max_iter = 4L, verbose = FALSE)
    expect_named(by_group, "group")
    expect_equal(tpm(by_group$group), tpm(single), tolerance = 1e-10)
    lr$counts[] <- 0
    expect_error(mpaqt_quant(index, lr_counts = lr, verbose = FALSE), "positive long-read")
})

test_that("the wrapper forwards k and prior_start to the prior updates", {
    set.seed(253)
    index <- mock_mpaqt_index(n_transcripts = 12, n_ec = 8)
    sr <- mock_short_read_counts(index)
    prior <- data.frame(transcript_id = index$transcripts, PC1 = seq_len(12))
    # Isolate the schedule from training a mixed model on only twelve rows.
    calls <- 0L
    local_mocked_bindings(update_prior_predictions = function(transcript_abundances, ...) {
        calls <<- calls + 1L
        list(predictions = log(transcript_abundances), variance = 1)
    })
    fit <- function(k) {
        mpaqt_quant(index, sr_counts = sr, prior_model = prior,
                    prior_start = 2L, max_iter = 12L, convergence_start = 13L,
                    k = k, verbose = FALSE)
    }
    spaced <- fit(5L)
    expect_equal(calls, 3L)  # iterations 2, 7 and 12
    expect_equal(spaced$diagnostics$prior_refits, calls)
    calls <- 0L
    dense <- fit(1L)
    expect_equal(calls, 11L)
    expect_equal(dense$diagnostics$prior_refits, calls)
})

test_that("generate_prior preserves IDs and writes PCA scores from log TPMs", {
    dir <- test_temp_dir()
    on.exit(unlink(dir, recursive = TRUE))
    input <- file.path(dir, "tpm.tsv")
    output <- file.path(dir, "prior.tsv")
    raw <- data.frame(transcript_id = c("tx3", "tx1", "tx4", "tx2"),
                      gene_id = c("a", "b", "a", "b"),
                      A = c(1, 2, 3, 6), B = c(8, 6, 9, 2))
    data.table::fwrite(raw, input, sep = "\t")
    expect_identical(generate_prior(input, output), output)
    prior <- utils::read.delim(output)
    expect_named(prior, c("transcript_id", "PC1", "PC2"))
    expect_identical(prior$transcript_id, raw$transcript_id)
    # Row inner products are invariant to the arbitrary signs of PCA axes.
    scaled <- scale(log(as.matrix(raw[c("A", "B")])))
    expect_equal(unname(tcrossprod(as.matrix(prior[-1]))),
                 unname(tcrossprod(scaled)), tolerance = 1e-9)
    raw$A[1] <- -1
    data.table::fwrite(raw, input, sep = "\t")
    expect_error(generate_prior(input, output), "nonnegative")
    raw$A[1] <- 1
    raw$transcript_id[1] <- raw$transcript_id[2]
    data.table::fwrite(raw, input, sep = "\t")
    expect_error(generate_prior(input, output), "unique")
})

test_that("inferred counts preserve transcript and sample order and require SR", {
    set.seed(254)
    index <- joint_test_index()
    sr <- mock_short_read_counts(index)
    lr <- mock_long_read_counts(index)
    run <- function(s, l) {
        mpaqt_quant(index, sr_counts = s, lr_counts = l,
                    max_iter = 4L, verbose = FALSE)
    }
    fits <- list(short = run(sr, NULL), joint = run(sr, lr))
    dir <- test_temp_dir()
    on.exit(unlink(dir, recursive = TRUE))
    paths <- mpaqt_save_inferred_counts(fits, index, dir)
    x <- readRDS(paths$rds)
    tab <- utils::read.csv(paths$combined)
    expect_identical(rownames(x$counts), index$transcripts)
    expect_identical(colnames(x$counts), names(fits))
    expect_true(all(is.finite(x$counts_unrounded) & x$counts_unrounded >= 0))
    expect_equal(x$N_eff, colSums(x$counts_unrounded))
    expect_equal(x$counts, round(x$counts_unrounded))
    expect_identical(tab$transcript_id, index$transcripts)
    expect_named(tab, c("transcript_id", names(fits)))
    expect_equal(unname(as.matrix(tab[-1])), unname(x$counts))
    for (id in names(fits)) {
        single <- utils::read.csv(paths$csv[[id]])
        expect_identical(single$transcript_id, index$transcripts)
        expect_equal(single$inferred_count, tab[[id]])
    }
    expect_error(mpaqt_save_inferred_counts(run(NULL, lr), index, dir),
                 "short-read or joint")
})
