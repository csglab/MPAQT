checkpoint_store <- function(states) {
    list(
        resume = function(stage, inputs) {
            stopifnot(identical(stage, inputs$stage))
            states[[stage]]
        },
        save = function(stage, state) {
            stopifnot(identical(stage, state$stage))
            states[[stage]] <- state
        }
    )
}

test_that("checkpoint callbacks are optional and validated at each entry point", {
    for (fn in list(mpaqt_prequant, mpaqt_postquant, mpaqt_quant,
                    mpaqt_quant_bulk, mpaqt_quant_sc)) {
        expect_true("checkpoint" %in% names(formals(fn)))
        expect_null(formals(fn)$checkpoint)
        expect_error(fn(index = NULL, checkpoint = list(save = identity)), "resume and save")
    }
})

test_that("prequantification and weighted joint fits resume on either backend", {
    set.seed(251)
    index <- mock_mpaqt_index(12, 8)
    index$covariates <- cbind(intercept = 1, gc = seq(-1, 1, length.out = 12))
    rownames(index$covariates) <- index$transcripts
    sr <- mock_short_read_counts(index)
    lr <- mock_long_read_counts(index)
    for (backend in c("cpp", "R")) {
        states <- new.env(parent = emptyenv())
        checkpoint <- checkpoint_store(states)
        pre <- function(n, cp = NULL) {
            mpaqt_prequant(index, sr, n_bins = 2L, max_iter = n, weight_update_start = 2L,
                           convergence_start = 10L, verbose = FALSE, backend = backend,
                           checkpoint = cp)
        }
        pre(3L, checkpoint)
        bias <- pre(6L, checkpoint)
        direct <- pre(6L)
        expect_equal(bias$weights, direct$weights)
        expect_equal(bias$initial_beta, direct$initial_beta)
        expect_equal(states$prequant$iter, 6L)

        fit <- function(n, cp = NULL) {
            mpaqt_postquant(index, sr_counts = sr, lr_counts = lr, prequant = bias,
                            max_iter = n, convergence_start = 10L, verbose = FALSE,
                            backend = backend, checkpoint = cp)
        }
        fit(3L, checkpoint)
        resumed <- fit(6L, checkpoint)
        direct <- fit(6L)
        expect_equal(resumed$iterations, 6L)
        expect_equal(tpm(resumed), tpm(direct), tolerance = 1e-12)
        expect_equal(resumed$lr_coverage_probs, direct$lr_coverage_probs, tolerance = 1e-12)
        expect_equal(tpm(fit(6L, checkpoint)), tpm(direct), tolerance = 1e-12)
        expect_error(fit(2L, checkpoint), "iteration limit")
        states$postquant$beta <- numeric(1)
        expect_error(fit(6L, checkpoint), "Invalid checkpoint")
        states$postquant$y <- NULL
        expect_error(fit(6L, checkpoint), "Incomplete")
    }
})

test_that("bulk checkpoints retain a scheduled prior update", {
    set.seed(253)
    index <- mock_mpaqt_index(12, 8)
    sr <- mock_short_read_counts(index)
    prior <- data.frame(transcript_id = index$transcripts, PC1 = seq_len(12))
    local_mocked_bindings(update_prior_predictions = function(transcript_abundances, ...) {
        list(predictions = log(transcript_abundances), variance = 1)
    })
    fit <- function(n, cp = NULL) {
        expect_warning(
            result <- mpaqt_quant_bulk(index, sr_counts = sr, prior = prior,
                                       prior_start = 2L, k = 5L, max_iter = n,
                                       convergence_start = 20L, verbose = FALSE, checkpoint = cp),
            "deprecated"
        )
        result
    }
    states <- new.env(parent = emptyenv())
    cp <- checkpoint_store(states)
    fit(7L, cp)
    expect_equal(states$postquant$prior_refits, 2L)
    resumed <- fit(12L, cp)
    expect_equal(resumed$diagnostics$prior_refits, 3L)
    expect_equal(tpm(resumed), tpm(fit(12L)), tolerance = 1e-12)
})

test_that("single-cell long-read checkpoints are independent for each cluster", {
    set.seed(252)
    index <- mock_mpaqt_index(12, 8)
    counts <- list(A = mock_long_read_counts(index), B = mock_long_read_counts(index))
    states <- new.env(parent = emptyenv())
    cp <- checkpoint_store(states)
    fit <- function(n, cp = NULL) {
        mpaqt_quant_sc(index, lr_counts_list = counts, max_iter = n,
                       convergence_start = 10L, verbose = FALSE, checkpoint = cp)
    }
    fit(3L, cp)
    expect_setequal(ls(states), c("postquant/A", "postquant/B"))
    expect_equal(lapply(fit(6L, cp), tpm), lapply(fit(6L), tpm), tolerance = 1e-12)
    states[["postquant/A"]] <- states[["postquant/B"]]
    expect_error(fit(6L, cp), "this cluster")
})
