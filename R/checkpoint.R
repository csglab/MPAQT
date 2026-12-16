# Checkpoints are scoped to one quantification call. The caller owns storage.
.mpaqt_validate_checkpoint <- function(checkpoint) {
    if (is.null(checkpoint)) return(invisible(NULL))
    if (!is.list(checkpoint) || anyDuplicated(names(checkpoint)) ||
        !is.function(checkpoint[["resume"]]) || !is.function(checkpoint[["save"]])) {
        stop("checkpoint must be NULL or a list with resume and save functions.",
             call. = FALSE)
    }
    invisible(NULL)
}

# Keep the pooled prequantification separate from each cluster's fit.
.mpaqt_cluster_checkpoint <- function(checkpoint, cluster) {
    if (is.null(checkpoint)) return(NULL)
    key <- paste0("postquant/", cluster)
    list(
        resume = function(stage, inputs) {
            inputs$stage <- key
            state <- checkpoint$resume(key, inputs)
            if (!is.null(state) && !identical(state$stage, key)) {
                stop("Checkpoint does not belong to this cluster.", call. = FALSE)
            }
            if (!is.null(state)) state$stage <- stage
            state
        },
        save = function(stage, state) {
            state$stage <- key
            checkpoint$save(key, state)
        }
    )
}

# Validate the state before passing its vectors to the E-step.
.mpaqt_resume <- function(checkpoint, inputs, max_iter) {
    state <- checkpoint$resume(inputs$stage, inputs)
    if (is.null(state)) return(NULL)
    pre <- identical(inputs$stage, "prequant")
    required <- c("stage", "iter", "converged", "ll", "prev_ll", "beta", "y", "prior_mean",
                  if (pre) c("prior_variance", "positional_weights")
                  else c("prior_var", "prior_predictions", "prior_refits"))
    if (!is.list(state) || anyDuplicated(names(state)) || !all(required %in% names(state))) {
        stop("Incomplete or ambiguous checkpoint state.", call. = FALSE)
    }
    valid <- function(x, n = 1L) {
        is.numeric(x) && length(x) == n && all(is.finite(x))
    }
    if (!identical(state$stage, inputs$stage) ||
        !valid(state$iter) || state$iter != floor(state$iter) ||
        state$iter < 1L || state$iter > max_iter ||
        !is.logical(state$converged) || length(state$converged) != 1L || is.na(state$converged) ||
        !valid(state$ll) || !valid(state$prev_ll) || !valid(state$prior_mean) ||
        !valid(state$beta, inputs$n_transcripts) || !valid(state$y, inputs$n_ecs) ||
        (pre && (!valid(state$prior_variance) ||
                 !valid(state$positional_weights, inputs$n_bins))) ||
        (!pre && (!valid(state$prior_var) || !valid(state$prior_refits) ||
                  !valid(state$prior_predictions, inputs$n_transcripts)))) {
        stop("Invalid checkpoint state for this stage, input size or iteration limit.",
             call. = FALSE)
    }
    state
}
