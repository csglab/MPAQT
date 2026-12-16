# Algorithm: EM algorithm for transcript quantification
# Core EM loop and likelihood computation

# Declare data.table column names to avoid R CMD check NOTEs
utils::globalVariables(c(
    "avg_distance", "range", "tr_index", "ec_index", "indices", "i", "x",
    "putbetat", "betat"
))

#' Run EM algorithm for transcript quantification
#'
#' Main EM algorithm that estimates transcript abundances from short-read,
#' long-read, or joint RNA-seq data. This is an internal function
#' called by the main quantification API.
#'
#' @param index An mpaqt_index object
#' @param sr_counts Short-read EC counts (named numeric vector, optional)
#' @param lr_counts Long-read transcript counts (optional)
#' @param positional_weights Positional bias weights (optional)
#' @param bias_type Type of positional bias ("3p" or "5p")
#' @param post_weight_umi_correction Whether to normalize short-read
#'   probabilities after applying positional weights
#' @param max_iter Maximum number of iterations
#' @param tolerance Convergence tolerance
#' @param use_prior Whether to use prior predictions
#' @param use_regularization Use regularization when updating transcript abundance.
#' @param covariate_matrix Transcript-by-feature matrix for fitting the prior, or NULL.
#' @param prior_predictions Prior mean for each transcript (optional)
#' @param prior_start Iteration to start using prior
#' @param convergence_start Iteration to start checking convergence
#' @param k Positive integer. Refit the prior every k iterations starting at prior_start. We recommend k = 1 for estimation accuracy. Larger values reduce refit time. Ignored without a fitted prior.
#' @param backend Use the compiled kernels by default ("cpp") or the interpreted implementation ("R").
#' @param checkpoint Optional list of two functions scoped to this call.
#'   `resume(stage, inputs)` returns `NULL` for a new fit or the unchanged
#'   state captured by `save(stage, state)` after a completed iteration.
#'   Stages are `"prequant"` and `"postquant"`. The caller manages storage
#'   and must verify the same index, data, model settings and package version
#'   before resuming. You may raise `max_iter`. Leave this argument `NULL`
#'   to run without saving or restoring state.
#' @param verbose Print progress
#'
#' @return List with quantification results
#' @keywords internal
run_em_algorithm <- function(
    index,
    sr_counts = NULL,
    lr_counts = NULL,
    positional_weights = NULL,
    bias_type = "3p",
    post_weight_umi_correction = FALSE,
    max_iter = 100L,
    tolerance = 1e-4,
    use_prior = FALSE,
    use_regularization = TRUE,
    prior_predictions = NULL,
    covariate_matrix = NULL,
    prior_start = 25L,
    convergence_start = 25L,
    verbose = TRUE,
    k = 1L,
    backend = "cpp",
    checkpoint = NULL
) {
    backend <- .mpaqt_backend(backend)
    .mpaqt_validate_checkpoint(checkpoint)
    k <- .mpaqt_k(k)

    # Initialize variables
    n_transcripts <- length(index$p_matrices)
    n_ecs <- length(sr_counts)
    has_sr <- !is.null(sr_counts)

    # Transcript abundances (beta)
    beta <- rep(0, n_transcripts)
    names(beta) <- index$transcripts

    # Expected EC counts
    y <- rep(0, n_ecs)

    # Long-read setup
    has_lr <- !is.null(lr_counts) && sum(lr_counts) > 0
    if (is.null(lr_counts)) {
        lr_counts <- rep(0, n_transcripts)
    }
    lr_probs <- rep(0, n_transcripts)
    lr_model <- NULL
    lr_counts[!is.finite(lr_counts)] <- 0

    if (!has_sr) {
        if (!has_lr) {
            cli::cli_abort("Short-read counts or positive long-read counts are required")
        }
        if (length(lr_counts) != n_transcripts) {
            cli::cli_abort("Long-read counts must match the index transcript count")
        }
        if (!is.null(names(lr_counts)) && !identical(names(lr_counts), index$transcripts)) {
            cli::cli_abort("Long-read transcript names must match the index in the same order")
        }

        sr_counts <- numeric(0)
        beta[] <- pmax(lr_counts, 1e-10)
        lr_fit <- fit_long_read_model(lr_counts, beta, covariates = NULL)
        lr_probs <- lr_fit$probs
        lr_model <- lr_fit$model
    }

    # Prior parameters
    prior_mean <- 0
    prior_var <- 1
    if (is.null(prior_predictions)) {
        prior_predictions <- rep(0, n_transcripts)
    }

    # Convergence tracking
    prev_ll <- NA
    ref_dll <- NA
    converged <- FALSE

    # Distance bin assignments (computed on first iteration)
    bin_assignments <- vector("list", n_transcripts)

    # Compute global distance quantiles ONCE (before EM loop)
    # This matches the old implementation which computed quantiles from index$D
    distance_quantiles <- NULL
    if (has_sr && !is.null(positional_weights) && !is.null(index$distances)) {
        n_bins <- length(positional_weights)
        dist_col <- if (bias_type == "3p") "dist_3p" else "dist_5p"
        if (dist_col %in% names(index$distances)) {
            distance_quantiles <- stats::quantile(
                index$distances[[dist_col]],
                probs = seq(0, 1, length.out = n_bins + 1),
                na.rm = TRUE
            )
        }
    }

    # Determine execution path: fast (no weights) vs weighted
    use_weights <- has_sr && !is.null(positional_weights) && !is.null(index$distances)

    # Flatten the short-read probabilities once for the compiled E-step.
    .mpaqt_flat <- NULL
    if (.mpaqt_use_cpp(backend)) {
        .mpaqt_flat <- tryCatch(
            if (has_sr) {
                mpaqt_flatten_pmatrices(index, bias_type, distance_quantiles,
                                        weighted = use_weights)
            } else {
                list(ptr = integer(n_transcripts + 1L), ec = integer(0),
                     x = numeric(0), bin = integer(0))
            },
            error = function(e) {
                warning("Compiled E-step unavailable (", conditionMessage(e),
                        "); falling back to the interpreted loop.", call. = FALSE)
                NULL
            })
    }
    # The unweighted branch multiplies every nonzero by this single weight; see the
    # equivalence argument on the dispatch below.
    .unit_weights <- 1.0

    # Resolve the cadence once per call. The update follows the stopping check.
    .prior_every <- k
    if (use_prior && .prior_every != 1L && verbose) {
        cat(sprintf("Refitting the GPBoost prior every %d iterations from iteration %d\n",
                    .prior_every, prior_start))
    }
    .prior_refits <- 0L

    # Main EM loop
    .start_iter <- 1L
    if (!is.null(checkpoint)) {
        # Omit the stopping limit so a longer run can continue the same fit.
        checkpoint_inputs <- list(
            transcripts = index$transcripts,
            stage = "postquant", n_transcripts = n_transcripts, n_ecs = n_ecs,
            sr_counts = sr_counts, positional_weights = positional_weights,
            covariate_matrix = covariate_matrix, bias_type = bias_type,
            tolerance = tolerance, prior_start = prior_start,
            convergence_start = convergence_start, use_prior = use_prior,
            use_regularization = use_regularization,
            post_weight_umi_correction = post_weight_umi_correction,
            prior_every = .prior_every, backend = backend)
        if (has_lr) checkpoint_inputs$lr_counts <- lr_counts
        checkpoint_inputs$prior_predictions <- prior_predictions
        state <- .mpaqt_resume(checkpoint, checkpoint_inputs, max_iter)
        if (!is.null(state)) {
            beta <- state$beta
            y <- state$y
            prior_mean <- state$prior_mean
            prior_var <- state$prior_var
            prior_predictions <- state$prior_predictions
            prev_ll <- state$prev_ll
            ll <- state$ll
            converged <- state$converged
            .prior_refits <- state$prior_refits
            iter <- state$iter
            .start_iter <- state$iter + 1L
            if (has_lr) {
                # Recover the probabilities used by the next E-step.
                lr_fit <- fit_long_read_model(
                    lr_counts, beta, covariates = if (has_sr) index$covariates else NULL
                )
                lr_probs <- lr_fit$probs
                lr_model <- lr_fit$model
            }
        }
    }

    if (!converged && .start_iter <= max_iter) for (iter in seq.int(.start_iter, max_iter)) {
        if (verbose) {
            cat(sprintf("\rIteration %3d/%3d |", iter, max_iter))
        }

        # E-step: Update transcript abundances
        if (!use_weights) {
            # ================================================================
            # FAST PATH: No positional weights
            # ================================================================
            eps <- 1e-30

            if (!is.null(.mpaqt_flat)) {
            # the SAME compiled kernel as the weighted branch, with unit weights.
            #
            # Why this is exact rather than approximate. estep_post.cpp computes
            #   wsp[k] = X[lo + k] * PW[BIN[lo + k] - 1]
            # and the unweighted flatten sets every BIN entry to 1, so PW[0] == 1.0 and the
            # product is X[k] * 1.0 -- exact in IEEE-754 for every finite value, denormals
            # included. That is precisely the `probs <- sr_probs` the interpreted branch below
            # assigns. Diffing the two interpreted numeric cores (this branch and the weighted
            # one) leaves 43 of 44 lines byte-identical; the single difference is the y scatter,
            #   interpreted here : y[p_data$i] <- y[p_data$i] + p_data$x          * delta
            #   weighted branch  : y[ec_idx]   <- y[ec_idx]   + weighted_sr_probs * delta
            # and `ec_idx` IS `p_data$i` while `weighted_sr_probs` IS `p_data$x * 1.0`. So the
            # two collapse onto each other and no new kernel is needed.
            #
            # post_umi is FALSE, not a passthrough: this branch has no UMI renormalisation at
            # all, and enabling it would divide every prob by its transcript's sum.
            .r <- post_estep_weighted(
                beta, y, sr_counts,
                .mpaqt_flat$ptr, .mpaqt_flat$ec, .mpaqt_flat$x, .mpaqt_flat$bin,
                .unit_weights, FALSE, iter,
                use_regularization, use_prior, prior_start, prior_predictions,
                prior_mean, prior_var, has_lr, lr_counts, lr_probs, index$transcripts,
                has_sr = has_sr)
            beta <- .r$beta
            y    <- .r$y
            } else {
            for (j in seq_len(n_transcripts)) {
                p_data <- if (has_sr) index$p_matrices[[j]] else NULL
                ec_idx <- p_data$i
                sr_probs <- p_data$x
                probs <- sr_probs

                obs <- sr_counts[ec_idx]
                exp_counts <- y[ec_idx]

                # Add long-read contribution
                if (has_lr && (!has_sr || lr_counts[j] > 0)) {
                    obs <- c(obs, lr_counts[j])
                    exp_counts <- c(exp_counts, beta[j] * lr_probs[j])
                    probs <- c(probs, lr_probs[j])
                }

                # Compute Newton-Raphson update
                if (iter == 1) {
                    # First iteration: Gaussian approximation (stable near zero)
                    residuals <- obs - exp_counts
                    delta <- sum(residuals * probs) / sum(probs^2)
                } else {
                    # Subsequent iterations: Poisson likelihood
                    ratio <- (obs + eps) / (exp_counts + eps)
                    gradient <- sum(probs * (1 - ratio))
                    hessian <- sum((obs + eps) * (probs / (exp_counts + eps))^2)
                    delta_unreg <- -gradient / hessian

                    # Apply regularization if enabled
                    if (use_regularization && beta[j] > 0) {
                        prior_mu <- if (use_prior && iter >= prior_start) {
                            prior_predictions[j]
                        } else {
                            prior_mean
                        }

                        log_beta <- log(beta[j])
                        gradient <- gradient + (log_beta - prior_mu) / (beta[j] * prior_var)
                        hessian <- hessian + (-log_beta + prior_mu + 1) / (beta[j]^2 * prior_var)
                        delta_reg <- -gradient / hessian
                        delta_prior <- exp(prior_mu) - beta[j]

                        delta_min <- min(delta_unreg, delta_prior)
                        delta_max <- max(delta_unreg, delta_prior)

                        if (delta_reg < delta_min || delta_reg > delta_max) {
                            # Bounded optimization
                            lower <- max(-beta[j] + eps, delta_min)
                            upper <- max(-beta[j] + eps, delta_max)

                            obj_fn <- function(x) {
                                new_beta <- beta[j] + x
                                reg <- (log(new_beta) - prior_mu)^2 / (2 * prior_var)
                                new_exp <- exp_counts + probs * x
                                nll <- sum(new_exp - obs * log(new_exp + eps))
                                reg + nll
                            }

                            delta <- stats::optimize(obj_fn, c(lower, upper))$minimum
                        } else {
                            delta <- delta_reg
                        }
                    } else {
                        delta <- delta_unreg
                    }
                }

                # Apply update with bounds
                if (is.na(delta) || is.infinite(delta)) delta <- 0
                delta <- max(-beta[j] + 1e-10, delta)

                beta[j] <- beta[j] + delta

                # Update expected counts (no weight multiplication needed)
                if (has_sr) {
                    y[p_data$i] <- y[p_data$i] + p_data$x * delta
                }
            }
            }
        } else {
            # ================================================================
            # WEIGHT PATH: With positional weights - INLINED for performance
            # ================================================================
            # Avoids 38M function calls by inlining compute_newton_update()
            # and compute_regularized_newton_step() directly in the loop
            eps <- 1e-30
            dist_col <- if (bias_type == "3p") "dist_3p" else "dist_5p"

            if (!is.null(.mpaqt_flat)) {
            # Compiled E-step. Bit-identical to the loop in the else branch: long-double
            # reductions to match R's sum(), x*x for x^2, R's own Brent transcribed from
            # src/appl/fmin.c, and R's NaN comparison semantics. The y scatter stays
            # sequential (Gauss-Seidel) because transcript j feeds j+1.
            #
            # Guarded in place rather than re-indented: the body below is byte-for-byte the
            # interpreted path, so the diff shows what changed instead of a whitespace wall.
            .r <- post_estep_weighted(
                beta, y, sr_counts,
                .mpaqt_flat$ptr, .mpaqt_flat$ec, .mpaqt_flat$x, .mpaqt_flat$bin,
                positional_weights, post_weight_umi_correction, iter,
                use_regularization, use_prior, prior_start, prior_predictions,
                prior_mean, prior_var, has_lr, lr_counts, lr_probs, index$transcripts)
            beta <- .r$beta
            y    <- .r$y
            } else {
            for (j in seq_len(n_transcripts)) {
                p_data <- index$p_matrices[[j]]
                ec_idx <- p_data$i
                sr_probs <- p_data$x

                obs <- sr_counts[ec_idx]
                exp_counts <- y[ec_idx]

                # Compute or retrieve positional weights
                if (iter == 1 || is.null(bin_assignments[[j]])) {
                    # First iteration: compute bin assignments from distances
                    if (dist_col %in% names(p_data)) {
                        distances <- p_data[[dist_col]]
                        bin_idx <- cut(distances, breaks = distance_quantiles,
                                      labels = FALSE, include.lowest = TRUE)
                        bin_idx[is.na(bin_idx)] <- 1L
                    } else {
                        bin_idx <- rep(1L, length(sr_probs))
                    }
                    bin_assignments[[j]] <- bin_idx
                    weights <- positional_weights[bin_idx]
                } else {
                    # Use cached bin assignments
                    bin_idx <- bin_assignments[[j]]
                    weights <- positional_weights[bin_idx]
                }

                weighted_sr_probs <- sr_probs * weights
                if (post_weight_umi_correction) {
                    total <- sum(weighted_sr_probs)

                    if (!is.finite(total) || total <= 0) {
                        cli::cli_abort(c(
                            "Invalid weighted P matrix for UMI correction",
                            "x" = "Transcript {.val {index$transcripts[[j]]}} has weighted x-sum {.val {total}}"
                        ))
                    }

                    weighted_sr_probs <- weighted_sr_probs / total
                }

                probs <- weighted_sr_probs

                # Add long-read contribution
                if (has_lr && lr_counts[j] > 0) {
                    obs <- c(obs, lr_counts[j])
                    exp_counts <- c(exp_counts, beta[j] * lr_probs[j])
                    probs <- c(probs, lr_probs[j])
                }

                if (iter == 1) {
                    # First iteration: Gaussian approximation (stable near zero)
                    residuals <- obs - exp_counts
                    delta <- sum(residuals * probs) / sum(probs^2)
                } else {
                    # Subsequent iterations: Poisson likelihood with weights
                    ratio <- (obs + eps) / (exp_counts + eps)
                    gradient <- sum(probs * (1 - ratio))
                    hessian <- sum((obs + eps) * (probs / (exp_counts + eps))^2)
                    delta_unreg <- -gradient / hessian

                    # Apply regularization if enabled
                    if (use_regularization && beta[j] > 0) {
                        prior_mu <- if (use_prior && iter >= prior_start) {
                            prior_predictions[j]
                        } else {
                            prior_mean
                        }

                        log_beta <- log(beta[j])
                        gradient <- gradient + (log_beta - prior_mu) / (beta[j] * prior_var)
                        hessian <- hessian + (-log_beta + prior_mu + 1) / (beta[j]^2 * prior_var)
                        delta_reg <- -gradient / hessian
                        delta_prior <- exp(prior_mu) - beta[j]

                        delta_min <- min(delta_unreg, delta_prior)
                        delta_max <- max(delta_unreg, delta_prior)

                        if (delta_reg < delta_min || delta_reg > delta_max) {
                            # Bounded optimization
                            lower <- max(-beta[j] + eps, delta_min)
                            upper <- max(-beta[j] + eps, delta_max)

                            obj_fn <- function(x) {
                                new_beta <- beta[j] + x
                                reg <- (log(new_beta) - prior_mu)^2 / (2 * prior_var)
                                new_exp <- exp_counts + probs * x
                                nll <- sum(new_exp - obs * log(new_exp + eps))
                                reg + nll
                            }

                            delta <- stats::optimize(obj_fn, c(lower, upper))$minimum
                        } else {
                            delta <- delta_reg
                        }
                    } else {
                        delta <- delta_unreg
                    }
                }

                # Apply update with bounds
                if (is.na(delta) || is.infinite(delta)) delta <- 0
                delta <- max(-beta[j] + 1e-10, delta)

                beta[j] <- beta[j] + delta

                # Update expected counts for the short-read portion only
                y[ec_idx] <- y[ec_idx] + weighted_sr_probs * delta
            }
            }
        }

        # M-step: Update global parameters
        positive_beta <- beta[beta > 0]
        if (length(positive_beta) > 0) {
            log_beta <- log(positive_beta)

            if (!use_prior || iter < prior_start) {
                # Use global parameters when no prior or before prior_start
                prior_mean <- mean(log_beta)
                prior_var <- mean((log_beta - prior_mean)^2)
                # Ensure prior_var doesn't become 0 (would cause log(0) = -Inf in LL)
                prior_var <- max(prior_var, 1e-6)
            }
        }

        # Update long-read model
        if (has_lr) {
            lr_fit <- fit_long_read_model(
                lr_counts = lr_counts,
                beta = beta,
                covariates = if (has_sr) index$covariates else NULL
            )
            lr_probs <- lr_fit$probs
            lr_model <- lr_fit$model
        }

        # Calculate log-likelihood (uses prior_var from previous iteration's GPBoost update,
        # matching mpaqt-dev ordering where GPBoost runs after LL computation)
        y[y < 0] <- 0
        ll <- compute_log_likelihood(
            sr_counts = sr_counts,
            y = y,
            beta = beta,
            lr_counts = lr_counts,
            lr_probs = lr_probs,
            lr_model = lr_model,
            prior_var = prior_var,
            has_lr = has_lr
        )

        dll <- ll - prev_ll

        if (verbose) {
            cat(sprintf(" LL: %.4f | dLL: %.2e | sigma2: %.4f |", ll, dll, prior_var))
        }

        # Check convergence
        if (iter == 2) ref_dll <- dll

        if (!is.na(dll) && iter >= convergence_start) {
            if (dll > 0 && dll < tolerance) {
                converged <- TRUE
                if (verbose) cat("\nConverged at iteration", iter, "\n")
            }
        }

        prev_ll <- ll

        # Prior model integration — runs after LL/convergence check, prepares
        # prior_var and prior_predictions for the next iteration's E-step.
        # This matches mpaqt-dev (post_quant.R) where GPBoost updates after LL.
        if (!converged && use_prior && iter >= prior_start && !is.null(covariate_matrix) &&
            (iter - prior_start) %% .prior_every == 0L) {
            prior_update <- update_prior_predictions(
                transcript_abundances = beta,
                covariate_matrix = covariate_matrix,
                index = index,
                method = "gpboost",
                verbose = FALSE
            )
            prior_predictions <- prior_update$predictions
            prior_var <- prior_update$variance
            .prior_refits <- .prior_refits + 1L
        }

        if (!is.null(checkpoint)) {
            checkpoint$save("postquant", list(
                stage = "postquant",
                beta = beta, y = y, prior_mean = prior_mean, prior_var = prior_var,
                prior_predictions = prior_predictions, prev_ll = prev_ll, ll = ll,
                converged = converged, prior_refits = .prior_refits, iter = iter))
        }
        if (converged) break
    }

    if (!converged && verbose) {
        cat("\nDid not converge within", max_iter, "iterations\n")
    }

    # diagnostics only. Gated on .prior_every != 1 so the default run's
    # stdout is character-for-character what stock produces.
    if (use_prior && .prior_every != 1L && verbose) {
        cat(sprintf("GPBoost prior refits: %d (every iteration: %d)\n",
                    .prior_refits,
                    if (use_prior && !is.null(covariate_matrix)) max(0L, iter - prior_start + 1L) else 0L))
    }

    # Calculate TPM
    tpm <- beta * 1e6 / sum(beta)

    list(
        abundances = beta,
        tpm = tpm,
        log_likelihood = ll,
        converged = converged,
        iterations = iter,
        fitted_values = y,
        prior_variance = prior_var,
        prior_refits = .prior_refits,
        prior_every = .prior_every,
        # Report the actual E-step backend and weighting.
        estep_compiled = !is.null(.mpaqt_flat),
        estep_weighted = use_weights,
        lr_coverage_probs = if (has_lr) lr_probs else NULL,
        lr_model = lr_model,
        prior_predictions = if (use_prior) prior_predictions else NULL
    )
}

#' Compute log-likelihood
#'
#' @param sr_counts Short-read EC counts
#' @param y Expected EC counts
#' @param beta Transcript abundances
#' @param lr_counts Long-read counts
#' @param lr_probs Long-read coverage probabilities
#' @param lr_model Long-read GLM model
#' @param prior_var Prior variance
#' @param has_lr Whether long-reads are available
#'
#' @return Log-likelihood value
#' @keywords internal
compute_log_likelihood <- function(
    sr_counts,
    y,
    beta,
    lr_counts,
    lr_probs,
    lr_model,
    prior_var,
    has_lr
) {
    eps <- 1e-30

    # Short-read likelihood: sum(n * log(y) - y)
    ll <- sum(sr_counts * log(y + eps) - y)

    # Regularization: -(K/2) * log(sigma^2)
    n_positive <- sum(beta > 0)
    if (n_positive > 0) {
        ll <- ll - length(beta) / 2 * log(prior_var)
    }

    # Long-read likelihood
    if (has_lr) {
        lr_ll <- sum(lr_counts * log(beta * lr_probs + eps) - beta * lr_probs)
        # Check for numerical issues
        if (!is.finite(lr_ll)) lr_ll <- 0
        ll <- ll + lr_ll
        if (!is.null(lr_model)) {
            model_ll <- as.numeric(stats::logLik(lr_model))
            # Check for numerical issues in model log-likelihood
            if (is.finite(model_ll)) {
                ll <- ll + model_ll
            }
        }
    }

    ll
}

#' Fit long-read coverage model
#'
#' Fit Poisson GLM to estimate coverage probabilities from long-read counts.
#'
#' @param lr_counts Long-read transcript counts
#' @param beta Current transcript abundances
#' @param covariates Covariate matrix
#'
#' @return List with model and coverage probabilities
#' @keywords internal
fit_long_read_model <- function(lr_counts, beta, covariates) {
    
    if (is.null(covariates)) {
        covariates <- matrix(1, nrow = length(lr_counts), ncol = 1)
    }

    # Ensure beta has a minimum value to avoid log(0) = -Inf in offset
    beta_safe <- pmax(beta, 1e-10)

    # Fit Poisson GLM: lr_counts ~ covariates with offset log(beta)
    model <- stats::glm(
        lr_counts ~ covariates + 0,
        offset = log(beta_safe),
        family = stats::poisson()
    )

    # P2 = exp(C * theta)
    probs <- exp(covariates %*% matrix(stats::coefficients(model), ncol = 1))
    probs[!is.finite(probs)] <- 0

    list(probs = as.numeric(probs), model = model)
}
