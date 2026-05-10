`%||%` <- function(x, y) {
  if (is.null(x)) {
    y
  } else {
    x
  }
}

safe_log <- function(x) {
  ifelse(x > 0, log(x), -Inf)
}

inv_logit <- function(x) {
  1 / (1 + exp(-x))
}

row_softmax <- function(mat) {
  out <- mat
  for (ii in seq_len(nrow(mat))) {
    centered <- mat[ii, ] - max(mat[ii, ])
    expo <- exp(centered)
    out[ii, ] <- expo / sum(expo)
  }
  out
}

logits_to_prob_matrix <- function(logits, n_states, n_categories) {
  eta <- matrix(logits, nrow = n_states, byrow = TRUE)
  row_softmax(cbind(eta, 0))
}

normalize_vector <- function(x) {
  x / sum(x)
}

state_order_key <- function(emissions, category_step_bin) {
  as.numeric(emissions %*% category_step_bin)
}

reorder_emission_rows <- function(emissions, order_idx) {
  emissions[order_idx, , drop = FALSE]
}

shifted_dwell_probabilities <- function(spec, r) {
  x <- r - 1
  if (identical(spec$family, "shifted_nbinom")) {
    dnbinom(x, size = spec$size, mu = spec$mu)
  } else if (identical(spec$family, "shifted_geometric")) {
    dgeom(x, prob = spec$prob)
  } else {
    stop("Unsupported dwell family: ", spec$family)
  }
}

shifted_dwell_mean <- function(spec) {
  if (identical(spec$family, "shifted_nbinom")) {
    1 + spec$mu
  } else if (identical(spec$family, "shifted_geometric")) {
    1 / spec$prob
  } else {
    stop("Unsupported dwell family: ", spec$family)
  }
}

shifted_dwell_tail <- function(spec, r_max) {
  support_prob <- sum(shifted_dwell_probabilities(spec, seq_len(r_max)))
  max(0, 1 - support_prob)
}

approximate_shifted_pmf <- function(spec, r_max, method = c("glued", "normalized")) {
  method <- match.arg(method)
  pmf <- shifted_dwell_probabilities(spec, seq_len(r_max))
  tail_mass <- max(0, 1 - sum(pmf))

  if (identical(method, "glued")) {
    pmf[r_max] <- pmf[r_max] + tail_mass
  } else {
    support_mass <- sum(pmf)
    if (support_mass <= 0) {
      stop("Normalized truncation requires positive mass on retained support")
    }
    pmf <- pmf / support_mass
  }

  pmf / sum(pmf)
}

pmf_to_hazard <- function(pmf) {
  survival <- rev(cumsum(rev(pmf)))
  hazard <- rep(1, length(pmf))
  positive_survival <- survival > 0
  hazard[positive_survival] <- pmf[positive_survival] / survival[positive_survival]
  hazard[!is.finite(hazard)] <- 1
  hazard <- pmin(pmax(hazard, 0), 1)
  hazard[length(hazard)] <- 1
  list(pmf = pmf, survival = survival, hazard = hazard)
}

build_augmented_model <- function(mu,
                                  q_mat,
                                  emissions,
                                  dwell_specs,
                                  r_max,
                                  method = c("glued", "normalized"),
                                  exact = FALSE) {
  method <- match.arg(method)
  k <- length(mu)
  r_vec <- rep.int(as.integer(r_max), k)

  pmf_data <- lapply(seq_len(k), function(i) {
    pmf_to_hazard(approximate_shifted_pmf(
      spec = dwell_specs[[i]],
      r_max = r_vec[i],
      method = method
    ))
  })

  delta <- if (exact) {
    rep(NA_real_, k)
  } else {
    vapply(seq_len(k), function(i) shifted_dwell_tail(dwell_specs[[i]], r_vec[i]), numeric(1))
  }

  list(
    kind = "augmented_hmm",
    k = k,
    mu = mu,
    q = q_mat,
    emissions = emissions,
    dwell_specs = dwell_specs,
    r = r_vec,
    pmf = lapply(pmf_data, `[[`, "pmf"),
    survival = lapply(pmf_data, `[[`, "survival"),
    hazard = lapply(pmf_data, `[[`, "hazard"),
    delta = delta,
    state_size = sum(r_vec)
  )
}

emission_probability_aug <- function(emissions, y_value) {
  emissions[, y_value]
}

forward_pass_aug <- function(model, y) {
  t_len <- length(y)
  k <- model$k
  r_max <- max(model$r)
  alpha <- array(0, dim = c(t_len, k, r_max))
  scale <- numeric(t_len)

  emit <- emission_probability_aug(model$emissions, y[1])
  alpha[1, seq_len(k), 1] <- model$mu * emit
  scale[1] <- sum(alpha[1, , ])
  if (!is.finite(scale[1]) || scale[1] <= 0) {
    stop("Initial observation has zero probability under the augmented model")
  }
  alpha[1, , ] <- alpha[1, , ] / scale[1]

  if (t_len == 1L) {
    return(list(alpha = alpha, scale = scale, loglik = log(scale[1])))
  }

  for (tt in seq_len(t_len - 1L)) {
    next_alpha <- matrix(0, nrow = k, ncol = r_max)
    exit_mass <- numeric(k)

    for (i in seq_len(k)) {
      r_i <- model$r[i]
      hazard_i <- model$hazard[[i]]
      alpha_i <- alpha[tt, i, seq_len(r_i)]
      exit_mass[i] <- sum(alpha_i * hazard_i)

      if (r_i > 1L) {
        next_alpha[i, 2:r_i] <- alpha_i[seq_len(r_i - 1L)] *
          (1 - hazard_i[seq_len(r_i - 1L)])
      }
    }

    entry_mass <- as.numeric(exit_mass %*% model$q)
    emit_next <- emission_probability_aug(model$emissions, y[tt + 1L])

    for (i in seq_len(k)) {
      next_alpha[i, 1] <- entry_mass[i]
      next_alpha[i, seq_len(model$r[i])] <-
        next_alpha[i, seq_len(model$r[i])] * emit_next[i]
    }

    scale[tt + 1L] <- sum(next_alpha)
    if (!is.finite(scale[tt + 1L]) || scale[tt + 1L] <= 0) {
      stop("Observation sequence has zero probability under the augmented model")
    }
    alpha[tt + 1L, , ] <- next_alpha / scale[tt + 1L]
  }

  list(alpha = alpha, scale = scale, loglik = sum(log(scale)))
}

backward_pass_aug <- function(model, y, scale) {
  t_len <- length(y)
  k <- model$k
  r_max <- max(model$r)
  beta <- array(0, dim = c(t_len, k, r_max))
  beta[t_len, , ] <- 1

  if (t_len == 1L) {
    return(beta)
  }

  for (tt in seq(from = t_len - 1L, to = 1L, by = -1L)) {
    emit_next <- emission_probability_aug(model$emissions, y[tt + 1L])
    restart_value <- emit_next * beta[tt + 1L, , 1]

    for (i in seq_len(k)) {
      r_i <- model$r[i]
      hazard_i <- model$hazard[[i]]
      jump_term <- sum(model$q[i, ] * restart_value)

      if (r_i > 1L) {
        beta[tt, i, seq_len(r_i - 1L)] <-
          (
            (1 - hazard_i[seq_len(r_i - 1L)]) *
              emit_next[i] *
              beta[tt + 1L, i, 2:r_i]
          ) +
          (hazard_i[seq_len(r_i - 1L)] * jump_term)
      }

      beta[tt, i, r_i] <- jump_term
      beta[tt, i, seq_len(r_i)] <- beta[tt, i, seq_len(r_i)] / scale[tt + 1L]
    }
  }

  beta
}

infer_augmented_model <- function(model, y) {
  fwd <- forward_pass_aug(model, y)
  beta <- backward_pass_aug(model, y, fwd$scale)
  t_len <- length(y)
  k <- model$k
  r_max <- max(model$r)
  smooth <- array(0, dim = c(t_len, k, r_max))
  filter_macro <- matrix(0, nrow = t_len, ncol = k)
  smooth_macro <- matrix(0, nrow = t_len, ncol = k)

  for (tt in seq_len(t_len)) {
    for (i in seq_len(k)) {
      r_i <- model$r[i]
      filter_macro[tt, i] <- sum(fwd$alpha[tt, i, seq_len(r_i)])
      smooth[tt, i, seq_len(r_i)] <-
        fwd$alpha[tt, i, seq_len(r_i)] * beta[tt, i, seq_len(r_i)]
    }
    smooth[tt, , ] <- smooth[tt, , ] / sum(smooth[tt, , ])

    for (i in seq_len(k)) {
      smooth_macro[tt, i] <- sum(smooth[tt, i, seq_len(model$r[i])])
    }
  }

  list(
    loglik = fwd$loglik,
    alpha = fwd$alpha,
    beta = beta,
    smooth = smooth,
    filter_macro = filter_macro,
    smooth_macro = smooth_macro
  )
}

viterbi_augmented_model <- function(model, y) {
  t_len <- length(y)
  k <- model$k
  r_max <- max(model$r)
  score <- array(-Inf, dim = c(t_len, k, r_max))
  back_i <- array(0L, dim = c(t_len, k, r_max))
  back_r <- array(0L, dim = c(t_len, k, r_max))

  emit_1 <- safe_log(emission_probability_aug(model$emissions, y[1]))
  score[1, seq_len(k), 1] <- safe_log(model$mu) + emit_1

  if (t_len >= 2L) {
    for (tt in seq_len(t_len - 1L)) {
      emit_next <- safe_log(emission_probability_aug(model$emissions, y[tt + 1L]))

      for (i in seq_len(k)) {
        r_i <- model$r[i]
        hazard_i <- model$hazard[[i]]

        if (r_i > 1L) {
          for (rr in seq_len(r_i - 1L)) {
            candidate <- score[tt, i, rr] + safe_log(1 - hazard_i[rr])
            if (candidate > score[tt + 1L, i, rr + 1L]) {
              score[tt + 1L, i, rr + 1L] <- candidate + emit_next[i]
              back_i[tt + 1L, i, rr + 1L] <- i
              back_r[tt + 1L, i, rr + 1L] <- rr
            }
          }
        }
      }

      for (jj in seq_len(k)) {
        best_score <- -Inf
        best_i <- 0L
        best_r <- 0L

        for (ii in seq_len(k)) {
          if (model$q[ii, jj] <= 0) {
            next
          }

          r_i <- model$r[ii]
          hazard_i <- model$hazard[[ii]]
          for (rr in seq_len(r_i)) {
            candidate <- score[tt, ii, rr] +
              safe_log(hazard_i[rr]) +
              safe_log(model$q[ii, jj])
            if (candidate > best_score) {
              best_score <- candidate
              best_i <- ii
              best_r <- rr
            }
          }
        }

        if (is.finite(best_score)) {
          score[tt + 1L, jj, 1] <- best_score + emit_next[jj]
          back_i[tt + 1L, jj, 1] <- best_i
          back_r[tt + 1L, jj, 1] <- best_r
        }
      }
    }
  }

  final_idx <- which(score[t_len, , ] == max(score[t_len, , ]), arr.ind = TRUE)[1, ]
  states_i <- integer(t_len)
  states_r <- integer(t_len)
  states_i[t_len] <- final_idx[1]
  states_r[t_len] <- final_idx[2]

  if (t_len >= 2L) {
    for (tt in seq(from = t_len, to = 2L, by = -1L)) {
      states_i[tt - 1L] <- back_i[tt, states_i[tt], states_r[tt]]
      states_r[tt - 1L] <- back_r[tt, states_i[tt], states_r[tt]]
    }
  }

  list(macro = states_i, phase = states_r, logscore = max(score[t_len, , ]))
}

build_hmm_model <- function(mu, transition, emissions) {
  list(
    kind = "hmm",
    k = length(mu),
    mu = mu,
    transition = transition,
    emissions = emissions
  )
}

emission_probability_hmm <- function(emissions, y_value) {
  emissions[, y_value]
}

forward_pass_hmm <- function(model, y) {
  t_len <- length(y)
  k <- model$k
  alpha <- matrix(0, nrow = t_len, ncol = k)
  scale <- numeric(t_len)

  alpha[1, ] <- model$mu * emission_probability_hmm(model$emissions, y[1])
  scale[1] <- sum(alpha[1, ])
  if (!is.finite(scale[1]) || scale[1] <= 0) {
    stop("Initial observation has zero probability under the HMM")
  }
  alpha[1, ] <- alpha[1, ] / scale[1]

  if (t_len >= 2L) {
    for (tt in 2:t_len) {
      alpha[tt, ] <- as.numeric(alpha[tt - 1L, ] %*% model$transition) *
        emission_probability_hmm(model$emissions, y[tt])
      scale[tt] <- sum(alpha[tt, ])
      if (!is.finite(scale[tt]) || scale[tt] <= 0) {
        stop("Observation sequence has zero probability under the HMM")
      }
      alpha[tt, ] <- alpha[tt, ] / scale[tt]
    }
  }

  list(alpha = alpha, scale = scale, loglik = sum(log(scale)))
}

backward_pass_hmm <- function(model, y, scale) {
  t_len <- length(y)
  k <- model$k
  beta <- matrix(0, nrow = t_len, ncol = k)
  beta[t_len, ] <- 1

  if (t_len >= 2L) {
    for (tt in seq(from = t_len - 1L, to = 1L, by = -1L)) {
      emit_next <- emission_probability_hmm(model$emissions, y[tt + 1L])
      beta[tt, ] <- (model$transition %*% (emit_next * beta[tt + 1L, ])) / scale[tt + 1L]
    }
  }

  beta
}

infer_hmm_model <- function(model, y) {
  fwd <- forward_pass_hmm(model, y)
  beta <- backward_pass_hmm(model, y, fwd$scale)
  smooth <- fwd$alpha * beta
  smooth <- smooth / rowSums(smooth)

  list(
    loglik = fwd$loglik,
    alpha = fwd$alpha,
    beta = beta,
    filter_macro = fwd$alpha,
    smooth_macro = smooth
  )
}

viterbi_hmm_model <- function(model, y) {
  t_len <- length(y)
  k <- model$k
  score <- matrix(-Inf, nrow = t_len, ncol = k)
  back <- matrix(0L, nrow = t_len, ncol = k)

  score[1, ] <- safe_log(model$mu) + safe_log(emission_probability_hmm(model$emissions, y[1]))

  if (t_len >= 2L) {
    for (tt in 2:t_len) {
      emit_tt <- safe_log(emission_probability_hmm(model$emissions, y[tt]))
      for (jj in seq_len(k)) {
        candidate <- score[tt - 1L, ] + safe_log(model$transition[, jj])
        best_prev <- which.max(candidate)
        score[tt, jj] <- candidate[best_prev] + emit_tt[jj]
        back[tt, jj] <- best_prev
      }
    }
  }

  path <- integer(t_len)
  path[t_len] <- which.max(score[t_len, ])
  if (t_len >= 2L) {
    for (tt in seq(from = t_len, to = 2L, by = -1L)) {
      path[tt - 1L] <- back[tt, path[tt]]
    }
  }

  list(macro = path, logscore = max(score[t_len, ]))
}

unpack_hmm_parameters <- function(par, n_categories) {
  emission_size <- 2L * (n_categories - 1L)
  if (length(par) != 3L + emission_size) {
    stop("Unexpected HMM parameter length")
  }

  mu1 <- inv_logit(par[1])
  a11 <- inv_logit(par[2])
  a22 <- inv_logit(par[3])
  emissions <- logits_to_prob_matrix(
    logits = par[4:length(par)],
    n_states = 2L,
    n_categories = n_categories
  )

  list(
    mu = c(mu1, 1 - mu1),
    transition = matrix(
      c(a11, 1 - a11, 1 - a22, a22),
      nrow = 2L,
      byrow = TRUE
    ),
    emissions = emissions
  )
}

unpack_hsmm_parameters <- function(par, n_categories) {
  emission_size <- 2L * (n_categories - 1L)
  if (length(par) != 5L + emission_size) {
    stop("Unexpected HSMM parameter length")
  }

  mu1 <- inv_logit(par[1])
  dwell_specs <- list(
    list(
      family = "shifted_nbinom",
      mu = exp(par[2]),
      size = exp(par[3])
    ),
    list(
      family = "shifted_nbinom",
      mu = exp(par[4]),
      size = exp(par[5])
    )
  )
  emissions <- logits_to_prob_matrix(
    logits = par[6:length(par)],
    n_states = 2L,
    n_categories = n_categories
  )

  list(
    mu = c(mu1, 1 - mu1),
    q = matrix(c(0, 1, 1, 0), nrow = 2L, byrow = TRUE),
    dwell_specs = dwell_specs,
    emissions = emissions
  )
}

negative_loglik_hmm <- function(par, y, n_categories) {
  model_par <- unpack_hmm_parameters(par, n_categories = n_categories)
  model <- build_hmm_model(
    mu = model_par$mu,
    transition = model_par$transition,
    emissions = model_par$emissions
  )
  value <- tryCatch(-forward_pass_hmm(model, y)$loglik, error = function(e) Inf)
  if (is.finite(value)) value else 1e12
}

negative_loglik_hsmm <- function(par, y, n_categories, r_max, exact = FALSE) {
  model_par <- unpack_hsmm_parameters(par, n_categories = n_categories)
  model <- build_augmented_model(
    mu = model_par$mu,
    q_mat = model_par$q,
    emissions = model_par$emissions,
    dwell_specs = model_par$dwell_specs,
    r_max = r_max,
    method = "glued",
    exact = exact
  )
  value <- tryCatch(-forward_pass_aug(model, y)$loglik, error = function(e) Inf)
  if (is.finite(value)) value else 1e12
}

fit_optim_model <- function(par_starts, objective, method = "BFGS", control = list()) {
  best <- NULL
  for (start in par_starts) {
    fit <- tryCatch(
      optim(par = start, fn = objective, method = method, control = control),
      error = function(e) NULL
    )
    if (is.null(fit)) {
      next
    }
    if (is.null(best) || fit$value < best$value) {
      best <- fit
    }
  }
  if (is.null(best)) {
    stop("All optimization attempts failed")
  }
  best
}

state_posterior_difference <- function(reference_probs, comparison_probs) {
  0.5 * rowSums(abs(reference_probs - comparison_probs))
}

expected_dwell_under_model <- function(model, state) {
  support <- seq_len(model$r[state])
  sum(support * model$pmf[[state]])
}

expected_segment_starts_by_state <- function(model, horizon) {
  if (horizon < 1L) {
    return(numeric(model$k))
  }

  state_mass <- array(0, dim = c(model$k, max(model$r)))
  state_mass[seq_len(model$k), 1L] <- model$mu
  expected_starts <- numeric(model$k)

  for (tt in seq_len(horizon)) {
    expected_starts <- expected_starts + state_mass[seq_len(model$k), 1L]

    if (tt == horizon) {
      break
    }

    next_mass <- matrix(0, nrow = model$k, ncol = max(model$r))
    exit_mass <- numeric(model$k)

    for (ii in seq_len(model$k)) {
      r_i <- model$r[ii]
      hazard_i <- model$hazard[[ii]]
      mass_i <- state_mass[ii, seq_len(r_i)]
      exit_mass[ii] <- sum(mass_i * hazard_i)

      if (r_i > 1L) {
        next_mass[ii, 2:r_i] <- mass_i[seq_len(r_i - 1L)] *
          (1 - hazard_i[seq_len(r_i - 1L)])
      }
    }

    entry_mass <- as.numeric(exit_mass %*% model$q)
    next_mass[seq_len(model$k), 1L] <- entry_mass
    state_mass <- next_mass
  }

  expected_starts
}

segment_count_bound_from_delta <- function(model, delta, horizon) {
  sum(delta * expected_segment_starts_by_state(model, horizon))
}

segment_count_bound_value <- function(model, horizon) {
  segment_count_bound_from_delta(model, model$delta, horizon)
}

embedded_chain_bound_value <- function(mu, q_mat, delta, horizon) {
  state <- mu
  total <- 0

  for (tt in seq_len(horizon)) {
    total <- total + sum(state * delta)
    state <- as.numeric(state %*% q_mat)
  }

  total
}

sharp_bound_value <- function(mu, q_mat, delta, horizon) {
  embedded_chain_bound_value(mu = mu, q_mat = q_mat, delta = delta, horizon = horizon)
}

union_bound_value <- function(mu, q_mat, delta, horizon) {
  embedded_chain_bound_value(mu = mu, q_mat = q_mat, delta = delta, horizon = horizon)
}
