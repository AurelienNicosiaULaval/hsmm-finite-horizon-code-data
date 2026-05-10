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

normalize_vector <- function(x) {
  x / sum(x)
}

wrap_angle <- function(x) {
  atan2(sin(x), cos(x))
}

von_mises_log_density <- function(x, mu, kappa) {
  scaled_bessel <- besselI(kappa, nu = 0, expon.scaled = TRUE)
  kappa * (cos(wrap_angle(x - mu)) - 1) - log(2 * pi) - log(scaled_bessel)
}

gamma_mean_shape_density <- function(x, mean, shape, log = FALSE) {
  scale <- mean / shape
  stats::dgamma(x, shape = shape, scale = scale, log = log)
}

approximate_shifted_pmf <- function(spec, r_max, method = c("glued", "normalized")) {
  method <- match.arg(method)
  x <- r_max - 1

  if (identical(spec$family, "shifted_nbinom")) {
    pmf <- stats::dnbinom(x = seq_len(r_max) - 1L, size = spec$size, mu = spec$mu)
  } else if (identical(spec$family, "shifted_poisson")) {
    pmf <- stats::dpois(x = seq_len(r_max) - 1L, lambda = spec$lambda)
  } else if (identical(spec$family, "shifted_geometric")) {
    pmf <- stats::dgeom(x = seq_len(r_max) - 1L, prob = spec$prob)
  } else {
    stop("Unsupported dwell family: ", spec$family)
  }

  tail_mass <- max(0, 1 - sum(pmf))
  if (identical(method, "glued")) {
    pmf[r_max] <- pmf[r_max] + tail_mass
  } else {
    support_mass <- sum(pmf)
    if (support_mass <= 0) {
      stop("Normalized truncation requires positive support mass")
    }
    pmf <- pmf / support_mass
  }

  pmf / sum(pmf)
}

shifted_dwell_probabilities <- function(spec, r) {
  x <- r - 1L
  if (identical(spec$family, "shifted_nbinom")) {
    stats::dnbinom(x, size = spec$size, mu = spec$mu)
  } else if (identical(spec$family, "shifted_poisson")) {
    stats::dpois(x, lambda = spec$lambda)
  } else if (identical(spec$family, "shifted_geometric")) {
    stats::dgeom(x, prob = spec$prob)
  } else {
    stop("Unsupported dwell family: ", spec$family)
  }
}

shifted_dwell_tail <- function(spec, r_max) {
  support_prob <- sum(shifted_dwell_probabilities(spec, seq_len(r_max)))
  max(0, 1 - support_prob)
}

shifted_dwell_mean <- function(spec) {
  if (identical(spec$family, "shifted_nbinom")) {
    1 + spec$mu
  } else if (identical(spec$family, "shifted_poisson")) {
    1 + spec$lambda
  } else if (identical(spec$family, "shifted_geometric")) {
    1 / spec$prob
  } else {
    stop("Unsupported dwell family: ", spec$family)
  }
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

continuous_emission_matrix <- function(emission_par, obs_df) {
  n_obs <- nrow(obs_df)
  n_states <- length(emission_par$step_mean)
  out <- matrix(0, nrow = n_obs, ncol = n_states)

  for (ii in seq_len(n_states)) {
    log_step <- gamma_mean_shape_density(
      x = obs_df$step_km_adj,
      mean = emission_par$step_mean[ii],
      shape = emission_par$step_shape[ii],
      log = TRUE
    )
    log_turn <- von_mises_log_density(
      x = obs_df$turning_angle,
      mu = emission_par$angle_mean[ii],
      kappa = emission_par$angle_kappa[ii]
    )
    out[, ii] <- exp(log_step + log_turn)
  }

  pmax(out, 1e-300)
}

build_continuous_augmented_model <- function(mu,
                                             q_mat,
                                             dwell_specs,
                                             emission_par,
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
    kind = "continuous_augmented_hmm",
    k = k,
    mu = mu,
    q = q_mat,
    dwell_specs = dwell_specs,
    emission_par = emission_par,
    r = r_vec,
    pmf = lapply(pmf_data, `[[`, "pmf"),
    survival = lapply(pmf_data, `[[`, "survival"),
    hazard = lapply(pmf_data, `[[`, "hazard"),
    delta = delta,
    state_size = sum(r_vec)
  )
}

build_continuous_hmm_model <- function(mu, transition, emission_par) {
  list(
    kind = "continuous_hmm",
    k = length(mu),
    mu = mu,
    transition = transition,
    emission_par = emission_par
  )
}

forward_pass_continuous_aug <- function(model, obs_df) {
  emission_mat <- continuous_emission_matrix(model$emission_par, obs_df)
  t_len <- nrow(emission_mat)
  k <- model$k
  r_max <- max(model$r)
  alpha <- array(0, dim = c(t_len, k, r_max))
  scale <- numeric(t_len)

  alpha[1, seq_len(k), 1] <- model$mu * emission_mat[1, ]
  scale[1] <- sum(alpha[1, , ])
  if (!is.finite(scale[1]) || scale[1] <= 0) {
    stop("Initial observation has zero density under the augmented model")
  }
  alpha[1, , ] <- alpha[1, , ] / scale[1]

  if (t_len == 1L) {
    return(list(alpha = alpha, scale = scale, loglik = log(scale[1]), emission_mat = emission_mat))
  }

  for (tt in seq_len(t_len - 1L)) {
    next_alpha <- matrix(0, nrow = k, ncol = r_max)
    exit_mass <- numeric(k)

    for (ii in seq_len(k)) {
      r_i <- model$r[ii]
      hazard_i <- model$hazard[[ii]]
      alpha_i <- alpha[tt, ii, seq_len(r_i)]
      exit_mass[ii] <- sum(alpha_i * hazard_i)

      if (r_i > 1L) {
        next_alpha[ii, 2:r_i] <- alpha_i[seq_len(r_i - 1L)] *
          (1 - hazard_i[seq_len(r_i - 1L)])
      }
    }

    entry_mass <- as.numeric(exit_mass %*% model$q)
    for (ii in seq_len(k)) {
      next_alpha[ii, 1] <- entry_mass[ii]
      next_alpha[ii, seq_len(model$r[ii])] <-
        next_alpha[ii, seq_len(model$r[ii])] * emission_mat[tt + 1L, ii]
    }

    scale[tt + 1L] <- sum(next_alpha)
    if (!is.finite(scale[tt + 1L]) || scale[tt + 1L] <= 0) {
      stop("Observation sequence has zero density under the augmented model")
    }
    alpha[tt + 1L, , ] <- next_alpha / scale[tt + 1L]
  }

  list(alpha = alpha, scale = scale, loglik = sum(log(scale)), emission_mat = emission_mat)
}

backward_pass_continuous_aug <- function(model, emission_mat, scale) {
  t_len <- nrow(emission_mat)
  k <- model$k
  r_max <- max(model$r)
  beta <- array(0, dim = c(t_len, k, r_max))
  beta[t_len, , ] <- 1

  if (t_len == 1L) {
    return(beta)
  }

  for (tt in seq(from = t_len - 1L, to = 1L, by = -1L)) {
    restart_value <- emission_mat[tt + 1L, ] * beta[tt + 1L, , 1]

    for (ii in seq_len(k)) {
      r_i <- model$r[ii]
      hazard_i <- model$hazard[[ii]]
      jump_term <- sum(model$q[ii, ] * restart_value)

      if (r_i > 1L) {
        beta[tt, ii, seq_len(r_i - 1L)] <-
          ((1 - hazard_i[seq_len(r_i - 1L)]) *
             emission_mat[tt + 1L, ii] *
             beta[tt + 1L, ii, 2:r_i]) +
          (hazard_i[seq_len(r_i - 1L)] * jump_term)
      }

      beta[tt, ii, r_i] <- jump_term
      beta[tt, ii, seq_len(r_i)] <- beta[tt, ii, seq_len(r_i)] / scale[tt + 1L]
    }
  }

  beta
}

infer_continuous_augmented_model <- function(model, obs_df) {
  fwd <- forward_pass_continuous_aug(model, obs_df)
  beta <- backward_pass_continuous_aug(model, emission_mat = fwd$emission_mat, scale = fwd$scale)
  t_len <- nrow(fwd$emission_mat)
  k <- model$k
  r_max <- max(model$r)
  smooth <- array(0, dim = c(t_len, k, r_max))
  filter_macro <- matrix(0, nrow = t_len, ncol = k)
  smooth_macro <- matrix(0, nrow = t_len, ncol = k)

  for (tt in seq_len(t_len)) {
    for (ii in seq_len(k)) {
      r_i <- model$r[ii]
      filter_macro[tt, ii] <- sum(fwd$alpha[tt, ii, seq_len(r_i)])
      smooth[tt, ii, seq_len(r_i)] <-
        fwd$alpha[tt, ii, seq_len(r_i)] * beta[tt, ii, seq_len(r_i)]
    }
    smooth[tt, , ] <- smooth[tt, , ] / sum(smooth[tt, , ])
    for (ii in seq_len(k)) {
      smooth_macro[tt, ii] <- sum(smooth[tt, ii, seq_len(model$r[ii])])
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

viterbi_continuous_augmented_model <- function(model, obs_df) {
  emission_mat <- continuous_emission_matrix(model$emission_par, obs_df)
  t_len <- nrow(emission_mat)
  k <- model$k
  r_max <- max(model$r)
  score <- array(-Inf, dim = c(t_len, k, r_max))
  back_i <- array(0L, dim = c(t_len, k, r_max))
  back_r <- array(0L, dim = c(t_len, k, r_max))

  score[1, seq_len(k), 1] <- safe_log(model$mu) + safe_log(emission_mat[1, ])

  if (t_len >= 2L) {
    for (tt in seq_len(t_len - 1L)) {
      emit_next <- safe_log(emission_mat[tt + 1L, ])

      for (ii in seq_len(k)) {
        r_i <- model$r[ii]
        hazard_i <- model$hazard[[ii]]
        if (r_i > 1L) {
          for (rr in seq_len(r_i - 1L)) {
            candidate <- score[tt, ii, rr] + safe_log(1 - hazard_i[rr])
            if (candidate > score[tt + 1L, ii, rr + 1L]) {
              score[tt + 1L, ii, rr + 1L] <- candidate + emit_next[ii]
              back_i[tt + 1L, ii, rr + 1L] <- ii
              back_r[tt + 1L, ii, rr + 1L] <- rr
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

forward_pass_continuous_hmm <- function(model, obs_df) {
  emission_mat <- continuous_emission_matrix(model$emission_par, obs_df)
  t_len <- nrow(emission_mat)
  k <- model$k
  alpha <- matrix(0, nrow = t_len, ncol = k)
  scale <- numeric(t_len)

  alpha[1, ] <- model$mu * emission_mat[1, ]
  scale[1] <- sum(alpha[1, ])
  if (!is.finite(scale[1]) || scale[1] <= 0) {
    stop("Initial observation has zero density under the HMM")
  }
  alpha[1, ] <- alpha[1, ] / scale[1]

  if (t_len >= 2L) {
    for (tt in 2:t_len) {
      alpha[tt, ] <- as.numeric(alpha[tt - 1L, ] %*% model$transition) * emission_mat[tt, ]
      scale[tt] <- sum(alpha[tt, ])
      if (!is.finite(scale[tt]) || scale[tt] <= 0) {
        stop("Observation sequence has zero density under the HMM")
      }
      alpha[tt, ] <- alpha[tt, ] / scale[tt]
    }
  }

  list(alpha = alpha, scale = scale, loglik = sum(log(scale)), emission_mat = emission_mat)
}

backward_pass_continuous_hmm <- function(model, emission_mat, scale) {
  t_len <- nrow(emission_mat)
  k <- model$k
  beta <- matrix(0, nrow = t_len, ncol = k)
  beta[t_len, ] <- 1

  if (t_len >= 2L) {
    for (tt in seq(from = t_len - 1L, to = 1L, by = -1L)) {
      beta[tt, ] <- (model$transition %*% (emission_mat[tt + 1L, ] * beta[tt + 1L, ])) / scale[tt + 1L]
    }
  }

  beta
}

infer_continuous_hmm_model <- function(model, obs_df) {
  fwd <- forward_pass_continuous_hmm(model, obs_df)
  beta <- backward_pass_continuous_hmm(model, emission_mat = fwd$emission_mat, scale = fwd$scale)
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

viterbi_continuous_hmm_model <- function(model, obs_df) {
  emission_mat <- continuous_emission_matrix(model$emission_par, obs_df)
  t_len <- nrow(emission_mat)
  k <- model$k
  score <- matrix(-Inf, nrow = t_len, ncol = k)
  back <- matrix(0L, nrow = t_len, ncol = k)

  score[1, ] <- safe_log(model$mu) + safe_log(emission_mat[1, ])

  if (t_len >= 2L) {
    for (tt in 2:t_len) {
      emit_tt <- safe_log(emission_mat[tt, ])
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

unpack_continuous_hmm_parameters <- function(par) {
  if (length(par) != 11L) {
    stop("Unexpected continuous HMM parameter length")
  }

  mu1 <- inv_logit(par[1])
  a11 <- inv_logit(par[2])
  a22 <- inv_logit(par[3])
  emission_par <- list(
    step_mean = exp(par[4:5]),
    step_shape = exp(par[6:7]),
    angle_mean = pi * tanh(par[8:9]),
    angle_kappa = exp(par[10:11])
  )

  list(
    mu = c(mu1, 1 - mu1),
    transition = matrix(c(a11, 1 - a11, 1 - a22, a22), nrow = 2L, byrow = TRUE),
    emission_par = emission_par
  )
}

unpack_continuous_hsmm_parameters <- function(par) {
  if (length(par) != 13L) {
    stop("Unexpected continuous HSMM parameter length")
  }

  mu1 <- inv_logit(par[1])
  dwell_specs <- list(
    list(family = "shifted_nbinom", mu = exp(par[2]), size = exp(par[3])),
    list(family = "shifted_nbinom", mu = exp(par[4]), size = exp(par[5]))
  )
  emission_par <- list(
    step_mean = exp(par[6:7]),
    step_shape = exp(par[8:9]),
    angle_mean = pi * tanh(par[10:11]),
    angle_kappa = exp(par[12:13])
  )

  list(
    mu = c(mu1, 1 - mu1),
    q = matrix(c(0, 1, 1, 0), nrow = 2L, byrow = TRUE),
    dwell_specs = dwell_specs,
    emission_par = emission_par
  )
}

negative_loglik_continuous_hmm <- function(par, obs_df) {
  model_par <- unpack_continuous_hmm_parameters(par)
  model <- build_continuous_hmm_model(
    mu = model_par$mu,
    transition = model_par$transition,
    emission_par = model_par$emission_par
  )
  value <- tryCatch(-forward_pass_continuous_hmm(model, obs_df)$loglik, error = function(e) Inf)
  if (is.finite(value)) value else 1e12
}

negative_loglik_continuous_hsmm <- function(par, obs_df, r_max, exact = FALSE) {
  model_par <- unpack_continuous_hsmm_parameters(par)
  model <- build_continuous_augmented_model(
    mu = model_par$mu,
    q_mat = model_par$q,
    dwell_specs = model_par$dwell_specs,
    emission_par = model_par$emission_par,
    r_max = r_max,
    method = "glued",
    exact = exact
  )
  value <- tryCatch(-forward_pass_continuous_aug(model, obs_df)$loglik, error = function(e) Inf)
  if (is.finite(value)) value else 1e12
}

fit_optim_model <- function(par_starts, objective, method = "BFGS", control = list()) {
  best <- NULL
  for (start in par_starts) {
    fit <- tryCatch(
      stats::optim(par = start, fn = objective, method = method, control = control),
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

expected_dwell_under_continuous_model <- function(model, state) {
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
