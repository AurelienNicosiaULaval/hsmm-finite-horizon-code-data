`%||%` <- function(x, y) {
  if (is.null(x)) {
    y
  } else {
    x
  }
}

stationary_distribution <- function(q_mat) {
  eig <- eigen(t(q_mat))
  idx <- which.min(abs(eig$values - 1))
  vec <- Re(eig$vectors[, idx])
  vec <- vec / sum(vec)
  vec[vec < 0] <- 0
  vec / sum(vec)
}

emission_probability <- function(prob_one, y) {
  if (length(y) == 1L) {
    if (y == 1L) prob_one else 1 - prob_one
  } else {
    ifelse(y == 1L, prob_one, 1 - prob_one)
  }
}

log_probability_safe <- function(x) {
  ifelse(x > 0, log(x), -Inf)
}

dwell_support_max <- function(spec) {
  if (identical(spec$family, "shifted_binomial")) {
    spec$size + 1L
  } else {
    Inf
  }
}

dwell_probabilities <- function(spec, r) {
  x <- r - 1
  if (identical(spec$family, "shifted_binomial")) {
    dbinom(x, size = spec$size, prob = spec$prob)
  } else if (identical(spec$family, "shifted_poisson")) {
    dpois(x, lambda = spec$lambda)
  } else if (identical(spec$family, "shifted_nbinom")) {
    dnbinom(x, size = spec$size, mu = spec$mu)
  } else {
    stop("Unsupported dwell family: ", spec$family)
  }
}

dwell_cdf <- function(spec, r) {
  x <- r - 1
  if (identical(spec$family, "shifted_binomial")) {
    pbinom(x, size = spec$size, prob = spec$prob)
  } else if (identical(spec$family, "shifted_poisson")) {
    ppois(x, lambda = spec$lambda)
  } else if (identical(spec$family, "shifted_nbinom")) {
    pnbinom(x, size = spec$size, mu = spec$mu)
  } else {
    stop("Unsupported dwell family: ", spec$family)
  }
}

dwell_survival <- function(spec, r) {
  if (r <= 1) {
    return(1)
  }
  1 - dwell_cdf(spec, r - 1)
}

dwell_tail_probability <- function(spec, r) {
  1 - dwell_cdf(spec, r)
}

dwell_mean <- function(spec) {
  if (identical(spec$family, "shifted_binomial")) {
    1 + spec$size * spec$prob
  } else if (identical(spec$family, "shifted_poisson")) {
    1 + spec$lambda
  } else if (identical(spec$family, "shifted_nbinom")) {
    1 + spec$mu
  } else {
    stop("Unsupported dwell family: ", spec$family)
  }
}

sample_dwell <- function(spec, n = 1L) {
  if (identical(spec$family, "shifted_binomial")) {
    1L + rbinom(n, size = spec$size, prob = spec$prob)
  } else if (identical(spec$family, "shifted_poisson")) {
    1L + rpois(n, lambda = spec$lambda)
  } else if (identical(spec$family, "shifted_nbinom")) {
    1L + rnbinom(n, size = spec$size, mu = spec$mu)
  } else {
    stop("Unsupported dwell family: ", spec$family)
  }
}

approximate_pmf <- function(spec, r_max, method = c("glued", "normalized")) {
  method <- match.arg(method)
  if (r_max < 1) {
    stop("r_max must be at least 1")
  }

  probs <- dwell_probabilities(spec, seq_len(r_max))
  tail_mass <- max(0, 1 - sum(probs))

  if (identical(method, "glued")) {
    probs[r_max] <- probs[r_max] + tail_mass
  } else {
    support_mass <- sum(probs)
    if (support_mass <= 0) {
      stop("Normalized truncation requires positive support mass")
    }
    probs <- probs / support_mass
  }

  probs / sum(probs)
}

pmf_to_hazard <- function(pmf) {
  survival <- rev(cumsum(rev(pmf)))
  hazard <- rep(1, length(pmf))
  positive_survival <- survival > 0
  hazard[positive_survival] <- pmf[positive_survival] / survival[positive_survival]
  hazard[!is.finite(hazard)] <- 1
  hazard <- pmin(pmax(hazard, 0), 1)
  hazard[length(hazard)] <- 1
  list(
    pmf = pmf,
    survival = survival,
    hazard = hazard
  )
}

local_tv_distance <- function(spec, r_max, method = c("glued", "normalized")) {
  method <- match.arg(method)
  true_probs <- dwell_probabilities(spec, seq_len(r_max))
  true_tail <- max(0, 1 - sum(true_probs))
  approx_probs <- approximate_pmf(spec, r_max, method = method)
  0.5 * (sum(abs(true_probs - approx_probs)) + true_tail)
}

build_augmented_model <- function(scenario,
                                  r_max,
                                  method = c("glued", "normalized", "exact")) {
  method <- match.arg(method)
  r_vec <- rep_len(as.integer(r_max), scenario$k)
  support_max <- vapply(scenario$dwell, dwell_support_max, numeric(1))
  finite_support <- is.finite(support_max)
  r_vec[finite_support] <- pmin(r_vec[finite_support], support_max[finite_support])
  if (any(r_vec < 1)) {
    stop("All truncation levels must be positive")
  }

  approx_method <- if (identical(method, "exact")) "glued" else method
  pmf_data <- lapply(seq_len(scenario$k), function(i) {
    pmf_to_hazard(approximate_pmf(
      spec = scenario$dwell[[i]],
      r_max = r_vec[i],
      method = approx_method
    ))
  })

  delta <- if (identical(method, "exact")) {
    rep(NA_real_, scenario$k)
  } else {
    vapply(
      seq_len(scenario$k),
      function(i) {
        local_tv_distance(scenario$dwell[[i]], r_vec[i], method = approx_method)
      },
      numeric(1)
    )
  }

  list(
    scenario_id = scenario$id,
    k = scenario$k,
    mu = scenario$mu,
    q = scenario$q,
    emissions = scenario$emissions,
    dwell = scenario$dwell,
    r = r_vec,
    pmf = lapply(pmf_data, `[[`, "pmf"),
    survival = lapply(pmf_data, `[[`, "survival"),
    hazard = lapply(pmf_data, `[[`, "hazard"),
    method = method,
    delta = delta,
    state_size = sum(r_vec)
  )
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

exact_model_for_horizon <- function(scenario, horizon) {
  model <- build_augmented_model(scenario, r_max = horizon, method = "exact")
  model$horizon_exact <- horizon
  model
}

forward_pass <- function(model, y) {
  t_len <- length(y)
  k <- model$k
  r_max <- max(model$r)

  alpha <- array(0, dim = c(t_len, k, r_max))
  scale <- numeric(t_len)

  emit <- emission_probability(model$emissions, y[1])
  alpha[1, seq_len(k), 1] <- model$mu * emit
  scale[1] <- sum(alpha[1, , ])
  if (!is.finite(scale[1]) || scale[1] <= 0) {
    stop("Initial observation has zero probability under the model")
  }
  alpha[1, , ] <- alpha[1, , ] / scale[1]

  if (t_len == 1) {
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
    emit_next <- emission_probability(model$emissions, y[tt + 1L])

    for (i in seq_len(k)) {
      next_alpha[i, 1] <- entry_mass[i]
      next_alpha[i, seq_len(model$r[i])] <-
        next_alpha[i, seq_len(model$r[i])] * emit_next[i]
    }

    scale[tt + 1L] <- sum(next_alpha)
    if (!is.finite(scale[tt + 1L]) || scale[tt + 1L] <= 0) {
      stop("Observation sequence has zero probability under the model")
    }

    alpha[tt + 1L, , ] <- next_alpha / scale[tt + 1L]
  }

  list(
    alpha = alpha,
    scale = scale,
    loglik = sum(log(scale))
  )
}

backward_pass <- function(model, y, scale) {
  t_len <- length(y)
  k <- model$k
  r_max <- max(model$r)
  beta <- array(0, dim = c(t_len, k, r_max))
  beta[t_len, , ] <- 1

  if (t_len == 1) {
    return(beta)
  }

  for (tt in seq(from = t_len - 1L, to = 1L, by = -1L)) {
    emit_next <- emission_probability(model$emissions, y[tt + 1L])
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

infer_hsmm <- function(model, y) {
  fwd <- forward_pass(model, y)
  beta <- backward_pass(model, y, fwd$scale)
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
    scale = fwd$scale,
    alpha = fwd$alpha,
    beta = beta,
    smooth = smooth,
    filter_macro = filter_macro,
    smooth_macro = smooth_macro
  )
}

viterbi_decode <- function(model, y) {
  t_len <- length(y)
  k <- model$k
  r_max <- max(model$r)

  score <- array(-Inf, dim = c(t_len, k, r_max))
  back_i <- array(0L, dim = c(t_len, k, r_max))
  back_r <- array(0L, dim = c(t_len, k, r_max))

  emit_1 <- log_probability_safe(emission_probability(model$emissions, y[1]))
  score[1, seq_len(k), 1] <- log_probability_safe(model$mu) + emit_1

  if (t_len >= 2) {
    for (tt in seq_len(t_len - 1L)) {
      emit_next <- log_probability_safe(emission_probability(model$emissions, y[tt + 1L]))

      for (i in seq_len(k)) {
        r_i <- model$r[i]
        hazard_i <- model$hazard[[i]]

        if (r_i > 1L) {
          for (r in seq_len(r_i - 1L)) {
            candidate <- score[tt, i, r] + log_probability_safe(1 - hazard_i[r])
            if (candidate > score[tt + 1L, i, r + 1L]) {
              score[tt + 1L, i, r + 1L] <- candidate + emit_next[i]
              back_i[tt + 1L, i, r + 1L] <- i
              back_r[tt + 1L, i, r + 1L] <- r
            }
          }
        }
      }

      for (j in seq_len(k)) {
        best_score <- -Inf
        best_i <- 0L
        best_r <- 0L

        for (i in seq_len(k)) {
          if (model$q[i, j] <= 0) {
            next
          }

          r_i <- model$r[i]
          hazard_i <- model$hazard[[i]]

          for (r in seq_len(r_i)) {
            candidate <- score[tt, i, r] +
              log_probability_safe(hazard_i[r]) +
              log_probability_safe(model$q[i, j])

            if (candidate > best_score) {
              best_score <- candidate
              best_i <- i
              best_r <- r
            }
          }
        }

        if (is.finite(best_score)) {
          score[tt + 1L, j, 1] <- best_score + emit_next[j]
          back_i[tt + 1L, j, 1] <- best_i
          back_r[tt + 1L, j, 1] <- best_r
        }
      }
    }
  }

  final_idx <- which(score[t_len, , ] == max(score[t_len, , ]), arr.ind = TRUE)[1, ]
  states_i <- integer(t_len)
  states_r <- integer(t_len)
  states_i[t_len] <- final_idx[1]
  states_r[t_len] <- final_idx[2]

  if (t_len >= 2) {
    for (tt in seq(from = t_len, to = 2L, by = -1L)) {
      prev_i <- back_i[tt, states_i[tt], states_r[tt]]
      prev_r <- back_r[tt, states_i[tt], states_r[tt]]
      states_i[tt - 1L] <- prev_i
      states_r[tt - 1L] <- prev_r
    }
  }

  list(
    macro = states_i,
    phase = states_r,
    logscore = max(score[t_len, , ])
  )
}

simulate_hsmm <- function(scenario, horizon) {
  hidden <- integer(horizon)
  obs <- integer(horizon)
  t_pos <- 1L
  current_state <- sample.int(scenario$k, size = 1L, prob = scenario$mu)

  while (t_pos <= horizon) {
    dwell_time <- sample_dwell(scenario$dwell[[current_state]], n = 1L)
    end_pos <- min(horizon, t_pos + dwell_time - 1L)
    hidden[t_pos:end_pos] <- current_state
    obs[t_pos:end_pos] <- rbinom(
      n = end_pos - t_pos + 1L,
      size = 1L,
      prob = scenario$emissions[current_state]
    )
    t_pos <- end_pos + 1L

    if (t_pos <= horizon) {
      current_state <- sample.int(
        scenario$k,
        size = 1L,
        prob = scenario$q[current_state, ]
      )
    }
  }

  list(hidden = hidden, y = obs)
}

time_occupancy <- function(scenario) {
  rho <- stationary_distribution(scenario$q)
  dwell_means <- vapply(scenario$dwell, dwell_mean, numeric(1))
  weights <- rho * dwell_means
  weights / sum(weights)
}

dwell_tv_against_truth <- function(true_spec, fitted_spec, upper = 250L) {
  support <- seq_len(upper)
  p_true <- dwell_probabilities(true_spec, support)
  p_fit <- dwell_probabilities(fitted_spec, support)
  tail_true <- max(0, 1 - sum(p_true))
  tail_fit <- max(0, 1 - sum(p_fit))
  0.5 * (sum(abs(p_true - p_fit)) + abs(tail_true - tail_fit))
}

align_two_state_fit <- function(par) {
  if (length(par) != 4L) {
    return(par)
  }

  if (par[3] <= par[4]) {
    par
  } else {
    c(par[2], par[1], par[4], par[3])
  }
}
