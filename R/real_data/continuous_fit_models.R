jitter_vector <- function(x, scale = 0.15) {
  x + stats::rnorm(length(x), mean = 0, sd = scale)
}

standardize_vector <- function(x) {
  sdx <- stats::sd(x)
  if (!is.finite(sdx) || sdx <= 0) {
    return(rep(0, length(x)))
  }
  (x - mean(x)) / sdx
}

angle_raw_from_mean <- function(angle_mean) {
  atanh(pmax(pmin(angle_mean / pi, 0.999), -0.999))
}

mean_from_angle_raw <- function(angle_raw) {
  pi * tanh(angle_raw)
}

a1_inverse <- function(r_bar) {
  if (!is.finite(r_bar) || r_bar <= 0) {
    return(1e-3)
  }
  if (r_bar < 0.53) {
    2 * r_bar + r_bar^3 + (5 * r_bar^5) / 6
  } else if (r_bar < 0.85) {
    -0.4 + 1.39 * r_bar + 0.43 / (1 - r_bar)
  } else {
    1 / max(r_bar^3 - 4 * r_bar^2 + 3 * r_bar, 1e-4)
  }
}

angle_summary <- function(theta) {
  cbar <- mean(cos(theta))
  sbar <- mean(sin(theta))
  r_bar <- sqrt(cbar^2 + sbar^2)
  list(
    mean = atan2(sbar, cbar),
    kappa = max(a1_inverse(r_bar), 1e-3)
  )
}

gamma_shape_from_sample <- function(x) {
  vx <- stats::var(x)
  mx <- mean(x)
  if (!is.finite(vx) || vx <= 1e-8 || !is.finite(mx) || mx <= 0) {
    return(5)
  }
  max(mx^2 / vx, 0.3)
}

state_order_key_continuous <- function(emission_par) {
  emission_par$step_mean
}

pack_continuous_hmm_parameters <- function(model_par) {
  c(
    stats::qlogis(model_par$mu[1]),
    stats::qlogis(model_par$transition[1, 1]),
    stats::qlogis(model_par$transition[2, 2]),
    log(model_par$emission_par$step_mean),
    log(model_par$emission_par$step_shape),
    angle_raw_from_mean(model_par$emission_par$angle_mean),
    log(model_par$emission_par$angle_kappa)
  )
}

pack_continuous_hsmm_parameters <- function(model_par) {
  c(
    stats::qlogis(model_par$mu[1]),
    log(model_par$dwell_specs[[1]]$mu),
    log(model_par$dwell_specs[[1]]$size),
    log(model_par$dwell_specs[[2]]$mu),
    log(model_par$dwell_specs[[2]]$size),
    log(model_par$emission_par$step_mean),
    log(model_par$emission_par$step_shape),
    angle_raw_from_mean(model_par$emission_par$angle_mean),
    log(model_par$emission_par$angle_kappa)
  )
}

swap_continuous_hmm_parameter_vector <- function(par) {
  c(
    -par[1],
    par[3],
    par[2],
    par[5],
    par[4],
    par[7],
    par[6],
    par[9],
    par[8],
    par[11],
    par[10]
  )
}

swap_continuous_hsmm_parameter_vector <- function(par) {
  c(
    -par[1],
    par[4],
    par[5],
    par[2],
    par[3],
    par[7],
    par[6],
    par[9],
    par[8],
    par[11],
    par[10],
    par[13],
    par[12]
  )
}

align_continuous_hmm_parameter_vector <- function(par) {
  model_par <- unpack_continuous_hmm_parameters(par)
  key <- state_order_key_continuous(model_par$emission_par)
  if (key[1] <= key[2]) {
    par
  } else {
    swap_continuous_hmm_parameter_vector(par)
  }
}

align_continuous_hsmm_parameter_vector <- function(par) {
  model_par <- unpack_continuous_hsmm_parameters(par)
  key <- state_order_key_continuous(model_par$emission_par)
  if (key[1] <= key[2]) {
    par
  } else {
    swap_continuous_hsmm_parameter_vector(par)
  }
}

cluster_seed_from_obs <- function(obs_df) {
  feat <- cbind(
    standardize_vector(log(obs_df$step_km_adj)),
    standardize_vector(cos(obs_df$turning_angle)),
    standardize_vector(sin(obs_df$turning_angle))
  )
  km <- tryCatch(
    stats::kmeans(feat, centers = 2L, nstart = 20L, iter.max = 100L),
    error = function(e) NULL
  )

  if (is.null(km)) {
    idx <- ifelse(obs_df$step_km_adj <= stats::median(obs_df$step_km_adj), 1L, 2L)
  } else {
    idx <- km$cluster
  }

  cluster_stats <- lapply(1:2, function(ii) {
    state_idx <- idx == ii
    if (!any(state_idx)) {
      state_idx <- rep(TRUE, nrow(obs_df))
    }
    angle_par <- angle_summary(obs_df$turning_angle[state_idx])
    list(
      n = sum(state_idx),
      step_mean = max(mean(obs_df$step_km_adj[state_idx]), 1e-4),
      step_shape = gamma_shape_from_sample(obs_df$step_km_adj[state_idx]),
      angle_mean = angle_par$mean,
      angle_kappa = angle_par$kappa
    )
  })

  order_idx <- order(vapply(cluster_stats, `[[`, numeric(1), "step_mean"))
  cluster_stats <- cluster_stats[order_idx]
  idx <- match(idx, order_idx)

  trans_counts <- matrix(1, nrow = 2L, ncol = 2L)
  if (length(idx) >= 2L) {
    for (tt in 2:length(idx)) {
      trans_counts[idx[tt - 1L], idx[tt]] <- trans_counts[idx[tt - 1L], idx[tt]] + 1
    }
  }

  transition <- trans_counts / rowSums(trans_counts)
  mu <- c(mean(idx == 1L), mean(idx == 2L))
  mu <- normalize_vector(pmax(mu, 1e-3))

  list(
    mu = mu,
    transition = transition,
    emission_par = list(
      step_mean = vapply(cluster_stats, `[[`, numeric(1), "step_mean"),
      step_shape = vapply(cluster_stats, `[[`, numeric(1), "step_shape"),
      angle_mean = vapply(cluster_stats, `[[`, numeric(1), "angle_mean"),
      angle_kappa = vapply(cluster_stats, `[[`, numeric(1), "angle_kappa")
    )
  )
}

make_continuous_hmm_starts <- function(obs_df) {
  seed <- cluster_seed_from_obs(obs_df)
  base_transition <- seed$transition
  base_transition <- pmin(pmax(base_transition, 0.05), 0.98)
  emission_par <- seed$emission_par

  starts <- list(
    c(
      stats::qlogis(seed$mu[1]),
      stats::qlogis(base_transition[1, 1]),
      stats::qlogis(base_transition[2, 2]),
      log(emission_par$step_mean),
      log(emission_par$step_shape),
      angle_raw_from_mean(emission_par$angle_mean),
      log(emission_par$angle_kappa)
    ),
    c(
      stats::qlogis(0.5),
      stats::qlogis(0.85),
      stats::qlogis(0.90),
      log(emission_par$step_mean * c(0.85, 1.10)),
      log(pmax(emission_par$step_shape * c(0.90, 1.10), 0.3)),
      angle_raw_from_mean(emission_par$angle_mean + c(-0.15, 0.15)),
      log(pmax(emission_par$angle_kappa * c(0.80, 1.20), 1e-3))
    ),
    c(
      stats::qlogis(0.5),
      stats::qlogis(0.92),
      stats::qlogis(0.92),
      log(emission_par$step_mean * c(0.75, 1.20)),
      log(pmax(emission_par$step_shape * c(1.20, 0.80), 0.3)),
      angle_raw_from_mean(emission_par$angle_mean),
      log(pmax(emission_par$angle_kappa * c(1.20, 0.80), 1e-3))
    )
  )

  starts <- c(starts, list(
    jitter_vector(starts[[1]], scale = 0.08),
    jitter_vector(starts[[2]], scale = 0.10)
  ))
  lapply(starts[seq_len(4L)], align_continuous_hmm_parameter_vector)
}

make_continuous_hsmm_starts <- function(hmm_fit) {
  hmm_transition <- hmm_fit$model$transition
  hmm_dwell_means <- c(
    1 / max(1 - hmm_transition[1, 1], 1e-4),
    1 / max(1 - hmm_transition[2, 2], 1e-4)
  )
  base_par <- hmm_fit$model_par$emission_par
  base_mu <- stats::qlogis(hmm_fit$model_par$mu[1])

  size_grid <- list(c(1.5, 1.5), c(2.5, 2.5), c(4, 4), c(2, 4))
  mean_scales <- c(1.00, 0.75, 1.25, 1.50)
  starts <- vector("list", length(size_grid))

  for (ii in seq_along(size_grid)) {
    dwell_mean_minus_one <- pmax((hmm_dwell_means - 1) * mean_scales[ii], 0.2)
    starts[[ii]] <- c(
      base_mu,
      log(dwell_mean_minus_one[1]),
      log(size_grid[[ii]][1]),
      log(dwell_mean_minus_one[2]),
      log(size_grid[[ii]][2]),
      log(base_par$step_mean),
      log(base_par$step_shape),
      angle_raw_from_mean(base_par$angle_mean),
      log(base_par$angle_kappa)
    )
  }

  starts <- c(starts, list(
    jitter_vector(starts[[1]], scale = 0.10),
    jitter_vector(starts[[2]], scale = 0.12)
  ))
  lapply(starts[seq_len(4L)], align_continuous_hsmm_parameter_vector)
}

fit_continuous_hmm_case <- function(obs_df, par_starts = NULL, maxit = 250L) {
  starts <- par_starts %||% make_continuous_hmm_starts(obs_df)
  objective <- function(par) negative_loglik_continuous_hmm(par, obs_df = obs_df)
  start_time <- Sys.time()
  fit <- fit_optim_model_continuous(
    par_starts = starts,
    objective = objective,
    lower = c(-6, stats::qlogis(0.55), stats::qlogis(0.55), log(1e-4), log(1e-4), log(0.2), log(0.2), -3, -3, log(1e-3), log(1e-3)),
    upper = c(6, stats::qlogis(0.995), stats::qlogis(0.995), log(5), log(5), log(20), log(20), 3, 3, log(20), log(20)),
    control = list(maxit = maxit, factr = 1e7)
  )
  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

  aligned_par <- align_continuous_hmm_parameter_vector(fit$par)
  model_par <- unpack_continuous_hmm_parameters(aligned_par)
  model <- build_continuous_hmm_model(
    mu = model_par$mu,
    transition = model_par$transition,
    emission_par = model_par$emission_par
  )
  inference <- infer_continuous_hmm_model(model, obs_df)
  viterbi <- viterbi_continuous_hmm_model(model, obs_df)$macro

  list(
    model_type = "hmm",
    benchmark = FALSE,
    r = NA_integer_,
    par = aligned_par,
    model_par = model_par,
    model = model,
    inference = inference,
    viterbi = viterbi,
    elapsed = elapsed,
    convergence = fit$convergence,
    objective = fit$value
  )
}

fit_continuous_hsmm_case <- function(obs_df,
                                     r_max,
                                     benchmark = FALSE,
                                     par_starts,
                                     maxit = 250L) {
  objective <- function(par) {
    negative_loglik_continuous_hsmm(
      par = par,
      obs_df = obs_df,
      r_max = r_max,
      exact = benchmark
    )
  }

  start_time <- Sys.time()
  fit <- fit_optim_model_continuous(
    par_starts = par_starts,
    objective = objective,
    lower = c(-6, log(0.2), log(0.3), log(0.2), log(0.3), log(1e-4), log(1e-4), log(0.2), log(0.2), -3, -3, log(1e-3), log(1e-3)),
    upper = c(6, log(30), log(20), log(30), log(20), log(5), log(5), log(20), log(20), 3, 3, log(20), log(20)),
    control = list(maxit = maxit, factr = 1e7)
  )
  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

  aligned_par <- align_continuous_hsmm_parameter_vector(fit$par)
  model_par <- unpack_continuous_hsmm_parameters(aligned_par)
  model <- build_continuous_augmented_model(
    mu = model_par$mu,
    q_mat = model_par$q,
    dwell_specs = model_par$dwell_specs,
    emission_par = model_par$emission_par,
    r_max = r_max,
    method = "glued",
    exact = benchmark
  )
  inference <- infer_continuous_augmented_model(model, obs_df)
  viterbi <- viterbi_continuous_augmented_model(model, obs_df)$macro

  list(
    model_type = "hsmm",
    benchmark = benchmark,
    r = as.integer(r_max),
    par = aligned_par,
    model_par = model_par,
    model = model,
    inference = inference,
    viterbi = viterbi,
    elapsed = elapsed,
    convergence = fit$convergence,
    objective = fit$value
  )
}

continuous_model_from_fit_for_length <- function(fit, obs_length) {
  if (identical(fit$model_type, "hmm")) {
    build_continuous_hmm_model(
      mu = fit$model_par$mu,
      transition = fit$model_par$transition,
      emission_par = fit$model_par$emission_par
    )
  } else {
    build_continuous_augmented_model(
      mu = fit$model_par$mu,
      q_mat = fit$model_par$q,
      dwell_specs = fit$model_par$dwell_specs,
      emission_par = fit$model_par$emission_par,
      r_max = if (fit$benchmark) obs_length else fit$r,
      method = "glued",
      exact = fit$benchmark
    )
  }
}

evaluate_continuous_fit_on_obs <- function(fit, obs_df) {
  model <- continuous_model_from_fit_for_length(fit, obs_length = nrow(obs_df))
  inference <- if (identical(fit$model_type, "hmm")) {
    infer_continuous_hmm_model(model, obs_df)
  } else {
    infer_continuous_augmented_model(model, obs_df)
  }
  viterbi <- if (identical(fit$model_type, "hmm")) {
    viterbi_continuous_hmm_model(model, obs_df)$macro
  } else {
    viterbi_continuous_augmented_model(model, obs_df)$macro
  }

  fit$model <- model
  fit$inference <- inference
  fit$viterbi <- viterbi
  fit
}

continuous_loglik_under_fit <- function(fit, obs_df) {
  model <- continuous_model_from_fit_for_length(fit, obs_length = nrow(obs_df))
  if (identical(fit$model_type, "hmm")) {
    forward_pass_continuous_hmm(model, obs_df)$loglik
  } else {
    forward_pass_continuous_aug(model, obs_df)$loglik
  }
}

continuous_predictive_log_score_per_obs <- function(fit_train, full_obs_df, train_length) {
  full_loglik <- continuous_loglik_under_fit(fit_train, full_obs_df)
  train_loglik <- continuous_loglik_under_fit(fit_train, full_obs_df[seq_len(train_length), , drop = FALSE])
  (full_loglik - train_loglik) / (nrow(full_obs_df) - train_length)
}

continuous_occupancy_from_inference <- function(inference) {
  colMeans(inference$smooth_macro)
}

continuous_dwell_means_from_fit <- function(fit) {
  if (identical(fit$model_type, "hmm")) {
    vapply(seq_len(nrow(fit$model$transition)), function(ii) {
      1 / max(1 - fit$model$transition[ii, ii], 1e-4)
    }, numeric(1))
  } else if (fit$benchmark) {
    vapply(fit$model_par$dwell_specs, shifted_dwell_mean, numeric(1))
  } else {
    vapply(seq_len(fit$model$k), function(ii) {
      expected_dwell_under_continuous_model(fit$model, ii)
    }, numeric(1))
  }
}

continuous_emission_summary_from_fit <- function(fit) {
  em <- fit$model_par$emission_par
  list(
    step_mean = em$step_mean,
    angle_kappa = em$angle_kappa
  )
}

continuous_local_tail_masses_from_fit <- function(fit) {
  if (identical(fit$model_type, "hmm")) {
    rep(NA_real_, fit$model$k)
  } else {
    vapply(seq_len(length(fit$model_par$dwell_specs)), function(ii) {
      shifted_dwell_tail(fit$model_par$dwell_specs[[ii]], fit$r)
    }, numeric(1))
  }
}

continuous_fit_summary_row <- function(fit, label) {
  occ <- continuous_occupancy_from_inference(fit$inference)
  dwell_mean <- continuous_dwell_means_from_fit(fit)
  emission_summary <- continuous_emission_summary_from_fit(fit)

  data.frame(
    model_label = label,
    model_type = fit$model_type,
    benchmark = fit$benchmark,
    r = fit$r,
    state_size = if (identical(fit$model_type, "hmm")) fit$model$k else fit$model$state_size,
    loglik = fit$inference$loglik,
    predictive_log_score_per_obs = NA_real_,
    occupancy_state1 = occ[1],
    occupancy_state2 = occ[2],
    dwell_mean_state1 = dwell_mean[1],
    dwell_mean_state2 = dwell_mean[2],
    step_mean_state1 = emission_summary$step_mean[1],
    step_mean_state2 = emission_summary$step_mean[2],
    angle_kappa_state1 = emission_summary$angle_kappa[1],
    angle_kappa_state2 = emission_summary$angle_kappa[2],
    elapsed_seconds = fit$elapsed,
    convergence = fit$convergence,
    stringsAsFactors = FALSE
  )
}

continuous_benchmark_relative_row <- function(label,
                                              r_value,
                                              benchmark_fit,
                                              comparison_fit,
                                              bound_horizons = c(24L, 72L, 120L, 168L),
                                              include_bounds = TRUE) {
  smooth_diff <- state_posterior_difference(
    benchmark_fit$inference$smooth_macro,
    comparison_fit$inference$smooth_macro
  )
  filter_diff <- state_posterior_difference(
    benchmark_fit$inference$filter_macro,
    comparison_fit$inference$filter_macro
  )
  benchmark_occ <- continuous_occupancy_from_inference(benchmark_fit$inference)
  comparison_occ <- continuous_occupancy_from_inference(comparison_fit$inference)
  benchmark_dwell <- continuous_dwell_means_from_fit(benchmark_fit)
  comparison_dwell <- continuous_dwell_means_from_fit(comparison_fit)
  benchmark_em <- continuous_emission_summary_from_fit(benchmark_fit)
  comparison_em <- continuous_emission_summary_from_fit(comparison_fit)
  tails <- continuous_local_tail_masses_from_fit(comparison_fit)

  out <- data.frame(
    model_label = label,
    r = r_value,
    state_size = if (identical(comparison_fit$model_type, "hmm")) comparison_fit$model$k else comparison_fit$model$state_size,
    abs_loglik_gap_per_obs = abs(benchmark_fit$inference$loglik - comparison_fit$inference$loglik) /
      nrow(benchmark_fit$inference$smooth_macro),
    mean_filter_tv = mean(filter_diff),
    max_filter_tv = max(filter_diff),
    mean_smooth_tv = mean(smooth_diff),
    max_smooth_tv = max(smooth_diff),
    decode_disagreement = mean(benchmark_fit$viterbi != comparison_fit$viterbi),
    occupancy_mae = mean(abs(benchmark_occ - comparison_occ)),
    dwell_mean_mae = mean(abs(benchmark_dwell - comparison_dwell)),
    step_mean_mae = mean(abs(benchmark_em$step_mean - comparison_em$step_mean)),
    angle_kappa_mae = mean(abs(benchmark_em$angle_kappa - comparison_em$angle_kappa)),
    elapsed_seconds = comparison_fit$elapsed,
    speedup_vs_benchmark = benchmark_fit$elapsed / max(comparison_fit$elapsed, 1e-8),
    delta_state1 = tails[1],
    delta_state2 = tails[2],
    delta_max = if (all(is.na(tails))) NA_real_ else max(tails),
    stringsAsFactors = FALSE
  )

  if (include_bounds && !identical(comparison_fit$model_type, "hmm")) {
    for (hh in bound_horizons) {
      out[[paste0("segment_bound_h", hh)]] <- segment_count_bound_value(
        model = comparison_fit$model,
        horizon = hh
      )
      out[[paste0("embedded_bound_h", hh)]] <- embedded_chain_bound_value(
        mu = comparison_fit$model$mu,
        q_mat = comparison_fit$model$q,
        delta = tails,
        horizon = hh
      )
      out[[paste0("coarse_bound_h", hh)]] <- hh * max(tails)
      out[[paste0("sharp_bound_h", hh)]] <- out[[paste0("segment_bound_h", hh)]]
      out[[paste0("union_bound_h", hh)]] <- out[[paste0("embedded_bound_h", hh)]]
    }
  }

  out
}

evaluate_fixed_truncation_continuous <- function(benchmark_fit, obs_df, r_value) {
  model <- build_continuous_augmented_model(
    mu = benchmark_fit$model_par$mu,
    q_mat = benchmark_fit$model_par$q,
    dwell_specs = benchmark_fit$model_par$dwell_specs,
    emission_par = benchmark_fit$model_par$emission_par,
    r_max = r_value,
    method = "glued",
    exact = FALSE
  )
  start_time <- Sys.time()
  inference <- infer_continuous_augmented_model(model, obs_df)
  viterbi <- viterbi_continuous_augmented_model(model, obs_df)$macro
  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

  list(
    model_type = "hsmm",
    benchmark = FALSE,
    r = as.integer(r_value),
    par = benchmark_fit$par,
    model_par = benchmark_fit$model_par,
    model = model,
    inference = inference,
    viterbi = viterbi,
    elapsed = elapsed,
    convergence = 0L,
    objective = NA_real_
  )
}

fit_continuous_truncation_grid <- function(obs_df,
                                           r_grid,
                                           initial_hsmm_fit,
                                           maxit = 220L) {
  out <- vector("list", length(r_grid))
  previous_par <- initial_hsmm_fit$par

  for (ii in seq_along(r_grid)) {
    start_list <- list(
      previous_par,
      initial_hsmm_fit$par,
      jitter_vector(previous_par, scale = 0.08)
    )
    out[[ii]] <- fit_continuous_hsmm_case(
      obs_df = obs_df,
      r_max = r_grid[ii],
      benchmark = FALSE,
      par_starts = start_list,
      maxit = maxit
    )
    previous_par <- out[[ii]]$par
  }

  names(out) <- paste0("R", r_grid)
  out
}

run_continuous_model_comparison <- function(case_data,
                                            obs_df = case_data$analysis_data,
                                            r_grid = c(4L, 6L, 8L, 12L, 16L, 24L, 32L, 48L),
                                            holdout_size = case_data$metadata$test_observation_count,
                                            maxit_hmm = 200L,
                                            maxit_hsmm = 200L) {
  train_length <- nrow(obs_df) - holdout_size
  train_obs <- obs_df[seq_len(train_length), , drop = FALSE]
  bound_horizons <- sort(unique(c(24L, 72L, holdout_size, 168L, 240L)))

  hmm_train <- fit_continuous_hmm_case(train_obs, maxit = maxit_hmm)
  hmm_full <- fit_continuous_hmm_case(
    obs_df,
    par_starts = list(hmm_train$par, jitter_vector(hmm_train$par, scale = 0.08)),
    maxit = maxit_hmm
  )

  hsmm_starts_train <- make_continuous_hsmm_starts(hmm_train)
  benchmark_train <- fit_continuous_hsmm_case(
    obs_df = train_obs,
    r_max = nrow(train_obs),
    benchmark = TRUE,
    par_starts = hsmm_starts_train,
    maxit = maxit_hsmm
  )

  benchmark_full <- evaluate_continuous_fit_on_obs(benchmark_train, obs_df)

  trunc_train <- fit_continuous_truncation_grid(
    obs_df = train_obs,
    r_grid = r_grid,
    initial_hsmm_fit = benchmark_train,
    maxit = maxit_hsmm
  )
  trunc_full <- fit_continuous_truncation_grid(
    obs_df = obs_df,
    r_grid = r_grid,
    initial_hsmm_fit = benchmark_train,
    maxit = maxit_hsmm
  )

  fixed_full <- lapply(r_grid, function(r_value) {
    evaluate_fixed_truncation_continuous(benchmark_fit = benchmark_train, obs_df = obs_df, r_value = r_value)
  })
  names(fixed_full) <- paste0("R", r_grid)

  model_summary <- do.call(rbind, list(
    continuous_fit_summary_row(hmm_full, label = "HMM"),
    continuous_fit_summary_row(benchmark_full, label = "HSMM benchmark"),
    do.call(rbind, lapply(seq_along(r_grid), function(ii) {
      continuous_fit_summary_row(trunc_full[[ii]], label = paste0("Refit R=", r_grid[ii]))
    }))
  ))

  train_predictive <- do.call(rbind, list(
    data.frame(
      model_label = "HMM",
      model_type = "hmm",
      r = NA_integer_,
      predictive_log_score_per_obs = continuous_predictive_log_score_per_obs(
        fit_train = hmm_train,
        full_obs_df = obs_df,
        train_length = train_length
      ),
      stringsAsFactors = FALSE
    ),
    data.frame(
      model_label = "HSMM benchmark",
      model_type = "hsmm",
      r = nrow(train_obs),
      predictive_log_score_per_obs = continuous_predictive_log_score_per_obs(
        fit_train = benchmark_train,
        full_obs_df = obs_df,
        train_length = train_length
      ),
      stringsAsFactors = FALSE
    ),
    do.call(rbind, lapply(seq_along(r_grid), function(ii) {
      data.frame(
        model_label = paste0("Refit R=", r_grid[ii]),
        model_type = "hsmm",
        r = r_grid[ii],
        predictive_log_score_per_obs = continuous_predictive_log_score_per_obs(
          fit_train = trunc_train[[ii]],
          full_obs_df = obs_df,
          train_length = train_length
        ),
        stringsAsFactors = FALSE
      )
    }))
  ))

  fixed_relative <- do.call(rbind, lapply(seq_along(r_grid), function(ii) {
    continuous_benchmark_relative_row(
      label = paste0("Fixed R=", r_grid[ii]),
      r_value = r_grid[ii],
      benchmark_fit = benchmark_full,
      comparison_fit = fixed_full[[ii]],
      bound_horizons = bound_horizons,
      include_bounds = TRUE
    )
  }))
  refit_relative <- do.call(rbind, lapply(seq_along(r_grid), function(ii) {
    continuous_benchmark_relative_row(
      label = paste0("Refit R=", r_grid[ii]),
      r_value = r_grid[ii],
      benchmark_fit = benchmark_full,
      comparison_fit = trunc_full[[ii]],
      bound_horizons = bound_horizons,
      include_bounds = TRUE
    )
  }))
  hmm_relative <- continuous_benchmark_relative_row(
    label = "HMM",
    r_value = 1L,
    benchmark_fit = benchmark_full,
    comparison_fit = hmm_full,
    include_bounds = FALSE
  )

  list(
    obs_df = obs_df,
    train_length = train_length,
    holdout_size = holdout_size,
    fits = list(
      hmm_train = hmm_train,
      hmm_full = hmm_full,
      benchmark_train = benchmark_train,
      benchmark_full = benchmark_full,
      trunc_train = trunc_train,
      trunc_full = trunc_full,
      fixed_full = fixed_full
    ),
    summaries = list(
      model_summary = model_summary,
      train_predictive = train_predictive,
      fixed_relative = fixed_relative,
      refit_relative = refit_relative,
      hmm_relative = hmm_relative
    )
  )
}

run_continuous_long_track_sensitivity <- function(case_data,
                                                  r_grid = c(4L, 6L, 8L, 12L, 16L, 24L, 32L, 48L),
                                                  holdout_size = case_data$metadata$test_observation_count,
                                                  maxit_hmm = 180L,
                                                  maxit_hsmm = 180L) {
  obs_df <- case_data$analysis_data_full
  train_length <- nrow(obs_df) - holdout_size
  train_obs <- obs_df[seq_len(train_length), , drop = FALSE]
  reference_r <- max(r_grid)

  hmm_train <- fit_continuous_hmm_case(train_obs, maxit = maxit_hmm)
  hmm_full <- fit_continuous_hmm_case(
    obs_df,
    par_starts = list(hmm_train$par, jitter_vector(hmm_train$par, scale = 0.08)),
    maxit = maxit_hmm
  )

  reference_train <- fit_continuous_hsmm_case(
    obs_df = train_obs,
    r_max = reference_r,
    benchmark = FALSE,
    par_starts = make_continuous_hsmm_starts(hmm_train),
    maxit = maxit_hsmm
  )
  reference_full <- fit_continuous_hsmm_case(
    obs_df = obs_df,
    r_max = reference_r,
    benchmark = FALSE,
    par_starts = list(reference_train$par, jitter_vector(reference_train$par, scale = 0.08)),
    maxit = maxit_hsmm
  )

  trunc_train <- fit_continuous_truncation_grid(
    obs_df = train_obs,
    r_grid = r_grid,
    initial_hsmm_fit = reference_train,
    maxit = maxit_hsmm
  )
  trunc_full <- fit_continuous_truncation_grid(
    obs_df = obs_df,
    r_grid = r_grid,
    initial_hsmm_fit = reference_full,
    maxit = maxit_hsmm
  )

  model_summary <- do.call(rbind, list(
    continuous_fit_summary_row(hmm_full, label = "HMM"),
    continuous_fit_summary_row(reference_full, label = paste0("Reference R=", reference_r)),
    do.call(rbind, lapply(seq_along(r_grid), function(ii) {
      continuous_fit_summary_row(trunc_full[[ii]], label = paste0("Refit R=", r_grid[ii]))
    }))
  ))

  train_predictive <- do.call(rbind, list(
    data.frame(
      model_label = "HMM",
      model_type = "hmm",
      r = NA_integer_,
      predictive_log_score_per_obs = continuous_predictive_log_score_per_obs(hmm_train, obs_df, train_length),
      stringsAsFactors = FALSE
    ),
    data.frame(
      model_label = paste0("Reference R=", reference_r),
      model_type = "hsmm",
      r = reference_r,
      predictive_log_score_per_obs = continuous_predictive_log_score_per_obs(reference_train, obs_df, train_length),
      stringsAsFactors = FALSE
    ),
    do.call(rbind, lapply(seq_along(r_grid), function(ii) {
      data.frame(
        model_label = paste0("Refit R=", r_grid[ii]),
        model_type = "hsmm",
        r = r_grid[ii],
        predictive_log_score_per_obs = continuous_predictive_log_score_per_obs(trunc_train[[ii]], obs_df, train_length),
        stringsAsFactors = FALSE
      )
    }))
  ))

  relative_to_reference <- do.call(rbind, lapply(seq_along(r_grid), function(ii) {
    continuous_benchmark_relative_row(
      label = paste0("Refit R=", r_grid[ii]),
      r_value = r_grid[ii],
      benchmark_fit = reference_full,
      comparison_fit = trunc_full[[ii]],
      include_bounds = FALSE
    )
  }))
  hmm_relative <- continuous_benchmark_relative_row(
    label = "HMM",
    r_value = 1L,
    benchmark_fit = reference_full,
    comparison_fit = hmm_full,
    include_bounds = FALSE
  )

  list(
    obs_df = obs_df,
    train_length = train_length,
    holdout_size = holdout_size,
    reference_r = reference_r,
    fits = list(
      hmm_train = hmm_train,
      hmm_full = hmm_full,
      reference_train = reference_train,
      reference_full = reference_full,
      trunc_train = trunc_train,
      trunc_full = trunc_full
    ),
    summaries = list(
      model_summary = model_summary,
      train_predictive = train_predictive,
      relative_to_reference = relative_to_reference,
      hmm_relative = hmm_relative
    )
  )
}

simplex_from_free <- function(eta) {
  raw <- c(exp(eta), 1)
  raw / sum(raw)
}

free_from_simplex <- function(prob) {
  k <- length(prob)
  if (k == 1L) {
    numeric(0)
  } else {
    log(prob[seq_len(k - 1L)] / prob[k])
  }
}

run_length_encoding_states <- function(states) {
  ends <- c(which(diff(states) != 0L), length(states))
  starts <- c(1L, head(ends, -1L) + 1L)
  data.frame(
    state = states[starts],
    length = ends - starts + 1L,
    stringsAsFactors = FALSE
  )
}

offdiag_transition_counts <- function(states, k) {
  runs <- run_length_encoding_states(states)
  seg_states <- runs$state
  counts <- matrix(1, nrow = k, ncol = k)
  diag(counts) <- 0

  if (length(seg_states) >= 2L) {
    for (tt in 2:length(seg_states)) {
      counts[seg_states[tt - 1L], seg_states[tt]] <- counts[seg_states[tt - 1L], seg_states[tt]] + 1
    }
  }

  diag(counts) <- 0
  counts
}

cluster_seed_from_obs_general <- function(obs_df, k) {
  feat <- cbind(
    standardize_vector(log(obs_df$step_km_adj)),
    standardize_vector(cos(obs_df$turning_angle)),
    standardize_vector(sin(obs_df$turning_angle))
  )
  km <- tryCatch(
    stats::kmeans(feat, centers = k, nstart = 40L, iter.max = 150L),
    error = function(e) NULL
  )

  if (is.null(km)) {
    breaks <- stats::quantile(obs_df$step_km_adj, probs = seq(0, 1, length.out = k + 1L), na.rm = TRUE)
    idx <- cut(obs_df$step_km_adj, breaks = unique(breaks), include.lowest = TRUE, labels = FALSE)
    idx[is.na(idx)] <- 1L
  } else {
    idx <- km$cluster
  }

  cluster_stats <- lapply(seq_len(k), function(ii) {
    state_idx <- idx == ii
    if (!any(state_idx)) {
      state_idx <- rep(TRUE, nrow(obs_df))
    }
    angle_par <- angle_summary(obs_df$turning_angle[state_idx])
    list(
      n = sum(state_idx),
      step_mean = max(mean(obs_df$step_km_adj[state_idx]), 1e-4),
      step_shape = gamma_shape_from_sample(obs_df$step_km_adj[state_idx]),
      angle_mean = angle_par$mean,
      angle_kappa = angle_par$kappa
    )
  })

  order_idx <- order(vapply(cluster_stats, `[[`, numeric(1), "step_mean"))
  cluster_stats <- cluster_stats[order_idx]
  idx <- match(idx, order_idx)

  runs <- run_length_encoding_states(idx)
  dwell_mean <- vapply(seq_len(k), function(ii) {
    mean(runs$length[runs$state == ii], na.rm = TRUE)
  }, numeric(1))
  dwell_mean[!is.finite(dwell_mean)] <- mean(runs$length)

  transition_counts <- offdiag_transition_counts(idx, k)
  transition <- matrix(0, nrow = k, ncol = k)
  for (ii in seq_len(k)) {
    row_counts <- transition_counts[ii, -ii]
    transition[ii, -ii] <- row_counts / sum(row_counts)
  }

  mu <- normalize_vector(tabulate(idx, nbins = k) + 1)

  list(
    mu = mu,
    q = transition,
    dwell_mean = pmax(dwell_mean, 1.2),
    emission_par = list(
      step_mean = vapply(cluster_stats, `[[`, numeric(1), "step_mean"),
      step_shape = vapply(cluster_stats, `[[`, numeric(1), "step_shape"),
      angle_mean = vapply(cluster_stats, `[[`, numeric(1), "angle_mean"),
      angle_kappa = vapply(cluster_stats, `[[`, numeric(1), "angle_kappa")
    )
  )
}

pack_continuous_hsmm_parameters_k3 <- function(model_par) {
  mu_free <- free_from_simplex(model_par$mu)
  q_free <- unlist(lapply(seq_len(3L), function(ii) {
    free_from_simplex(model_par$q[ii, -ii])
  }))

  c(
    mu_free,
    q_free,
    log(vapply(model_par$dwell_specs, `[[`, numeric(1), "mu")),
    log(vapply(model_par$dwell_specs, `[[`, numeric(1), "size")),
    log(model_par$emission_par$step_mean),
    log(model_par$emission_par$step_shape),
    angle_raw_from_mean(model_par$emission_par$angle_mean),
    log(model_par$emission_par$angle_kappa)
  )
}

unpack_continuous_hsmm_parameters_k3 <- function(par) {
  if (length(par) != 23L) {
    stop("Unexpected continuous K=3 HSMM parameter length")
  }

  mu <- simplex_from_free(par[1:2])
  q <- matrix(0, nrow = 3L, ncol = 3L)
  q[1, -1] <- simplex_from_free(par[3])
  q[2, -2] <- simplex_from_free(par[4])
  q[3, -3] <- simplex_from_free(par[5])

  dwell_mu <- exp(par[6:8])
  dwell_size <- exp(par[9:11])
  dwell_specs <- lapply(seq_len(3L), function(ii) {
    list(family = "shifted_nbinom", mu = dwell_mu[ii], size = dwell_size[ii])
  })
  emission_par <- list(
    step_mean = exp(par[12:14]),
    step_shape = exp(par[15:17]),
    angle_mean = mean_from_angle_raw(par[18:20]),
    angle_kappa = exp(par[21:23])
  )

  list(
    mu = mu,
    q = q,
    dwell_specs = dwell_specs,
    emission_par = emission_par
  )
}

align_continuous_hsmm_parameter_vector_k3 <- function(par) {
  model_par <- unpack_continuous_hsmm_parameters_k3(par)
  order_idx <- order(model_par$emission_par$step_mean)
  if (identical(order_idx, seq_len(3L))) {
    return(par)
  }

  aligned <- list(
    mu = model_par$mu[order_idx],
    q = model_par$q[order_idx, order_idx, drop = FALSE],
    dwell_specs = model_par$dwell_specs[order_idx],
    emission_par = list(
      step_mean = model_par$emission_par$step_mean[order_idx],
      step_shape = model_par$emission_par$step_shape[order_idx],
      angle_mean = model_par$emission_par$angle_mean[order_idx],
      angle_kappa = model_par$emission_par$angle_kappa[order_idx]
    )
  )

  pack_continuous_hsmm_parameters_k3(aligned)
}

make_continuous_hsmm_starts_k3 <- function(obs_df) {
  seed <- cluster_seed_from_obs_general(obs_df, k = 3L)
  base_model <- list(
    mu = seed$mu,
    q = seed$q,
    dwell_specs = lapply(seq_len(3L), function(ii) {
      list(family = "shifted_nbinom", mu = max(seed$dwell_mean[ii] - 1, 0.2), size = 2 + 0.5 * (ii - 1L))
    }),
    emission_par = seed$emission_par
  )
  base_par <- pack_continuous_hsmm_parameters_k3(base_model)

  starts <- list(
    base_par,
    {
      alt <- base_model
      alt$dwell_specs <- lapply(seq_len(3L), function(ii) {
        list(family = "shifted_nbinom", mu = max(1.2 * (seed$dwell_mean[ii] - 1), 0.2), size = 3)
      })
      pack_continuous_hsmm_parameters_k3(alt)
    },
    {
      alt <- base_model
      alt$dwell_specs <- lapply(seq_len(3L), function(ii) {
        list(family = "shifted_nbinom", mu = max(0.8 * (seed$dwell_mean[ii] - 1), 0.2), size = 1.5)
      })
      pack_continuous_hsmm_parameters_k3(alt)
    },
    jitter_vector(base_par, scale = 0.08)
  )

  lapply(starts, align_continuous_hsmm_parameter_vector_k3)
}

negative_loglik_continuous_hsmm_k3 <- function(par, obs_df, r_max) {
  model_par <- unpack_continuous_hsmm_parameters_k3(par)
  model <- build_continuous_augmented_model(
    mu = model_par$mu,
    q_mat = model_par$q,
    dwell_specs = model_par$dwell_specs,
    emission_par = model_par$emission_par,
    r_max = r_max,
    method = "glued",
    exact = FALSE
  )
  value <- tryCatch(-forward_pass_continuous_aug(model, obs_df)$loglik, error = function(e) Inf)
  if (is.finite(value)) value else 1e12
}

fit_continuous_hsmm_case_k3 <- function(obs_df,
                                        r_max,
                                        par_starts = NULL,
                                        maxit = 220L) {
  starts <- par_starts %||% make_continuous_hsmm_starts_k3(obs_df)
  objective <- function(par) negative_loglik_continuous_hsmm_k3(par, obs_df = obs_df, r_max = r_max)

  start_time <- Sys.time()
  fit <- fit_optim_model_continuous(
    par_starts = starts,
    objective = objective,
    lower = c(
      rep(-5, 2L),
      rep(-4, 3L),
      rep(log(0.2), 3L),
      rep(log(0.3), 3L),
      rep(log(1e-4), 3L),
      rep(log(0.2), 3L),
      rep(-3, 3L),
      rep(log(1e-3), 3L)
    ),
    upper = c(
      rep(5, 2L),
      rep(4, 3L),
      rep(log(30), 3L),
      rep(log(20), 3L),
      rep(log(5), 3L),
      rep(log(20), 3L),
      rep(3, 3L),
      rep(log(20), 3L)
    ),
    control = list(maxit = maxit, factr = 1e7)
  )
  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

  aligned_par <- align_continuous_hsmm_parameter_vector_k3(fit$par)
  model_par <- unpack_continuous_hsmm_parameters_k3(aligned_par)
  model <- build_continuous_augmented_model(
    mu = model_par$mu,
    q_mat = model_par$q,
    dwell_specs = model_par$dwell_specs,
    emission_par = model_par$emission_par,
    r_max = r_max,
    method = "glued",
    exact = FALSE
  )
  inference <- infer_continuous_augmented_model(model, obs_df)
  viterbi <- viterbi_continuous_augmented_model(model, obs_df)$macro

  list(
    model_type = "hsmm",
    benchmark = FALSE,
    r = as.integer(r_max),
    par = aligned_par,
    model_par = model_par,
    model = model,
    inference = inference,
    viterbi = viterbi,
    elapsed = elapsed,
    convergence = fit$convergence,
    objective = fit$value
  )
}

fit_continuous_truncation_grid_k3 <- function(obs_df,
                                              r_grid,
                                              initial_fit,
                                              maxit = 180L) {
  out <- vector("list", length(r_grid))
  previous_par <- initial_fit$par

  for (ii in seq_along(r_grid)) {
    starts <- list(
      previous_par,
      initial_fit$par,
      jitter_vector(previous_par, scale = 0.08)
    )
    out[[ii]] <- fit_continuous_hsmm_case_k3(
      obs_df = obs_df,
      r_max = r_grid[ii],
      par_starts = starts,
      maxit = maxit
    )
    previous_par <- out[[ii]]$par
  }

  names(out) <- paste0("R", r_grid)
  out
}

count_short_decoded_runs <- function(states, target_state, max_length = 2L) {
  runs <- run_length_encoding_states(states)
  sum(runs$state == target_state & runs$length <= max_length)
}

continuous_k3_summary_row <- function(fit, label) {
  high_state <- which.max(fit$model_par$emission_par$step_mean)
  occ <- continuous_occupancy_from_inference(fit$inference)
  dwell_mean <- continuous_dwell_means_from_fit(fit)

  data.frame(
    model_label = label,
    r = fit$r,
    state_size = fit$model$state_size,
    high_step_occupancy = occ[high_state],
    dwell_mean_state1 = dwell_mean[1],
    dwell_mean_state2 = dwell_mean[2],
    dwell_mean_state3 = dwell_mean[3],
    short_high_runs = count_short_decoded_runs(fit$viterbi, target_state = high_state, max_length = 2L),
    elapsed_seconds = fit$elapsed,
    stringsAsFactors = FALSE
  )
}

run_continuous_k3_sensitivity <- function(case_data,
                                          r_grid = c(8L, 16L, 24L, 32L),
                                          holdout_size = case_data$metadata$test_observation_count,
                                          maxit_hsmm = 160L) {
  obs_df <- case_data$analysis_data_full
  train_length <- nrow(obs_df) - holdout_size
  train_obs <- obs_df[seq_len(train_length), , drop = FALSE]
  reference_r <- max(r_grid)

  reference_train <- fit_continuous_hsmm_case_k3(
    obs_df = train_obs,
    r_max = reference_r,
    par_starts = make_continuous_hsmm_starts_k3(train_obs),
    maxit = maxit_hsmm
  )
  reference_full <- fit_continuous_hsmm_case_k3(
    obs_df = obs_df,
    r_max = reference_r,
    par_starts = list(reference_train$par, jitter_vector(reference_train$par, scale = 0.08)),
    maxit = maxit_hsmm
  )

  trunc_train <- fit_continuous_truncation_grid_k3(
    obs_df = train_obs,
    r_grid = r_grid,
    initial_fit = reference_train,
    maxit = maxit_hsmm
  )
  trunc_full <- fit_continuous_truncation_grid_k3(
    obs_df = obs_df,
    r_grid = r_grid,
    initial_fit = reference_full,
    maxit = maxit_hsmm
  )

  model_summary <- do.call(rbind, list(
    continuous_k3_summary_row(reference_full, label = paste0("Reference R=", reference_r)),
    do.call(rbind, lapply(seq_along(r_grid), function(ii) {
      continuous_k3_summary_row(trunc_full[[ii]], label = paste0("Refit R=", r_grid[ii]))
    }))
  ))

  train_predictive <- do.call(rbind, list(
    data.frame(
      model_label = paste0("Reference R=", reference_r),
      r = reference_r,
      predictive_log_score_per_obs = continuous_predictive_log_score_per_obs(reference_train, obs_df, train_length),
      stringsAsFactors = FALSE
    ),
    do.call(rbind, lapply(seq_along(r_grid), function(ii) {
      data.frame(
        model_label = paste0("Refit R=", r_grid[ii]),
        r = r_grid[ii],
        predictive_log_score_per_obs = continuous_predictive_log_score_per_obs(trunc_train[[ii]], obs_df, train_length),
        stringsAsFactors = FALSE
      )
    }))
  ))

  relative_to_reference <- do.call(rbind, lapply(seq_along(r_grid), function(ii) {
    continuous_benchmark_relative_row(
      label = paste0("Refit R=", r_grid[ii]),
      r_value = r_grid[ii],
      benchmark_fit = reference_full,
      comparison_fit = trunc_full[[ii]],
      include_bounds = FALSE
    )
  }))

  list(
    obs_df = obs_df,
    train_length = train_length,
    holdout_size = holdout_size,
    reference_r = reference_r,
    fits = list(
      reference_train = reference_train,
      reference_full = reference_full,
      trunc_train = trunc_train,
      trunc_full = trunc_full
    ),
    summaries = list(
      model_summary = model_summary,
      train_predictive = train_predictive,
      relative_to_reference = relative_to_reference
    )
  )
}

selected_probability_window_continuous <- function(obs_df,
                                                   fit_list,
                                                   start_index = NULL,
                                                   window_size = 96L) {
  total_n <- nrow(obs_df)
  if (is.null(start_index)) {
    start_index <- max(1L, total_n - window_size + 1L)
  }
  end_index <- min(total_n, start_index + window_size - 1L)
  keep <- seq_len(total_n) >= start_index & seq_len(total_n) <= end_index

  data.frame(
    obs_index = obs_df$obs_index[keep],
    timestamp = obs_df$timestamp[keep],
    HMM = fit_list$hmm_full$inference$smooth_macro[keep, 2],
    Recommended = fit_list$recommended_full$inference$smooth_macro[keep, 2],
    Benchmark = fit_list$benchmark_full$inference$smooth_macro[keep, 2],
    stringsAsFactors = FALSE
  )
}

fit_optim_model_continuous <- function(par_starts,
                                       objective,
                                       lower,
                                       upper,
                                       control = list()) {
  best <- NULL
  for (start in par_starts) {
    fit <- tryCatch(
      stats::optim(
        par = pmin(pmax(start, lower), upper),
        fn = objective,
        method = "L-BFGS-B",
        lower = lower,
        upper = upper,
        control = control
      ),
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
