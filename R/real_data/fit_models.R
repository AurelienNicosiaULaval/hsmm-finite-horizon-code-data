prob_matrix_to_logits <- function(prob_mat, eps = 1e-10) {
  prob_mat <- pmax(prob_mat, eps)
  prob_mat <- prob_mat / rowSums(prob_mat)
  logits <- log(prob_mat[, -ncol(prob_mat), drop = FALSE] / prob_mat[, ncol(prob_mat)])
  as.numeric(t(logits))
}

category_feature_scores <- function(case_data) {
  analysis <- case_data$analysis_data
  n_categories <- case_data$binning$n_categories
  step_score <- numeric(n_categories)
  turn_score <- numeric(n_categories)

  for (jj in seq_len(n_categories)) {
    idx <- which(analysis$category == jj)
    if (length(idx)) {
      step_score[jj] <- mean(analysis$step_km[idx])
      turn_score[jj] <- mean(analysis$abs_turn[idx])
    }
  }

  if (any(step_score == 0)) {
    step_score[step_score == 0] <- mean(analysis$step_km)
  }
  if (any(turn_score == 0)) {
    turn_score[turn_score == 0] <- mean(analysis$abs_turn)
  }

  list(step = step_score, turn = turn_score)
}

standardize_vector <- function(x) {
  sdx <- stats::sd(x)
  if (!is.finite(sdx) || sdx <= 0) {
    return(rep(0, length(x)))
  }
  (x - mean(x)) / sdx
}

emission_seed_matrix <- function(case_data, style = 1L) {
  scores <- category_feature_scores(case_data)
  z_step <- standardize_vector(scores$step)
  z_turn <- standardize_vector(scores$turn)
  n_categories <- case_data$binning$n_categories

  if (style == 1L) {
    w1 <- exp(-1.4 * z_step + 0.4 * z_turn)
    w2 <- exp(1.4 * z_step - 0.4 * z_turn)
  } else if (style == 2L) {
    w1 <- exp(-1.0 * z_step + 0.8 * z_turn)
    w2 <- exp(1.0 * z_step - 0.8 * z_turn)
  } else if (style == 3L) {
    w1 <- exp(-1.8 * z_step + 0.2 * z_turn)
    w2 <- exp(1.8 * z_step - 0.2 * z_turn)
  } else {
    w1 <- rep(1, n_categories)
    w2 <- rep(1, n_categories)
  }

  out <- rbind(w1 / sum(w1), w2 / sum(w2))
  colnames(out) <- seq_len(n_categories)
  out
}

jitter_vector <- function(x, scale = 0.15) {
  x + stats::rnorm(length(x), mean = 0, sd = scale)
}

make_hmm_starts <- function(case_data) {
  n_categories <- case_data$binning$n_categories
  emission_seeds <- lapply(1:4, function(style) emission_seed_matrix(case_data, style = style))
  persist_values <- c(0.80, 0.90, 0.96, 0.85)
  starts <- vector("list", length(emission_seeds))

  for (ii in seq_along(emission_seeds)) {
    starts[[ii]] <- c(
      0,
      qlogis(persist_values[ii]),
      qlogis(persist_values[max(1, length(persist_values) - ii + 1)]),
      prob_matrix_to_logits(emission_seeds[[ii]])
    )
  }

  starts
}

make_hsmm_starts <- function(hmm_fit, n_categories) {
  hmm_transition <- hmm_fit$model$transition
  hmm_dwell_means <- c(
    1 / (1 - hmm_transition[1, 1]),
    1 / (1 - hmm_transition[2, 2])
  )
  base_mu <- safe_log(hmm_fit$model$mu[1] / hmm_fit$model$mu[2])
  emission_logits <- prob_matrix_to_logits(hmm_fit$model$emissions)

  size_grid <- list(c(2, 2), c(1.2, 1.2), c(4, 4), c(2, 4))
  mean_scales <- c(1.00, 0.75, 1.25, 1.50)
  starts <- vector("list", length(size_grid))

  for (ii in seq_along(size_grid)) {
    mean_vals <- pmax((hmm_dwell_means - 1) * mean_scales[ii], 0.2)
    starts[[ii]] <- c(
      base_mu,
      log(mean_vals[1]),
      log(size_grid[[ii]][1]),
      log(mean_vals[2]),
      log(size_grid[[ii]][2]),
      emission_logits
    )
  }

  starts
}

swap_hmm_parameter_vector <- function(par, n_categories) {
  emission_block <- n_categories - 1L
  c(
    -par[1],
    par[3],
    par[2],
    par[(4L + emission_block):(3L + 2L * emission_block)],
    par[4L:(3L + emission_block)]
  )
}

swap_hsmm_parameter_vector <- function(par, n_categories) {
  emission_block <- n_categories - 1L
  c(
    -par[1],
    par[4],
    par[5],
    par[2],
    par[3],
    par[(6L + emission_block):(5L + 2L * emission_block)],
    par[6L:(5L + emission_block)]
  )
}

align_hmm_parameter_vector <- function(par, n_categories, category_step_score) {
  model_par <- unpack_hmm_parameters(par, n_categories = n_categories)
  key <- state_order_key(model_par$emissions, category_step_score)
  if (key[1] <= key[2]) {
    par
  } else {
    swap_hmm_parameter_vector(par, n_categories = n_categories)
  }
}

align_hsmm_parameter_vector <- function(par, n_categories, category_step_score) {
  model_par <- unpack_hsmm_parameters(par, n_categories = n_categories)
  key <- state_order_key(model_par$emissions, category_step_score)
  if (key[1] <= key[2]) {
    par
  } else {
    swap_hsmm_parameter_vector(par, n_categories = n_categories)
  }
}

fit_hmm_case <- function(y, case_data, par_starts = NULL, maxit = 250L) {
  n_categories <- case_data$binning$n_categories
  starts <- par_starts %||% make_hmm_starts(case_data)
  objective <- function(par) negative_loglik_hmm(par, y = y, n_categories = n_categories)
  start_time <- proc.time()[["elapsed"]]
  fit <- fit_optim_model(
    par_starts = starts,
    objective = objective,
    method = "BFGS",
    control = list(maxit = maxit, reltol = 1e-10)
  )
  elapsed <- proc.time()[["elapsed"]] - start_time

  aligned_par <- align_hmm_parameter_vector(
    fit$par,
    n_categories = n_categories,
    category_step_score = category_feature_scores(case_data)$step
  )
  model_par <- unpack_hmm_parameters(aligned_par, n_categories = n_categories)
  model <- build_hmm_model(
    mu = model_par$mu,
    transition = model_par$transition,
    emissions = model_par$emissions
  )
  inference <- infer_hmm_model(model, y)
  viterbi <- viterbi_hmm_model(model, y)$macro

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

fit_hsmm_case <- function(y,
                          case_data,
                          r_max,
                          benchmark = FALSE,
                          par_starts,
                          maxit = 250L) {
  n_categories <- case_data$binning$n_categories
  objective <- function(par) negative_loglik_hsmm(
    par = par,
    y = y,
    n_categories = n_categories,
    r_max = r_max,
    exact = benchmark
  )

  start_time <- proc.time()[["elapsed"]]
  fit <- fit_optim_model(
    par_starts = par_starts,
    objective = objective,
    method = "BFGS",
    control = list(maxit = maxit, reltol = 1e-10)
  )
  elapsed <- proc.time()[["elapsed"]] - start_time

  aligned_par <- align_hsmm_parameter_vector(
    fit$par,
    n_categories = n_categories,
    category_step_score = category_feature_scores(case_data)$step
  )
  model_par <- unpack_hsmm_parameters(aligned_par, n_categories = n_categories)
  model <- build_augmented_model(
    mu = model_par$mu,
    q_mat = model_par$q,
    emissions = model_par$emissions,
    dwell_specs = model_par$dwell_specs,
    r_max = r_max,
    method = "glued",
    exact = benchmark
  )
  inference <- infer_augmented_model(model, y)
  viterbi <- viterbi_augmented_model(model, y)$macro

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

model_from_fit_for_length <- function(fit, y_length) {
  if (identical(fit$model_type, "hmm")) {
    build_hmm_model(
      mu = fit$model_par$mu,
      transition = fit$model_par$transition,
      emissions = fit$model_par$emissions
    )
  } else {
    build_augmented_model(
      mu = fit$model_par$mu,
      q_mat = fit$model_par$q,
      emissions = fit$model_par$emissions,
      dwell_specs = fit$model_par$dwell_specs,
      r_max = if (fit$benchmark) y_length else fit$r,
      method = "glued",
      exact = fit$benchmark
    )
  }
}

loglik_under_fit <- function(fit, y) {
  model <- model_from_fit_for_length(fit, y_length = length(y))
  if (identical(fit$model_type, "hmm")) {
    forward_pass_hmm(model, y)$loglik
  } else {
    forward_pass_aug(model, y)$loglik
  }
}

predictive_log_score_per_obs <- function(fit_train, full_y, train_length) {
  full_loglik <- loglik_under_fit(fit_train, full_y)
  train_loglik <- loglik_under_fit(fit_train, full_y[seq_len(train_length)])
  (full_loglik - train_loglik) / (length(full_y) - train_length)
}

occupancy_from_inference <- function(inference) {
  colMeans(inference$smooth_macro)
}

dwell_means_from_fit <- function(fit) {
  if (identical(fit$model_type, "hmm")) {
    c(
      1 / (1 - fit$model$transition[1, 1]),
      1 / (1 - fit$model$transition[2, 2])
    )
  } else if (fit$benchmark) {
    vapply(fit$model_par$dwell_specs, shifted_dwell_mean, numeric(1))
  } else {
    c(
      expected_dwell_under_model(fit$model, 1L),
      expected_dwell_under_model(fit$model, 2L)
    )
  }
}

local_tail_masses_from_fit <- function(fit) {
  if (identical(fit$model_type, "hmm")) {
    c(NA_real_, NA_real_)
  } else {
    vapply(seq_len(2L), function(ii) {
      shifted_dwell_tail(fit$model_par$dwell_specs[[ii]], fit$r)
    }, numeric(1))
  }
}

fit_summary_row <- function(fit, label, full_y = NULL, train_length = NULL) {
  occ <- occupancy_from_inference(fit$inference)
  dwell_mean <- dwell_means_from_fit(fit)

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
    elapsed_seconds = fit$elapsed,
    convergence = fit$convergence,
    stringsAsFactors = FALSE
  )
}

benchmark_relative_row <- function(label,
                                   r_value,
                                   benchmark_fit,
                                   comparison_fit,
                                   bound_horizons = c(24L, 72L, 168L, 336L)) {
  smooth_diff <- state_posterior_difference(
    benchmark_fit$inference$smooth_macro,
    comparison_fit$inference$smooth_macro
  )
  filter_diff <- state_posterior_difference(
    benchmark_fit$inference$filter_macro,
    comparison_fit$inference$filter_macro
  )
  benchmark_occ <- occupancy_from_inference(benchmark_fit$inference)
  comparison_occ <- occupancy_from_inference(comparison_fit$inference)
  benchmark_dwell <- dwell_means_from_fit(benchmark_fit)
  comparison_dwell <- dwell_means_from_fit(comparison_fit)
  tails <- local_tail_masses_from_fit(comparison_fit)

  out <- data.frame(
    model_label = label,
    r = r_value,
    state_size = if (identical(comparison_fit$model_type, "hmm")) {
      comparison_fit$model$k
    } else {
      comparison_fit$model$state_size
    },
    abs_loglik_gap_per_obs = abs(
      benchmark_fit$inference$loglik - comparison_fit$inference$loglik
    ) / nrow(benchmark_fit$inference$smooth_macro),
    mean_filter_tv = mean(filter_diff),
    max_filter_tv = max(filter_diff),
    mean_smooth_tv = mean(smooth_diff),
    max_smooth_tv = max(smooth_diff),
    decode_disagreement = mean(benchmark_fit$viterbi != comparison_fit$viterbi),
    occupancy_mae = mean(abs(benchmark_occ - comparison_occ)),
    dwell_mean_mae = mean(abs(benchmark_dwell - comparison_dwell)),
    elapsed_seconds = comparison_fit$elapsed,
    speedup_vs_benchmark = benchmark_fit$elapsed / max(comparison_fit$elapsed, 1e-8),
    delta_state1 = tails[1],
    delta_state2 = tails[2],
    delta_max = if (all(is.na(tails))) NA_real_ else max(tails),
    stringsAsFactors = FALSE
  )

  if (!identical(comparison_fit$model_type, "hmm")) {
    for (hh in bound_horizons) {
      out[[paste0("segment_bound_h", hh)]] <- segment_count_bound_value(
        model = comparison_fit$model,
        horizon = hh
      )
      out[[paste0("embedded_bound_h", hh)]] <- embedded_chain_bound_value(
        mu = comparison_fit$model$mu,
        q_mat = comparison_fit$model$q,
        delta = local_tail_masses_from_fit(comparison_fit),
        horizon = hh
      )
      out[[paste0("coarse_bound_h", hh)]] <- hh * max(local_tail_masses_from_fit(comparison_fit))
      out[[paste0("sharp_bound_h", hh)]] <- out[[paste0("segment_bound_h", hh)]]
      out[[paste0("union_bound_h", hh)]] <- out[[paste0("embedded_bound_h", hh)]]
    }
  }

  out
}

evaluate_fixed_truncation <- function(benchmark_fit, y, r_value) {
  model <- build_augmented_model(
    mu = benchmark_fit$model_par$mu,
    q_mat = benchmark_fit$model_par$q,
    emissions = benchmark_fit$model_par$emissions,
    dwell_specs = benchmark_fit$model_par$dwell_specs,
    r_max = r_value,
    method = "glued",
    exact = FALSE
  )
  start_time <- proc.time()[["elapsed"]]
  inference <- infer_augmented_model(model, y)
  viterbi <- viterbi_augmented_model(model, y)$macro
  elapsed <- proc.time()[["elapsed"]] - start_time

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

fit_truncation_grid <- function(y,
                                case_data,
                                r_grid,
                                initial_hsmm_fit,
                                benchmark = FALSE,
                                maxit = 220L) {
  out <- vector("list", length(r_grid))
  previous_par <- initial_hsmm_fit$par

  for (ii in seq_along(r_grid)) {
    start_list <- list(
      previous_par,
      initial_hsmm_fit$par,
      jitter_vector(previous_par, scale = 0.10),
      jitter_vector(initial_hsmm_fit$par, scale = 0.20)
    )

    out[[ii]] <- fit_hsmm_case(
      y = y,
      case_data = case_data,
      r_max = r_grid[ii],
      benchmark = benchmark,
      par_starts = start_list,
      maxit = maxit
    )
    previous_par <- out[[ii]]$par
  }

  names(out) <- paste0("R", r_grid)
  out
}

run_real_data_model_comparison <- function(case_data,
                                           r_grid = c(4L, 6L, 8L, 12L, 16L, 24L, 32L, 48L, 64L),
                                           holdout_size = case_data$metadata$test_observation_count,
                                           maxit_hmm = 250L,
                                           maxit_hsmm = 250L) {
  full_y <- case_data$analysis_data$category
  train_length <- length(full_y) - holdout_size
  train_y <- full_y[seq_len(train_length)]
  bound_horizons <- sort(unique(c(24L, 72L, holdout_size, 168L, 336L)))

  hmm_train <- fit_hmm_case(train_y, case_data = case_data, maxit = maxit_hmm)
  hmm_full_starts <- list(
    hmm_train$par,
    jitter_vector(hmm_train$par, scale = 0.10),
    jitter_vector(hmm_train$par, scale = 0.20)
  )
  hmm_full <- fit_hmm_case(
    full_y,
    case_data = case_data,
    par_starts = hmm_full_starts,
    maxit = maxit_hmm
  )

  hsmm_starts_train <- c(
    make_hsmm_starts(hmm_train, n_categories = case_data$binning$n_categories),
    list(jitter_vector(make_hsmm_starts(hmm_train, n_categories = case_data$binning$n_categories)[[1]], scale = 0.15))
  )
  benchmark_train <- fit_hsmm_case(
    y = train_y,
    case_data = case_data,
    r_max = length(train_y),
    benchmark = TRUE,
    par_starts = hsmm_starts_train,
    maxit = maxit_hsmm
  )

  hsmm_starts_full <- list(
    benchmark_train$par,
    jitter_vector(benchmark_train$par, scale = 0.10),
    make_hsmm_starts(hmm_full, n_categories = case_data$binning$n_categories)[[1]]
  )
  benchmark_full <- fit_hsmm_case(
    y = full_y,
    case_data = case_data,
    r_max = length(full_y),
    benchmark = TRUE,
    par_starts = hsmm_starts_full,
    maxit = maxit_hsmm
  )

  trunc_train <- fit_truncation_grid(
    y = train_y,
    case_data = case_data,
    r_grid = r_grid,
    initial_hsmm_fit = benchmark_train,
    benchmark = FALSE,
    maxit = maxit_hsmm
  )
  trunc_full <- fit_truncation_grid(
    y = full_y,
    case_data = case_data,
    r_grid = r_grid,
    initial_hsmm_fit = benchmark_full,
    benchmark = FALSE,
    maxit = maxit_hsmm
  )
  fixed_full <- lapply(r_grid, function(r_value) {
    evaluate_fixed_truncation(benchmark_fit = benchmark_full, y = full_y, r_value = r_value)
  })
  names(fixed_full) <- paste0("R", r_grid)

  model_summary <- do.call(rbind, list(
    fit_summary_row(hmm_full, label = "HMM", full_y = full_y, train_length = train_length),
    fit_summary_row(benchmark_full, label = "HSMM benchmark"),
    do.call(rbind, lapply(seq_along(r_grid), function(ii) {
      fit_summary_row(
        trunc_full[[ii]],
        label = paste0("Refit R=", r_grid[ii]),
        full_y = full_y,
        train_length = train_length
      )
    }))
  ))

  train_predictive <- do.call(rbind, list(
    data.frame(
      model_label = "HMM",
      model_type = "hmm",
      r = NA_integer_,
      predictive_log_score_per_obs = predictive_log_score_per_obs(
        hmm_train,
        full_y = full_y,
        train_length = train_length
      ),
      stringsAsFactors = FALSE
    ),
    data.frame(
      model_label = "HSMM benchmark",
      model_type = "hsmm",
      r = length(train_y),
      predictive_log_score_per_obs = predictive_log_score_per_obs(
        benchmark_train,
        full_y = full_y,
        train_length = train_length
      ),
      stringsAsFactors = FALSE
    ),
    do.call(rbind, lapply(seq_along(r_grid), function(ii) {
      data.frame(
        model_label = paste0("Refit R=", r_grid[ii]),
        model_type = "hsmm",
        r = r_grid[ii],
        predictive_log_score_per_obs = predictive_log_score_per_obs(
          trunc_train[[ii]],
          full_y = full_y,
          train_length = train_length
        ),
        stringsAsFactors = FALSE
      )
    }))
  ))

  fixed_relative <- do.call(rbind, lapply(seq_along(r_grid), function(ii) {
    benchmark_relative_row(
      label = paste0("Fixed R=", r_grid[ii]),
      r_value = r_grid[ii],
      benchmark_fit = benchmark_full,
      comparison_fit = fixed_full[[ii]],
      bound_horizons = bound_horizons
    )
  }))
  refit_relative <- do.call(rbind, lapply(seq_along(r_grid), function(ii) {
    benchmark_relative_row(
      label = paste0("Refit R=", r_grid[ii]),
      r_value = r_grid[ii],
      benchmark_fit = benchmark_full,
      comparison_fit = trunc_full[[ii]],
      bound_horizons = bound_horizons
    )
  }))
  hmm_relative <- benchmark_relative_row(
    label = "HMM",
    r_value = 1L,
    benchmark_fit = benchmark_full,
    comparison_fit = hmm_full
  )

  list(
    full_y = full_y,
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

recommended_r_from_bound <- function(fixed_relative,
                                     target_bound = 0.05,
                                     horizon = 168L) {
  field <- paste0("segment_bound_h", horizon)
  if (!field %in% names(fixed_relative)) {
    field <- paste0("sharp_bound_h", horizon)
  }
  subset <- fixed_relative[order(fixed_relative$r), , drop = FALSE]
  idx <- which(subset[[field]] <= target_bound)
  if (!length(idx)) {
    NA_integer_
  } else {
    subset$r[min(idx)]
  }
}

selected_probability_window <- function(case_data,
                                        fit_list,
                                        start_index = NULL,
                                        window_size = 96L,
                                        include_labels = c("HMM", "Recommended", "Benchmark")) {
  analysis <- case_data$analysis_data
  total_n <- nrow(analysis)

  if (is.null(start_index)) {
    start_index <- max(1L, total_n - window_size + 1L)
  }
  end_index <- min(total_n, start_index + window_size - 1L)

  keep <- analysis$obs_index >= start_index & analysis$obs_index <= end_index
  data.frame(
    obs_index = analysis$obs_index[keep],
    timestamp = analysis$timestamp[keep],
    HMM = fit_list$hmm_full$inference$smooth_macro[keep, 2],
    Recommended = fit_list$recommended_full$inference$smooth_macro[keep, 2],
    Benchmark = fit_list$benchmark_full$inference$smooth_macro[keep, 2],
    stringsAsFactors = FALSE
  )
}
