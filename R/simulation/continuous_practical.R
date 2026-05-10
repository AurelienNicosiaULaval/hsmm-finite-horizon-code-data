continuous_engine_env <- local({
  env <- new.env(parent = globalenv())
  project_root <- getOption("hsmm.project_root", normalizePath(getwd(), mustWork = TRUE))
  continuous_modeling_path <- file.path(project_root, "real_data", "R", "continuous_modeling.R")
  if (!file.exists(continuous_modeling_path)) {
    stop("Could not find real_data/R/continuous_modeling.R from project root: ", project_root)
  }
  sys.source(continuous_modeling_path, envir = env)
  env
})

continuous_emission_profile <- function(overlap) {
  overlap <- match.arg(overlap, choices = c("easy", "moderate", "hard"))

  if (overlap == "easy") {
    list(
      step_mean = c(0.08, 0.42),
      step_shape = c(3.5, 5.5),
      angle_mean = c(0.00, 0.00),
      angle_kappa = c(0.4, 4.0)
    )
  } else if (overlap == "moderate") {
    list(
      step_mean = c(0.11, 0.34),
      step_shape = c(3.0, 4.5),
      angle_mean = c(0.00, 0.00),
      angle_kappa = c(0.7, 2.6)
    )
  } else {
    list(
      step_mean = c(0.15, 0.28),
      step_shape = c(2.7, 3.5),
      angle_mean = c(0.00, 0.00),
      angle_kappa = c(0.9, 1.8)
    )
  }
}

continuous_scenario <- function(discrete_scenario) {
  list(
    id = discrete_scenario$id,
    label = discrete_scenario$label,
    family = discrete_scenario$family,
    persistence = discrete_scenario$persistence,
    overlap = discrete_scenario$overlap,
    mu = discrete_scenario$mu,
    q = discrete_scenario$q,
    dwell = discrete_scenario$dwell,
    emission_par = continuous_emission_profile(discrete_scenario$overlap)
  )
}

sample_continuous_dwell <- function(spec) {
  if (identical(spec$family, "shifted_poisson")) {
    1L + stats::rpois(1L, lambda = spec$lambda)
  } else if (identical(spec$family, "shifted_nbinom")) {
    1L + stats::rnbinom(1L, size = spec$size, mu = spec$mu)
  } else if (identical(spec$family, "shifted_geometric")) {
    1L + stats::rgeom(1L, prob = spec$prob)
  } else {
    stop("Unsupported dwell family: ", spec$family)
  }
}

sample_von_mises_angle <- function(mu, kappa) {
  circ <- circular::rvonmises(n = 1L, mu = circular::circular(mu), kappa = kappa)
  as.numeric(circ)
}

simulate_continuous_hsmm <- function(scenario, horizon) {
  hidden <- integer(horizon)
  current_state <- sample.int(length(scenario$mu), size = 1L, prob = scenario$mu)
  tt <- 1L

  while (tt <= horizon) {
    dwell <- sample_continuous_dwell(scenario$dwell[[current_state]])
    end_tt <- min(horizon, tt + dwell - 1L)
    hidden[tt:end_tt] <- current_state
    tt <- end_tt + 1L

    if (tt <= horizon) {
      current_state <- sample.int(length(scenario$mu), size = 1L, prob = scenario$q[current_state, ])
    }
  }

  emission <- scenario$emission_par
  step <- numeric(horizon)
  angle <- numeric(horizon)
  for (ii in seq_len(horizon)) {
    state <- hidden[ii]
    step[ii] <- stats::rgamma(
      n = 1L,
      shape = emission$step_shape[state],
      scale = emission$step_mean[state] / emission$step_shape[state]
    )
    angle[ii] <- sample_von_mises_angle(
      mu = emission$angle_mean[state],
      kappa = emission$angle_kappa[state]
    )
  }

  data.frame(
    obs_index = seq_len(horizon),
    step_km_adj = pmax(step, 1e-4),
    turning_angle = angle,
    stringsAsFactors = FALSE
  ) |>
    (\(obs_df) list(obs_df = obs_df, hidden = hidden))()
}

continuous_holdout_log_score <- function(model, obs_df, holdout_size, model_type = c("exact", "approx")) {
  model_type <- match.arg(model_type)
  train_length <- nrow(obs_df) - holdout_size
  if (model_type == "exact") {
    full <- continuous_engine_env$forward_pass_continuous_aug(model, obs_df)$loglik
    train <- continuous_engine_env$forward_pass_continuous_aug(model, obs_df[seq_len(train_length), , drop = FALSE])$loglik
  } else {
    full <- continuous_engine_env$forward_pass_continuous_aug(model, obs_df)$loglik
    train <- continuous_engine_env$forward_pass_continuous_aug(model, obs_df[seq_len(train_length), , drop = FALSE])$loglik
  }
  (full - train) / holdout_size
}

continuous_practical_metrics_one <- function(scenario, obs_df, hidden, r_max, holdout_size) {
  exact_model <- continuous_engine_env$build_continuous_augmented_model(
    mu = scenario$mu,
    q_mat = scenario$q,
    dwell_specs = scenario$dwell,
    emission_par = scenario$emission_par,
    r_max = nrow(obs_df),
    method = "glued",
    exact = TRUE
  )

  exact_start <- Sys.time()
  exact_inference <- continuous_engine_env$infer_continuous_augmented_model(exact_model, obs_df)
  exact_viterbi <- continuous_engine_env$viterbi_continuous_augmented_model(exact_model, obs_df)$macro
  exact_time <- as.numeric(difftime(Sys.time(), exact_start, units = "secs"))

  approx_model <- continuous_engine_env$build_continuous_augmented_model(
    mu = scenario$mu,
    q_mat = scenario$q,
    dwell_specs = scenario$dwell,
    emission_par = scenario$emission_par,
    r_max = r_max,
    method = "glued",
    exact = FALSE
  )
  approx_start <- Sys.time()
  approx_inference <- continuous_engine_env$infer_continuous_augmented_model(approx_model, obs_df)
  approx_viterbi <- continuous_engine_env$viterbi_continuous_augmented_model(approx_model, obs_df)$macro
  approx_time <- as.numeric(difftime(Sys.time(), approx_start, units = "secs"))

  filter_tv <- 0.5 * rowSums(abs(exact_inference$filter_macro - approx_inference$filter_macro))
  smooth_tv <- 0.5 * rowSums(abs(exact_inference$smooth_macro - approx_inference$smooth_macro))

  exact_pred <- continuous_holdout_log_score(exact_model, obs_df, holdout_size = holdout_size, model_type = "exact")
  approx_pred <- continuous_holdout_log_score(approx_model, obs_df, holdout_size = holdout_size, model_type = "approx")

  true_dwell <- vapply(scenario$dwell, continuous_engine_env$shifted_dwell_mean, numeric(1))
  approx_dwell <- c(
    continuous_engine_env$expected_dwell_under_continuous_model(approx_model, 1L),
    continuous_engine_env$expected_dwell_under_continuous_model(approx_model, 2L)
  )

  tibble::tibble(
    horizon = nrow(obs_df),
    holdout_size = holdout_size,
    r = r_max,
    hidden_error_rate = mean(exact_viterbi != hidden),
    approx_hidden_error_rate = mean(approx_viterbi != hidden),
    decode_disagreement = mean(exact_viterbi != approx_viterbi),
    abs_loglik_gap_per_obs = abs(exact_inference$loglik - approx_inference$loglik) / nrow(obs_df),
    abs_predictive_gap_per_obs = abs(exact_pred - approx_pred),
    mean_filter_tv = mean(filter_tv),
    mean_smooth_tv = mean(smooth_tv),
    max_filter_tv = max(filter_tv),
    max_smooth_tv = max(smooth_tv),
    dwell_mean_mae = mean(abs(true_dwell - approx_dwell)),
    dwell_mean_rel_error = mean(abs(true_dwell - approx_dwell) / pmax(true_dwell, 1e-8)),
    exact_time = exact_time,
    approx_time = approx_time,
    speedup = exact_time / max(approx_time, 1e-6),
    segment_bound = continuous_engine_env$segment_count_bound_value(approx_model, nrow(obs_df)),
    embedded_bound = continuous_engine_env$embedded_chain_bound_value(approx_model$mu, approx_model$q, approx_model$delta, nrow(obs_df)),
    coarse_bound = nrow(obs_df) * max(approx_model$delta),
    success_loglik = abs(exact_inference$loglik - approx_inference$loglik) / nrow(obs_df) <= 0.01,
    success_predictive = abs(exact_pred - approx_pred) <= 0.01,
    success_smoothing = mean(smooth_tv) <= 0.02,
    success_decoding = mean(exact_viterbi != approx_viterbi) <= 0.05,
    success_dwell = mean(abs(true_dwell - approx_dwell) / pmax(true_dwell, 1e-8)) <= 0.10
  )
}

run_continuous_practical_module <- function(design) {
  set.seed(design$seeds$continuous_practical)
  scenarios <- design$scenarios[design$manuscript$continuous_practical]
  horizon <- design$continuous_practical$horizon
  holdout_size <- design$continuous_practical$holdout_size
  replicates <- design$continuous_practical$replicates
  r_grid <- design$continuous_practical$r_grid

  purrr::imap_dfr(scenarios, function(scenario, scenario_id) {
    cont_scenario <- continuous_scenario(scenario)
    purrr::map_dfr(seq_len(replicates), function(rep_id) {
      sim <- simulate_continuous_hsmm(cont_scenario, horizon = horizon)
      purrr::map_dfr(r_grid, function(r_max) {
        continuous_practical_metrics_one(
          scenario = cont_scenario,
          obs_df = sim$obs_df,
          hidden = sim$hidden,
          r_max = r_max,
          holdout_size = holdout_size
        ) |>
          dplyr::mutate(
            scenario_id = scenario_id,
            scenario_label = cont_scenario$label,
            family = cont_scenario$family,
            persistence = cont_scenario$persistence,
            overlap = cont_scenario$overlap,
            replicate = rep_id
          )
      })
    })
  })
}
