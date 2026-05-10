estimation_parameter_vector <- function(scenario) {
  dwell_param <- vapply(scenario$dwell, function(spec) {
    if (identical(spec$family, "shifted_poisson")) {
      spec$lambda
    } else if (identical(spec$family, "shifted_nbinom")) {
      spec$mu
    } else {
      stop("Estimation module is implemented for Poisson and negative-binomial dwell laws only")
    }
  }, numeric(1))

  c(dwell_param, scenario$emissions)
}

scenario_with_parameters <- function(template_scenario, par) {
  out <- template_scenario
  dwell_param <- pmax(par[1:2], 0.1)
  emissions <- pmin(pmax(par[3:4], 0.05), 0.95)

  if (template_scenario$family == "light") {
    out$dwell <- list(
      list(family = "shifted_poisson", lambda = dwell_param[1]),
      list(family = "shifted_poisson", lambda = dwell_param[2])
    )
  } else if (template_scenario$family == "heavy") {
    out$dwell <- list(
      list(
        family = "shifted_nbinom",
        size = template_scenario$dwell[[1]]$size,
        mu = dwell_param[1]
      ),
      list(
        family = "shifted_nbinom",
        size = template_scenario$dwell[[2]]$size,
        mu = dwell_param[2]
      )
    )
  } else {
    stop("Estimation module is implemented for light and heavy dwell scenarios only")
  }

  out$emissions <- emissions
  out
}

align_fit_to_order <- function(template_scenario, par) {
  if (template_scenario$k != 2L) {
    return(par)
  }

  if (par[3] <= par[4]) {
    par
  } else {
    c(par[2], par[1], par[4], par[3])
  }
}

negative_loglikelihood <- function(par, y, template_scenario, r_max, exact) {
  scenario_par <- scenario_with_parameters(template_scenario, par)
  model <- if (exact) {
    exact_model_for_horizon(scenario_par, length(y))
  } else {
    build_augmented_model(scenario_par, r_max = r_max, method = "glued")
  }

  value <- tryCatch(
    -forward_pass(model, y)$loglik,
    error = function(e) Inf
  )

  if (!is.finite(value)) {
    1e12
  } else {
    value
  }
}

fit_single_model <- function(y,
                             template_scenario,
                             exact = FALSE,
                             r_max = NULL,
                             starts,
                             maxit = 80L) {
  best <- NULL
  start_time <- proc.time()[["elapsed"]]

  for (start in starts) {
    fit <- tryCatch(
      optim(
        par = start,
        fn = negative_loglikelihood,
        y = y,
        template_scenario = template_scenario,
        r_max = r_max,
        exact = exact,
        method = "L-BFGS-B",
        lower = c(0.1, 0.1, 0.05, 0.05),
        upper = c(15, 15, 0.95, 0.95),
        control = list(maxit = maxit)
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

  elapsed <- proc.time()[["elapsed"]] - start_time

  if (is.null(best)) {
    stop("All optimization attempts failed")
  }

  par_aligned <- align_fit_to_order(template_scenario, best$par)
  fitted_scenario <- scenario_with_parameters(template_scenario, par_aligned)

  fitted_model <- if (exact) {
    exact_model_for_horizon(fitted_scenario, length(y))
  } else {
    build_augmented_model(fitted_scenario, r_max = r_max, method = "glued")
  }
  exact_model <- exact_model_for_horizon(fitted_scenario, length(y))

  inference <- infer_hsmm(fitted_model, y)
  exact_loglik_at_fit <- forward_pass(exact_model, y)$loglik
  viterbi <- viterbi_decode(fitted_model, y)$macro

  list(
    par = par_aligned,
    scenario = fitted_scenario,
    approximate_loglik = -best$value,
    exact_loglik = exact_loglik_at_fit,
    inference = inference,
    viterbi = viterbi,
    elapsed = elapsed,
    convergence = best$convergence,
    exact = exact,
    r = if (exact) length(y) else r_max
  )
}

recommended_truncation <- function(scenario, horizon, target_bound) {
  for (r in seq_len(horizon)) {
    model <- build_augmented_model(scenario, r_max = r, method = "glued")
    if (segment_count_bound_value(model, horizon) <= target_bound) {
      return(r)
    }
  }
  NA_integer_
}

practical_metrics_one <- function(scenario, y, hidden, r_max) {
  exact_model <- exact_model_for_horizon(scenario, length(y))

  exact_start <- proc.time()[["elapsed"]]
  exact_inference <- infer_hsmm(exact_model, y)
  exact_viterbi <- viterbi_decode(exact_model, y)$macro
  exact_time <- proc.time()[["elapsed"]] - exact_start

  approx_model <- build_augmented_model(scenario, r_max = r_max, method = "glued")
  approx_start <- proc.time()[["elapsed"]]
  approx_inference <- infer_hsmm(approx_model, y)
  approx_viterbi <- viterbi_decode(approx_model, y)$macro
  approx_time <- proc.time()[["elapsed"]] - approx_start

  filter_tv <- 0.5 * rowSums(abs(exact_inference$filter_macro - approx_inference$filter_macro))
  smooth_tv <- 0.5 * rowSums(abs(exact_inference$smooth_macro - approx_inference$smooth_macro))

  tibble::tibble(
    horizon = length(y),
    r = r_max,
    hidden_error_rate = mean(exact_viterbi != hidden),
    approx_hidden_error_rate = mean(approx_viterbi != hidden),
    decode_disagreement = mean(exact_viterbi != approx_viterbi),
    abs_loglik_gap_per_obs = abs(exact_inference$loglik - approx_inference$loglik) / length(y),
    mean_filter_tv = mean(filter_tv),
    mean_smooth_tv = mean(smooth_tv),
    max_filter_tv = max(filter_tv),
    max_smooth_tv = max(smooth_tv),
    exact_time = exact_time,
    approx_time = approx_time,
    speedup = exact_time / max(approx_time, 1e-6),
    segment_bound = segment_count_bound_value(approx_model, length(y)),
    embedded_bound = embedded_chain_bound_value(approx_model$mu, approx_model$q, approx_model$delta, length(y)),
    coarse_bound = length(y) * max(approx_model$delta)
  )
}

run_practical_module <- function(design) {
  set.seed(design$seeds$practical)
  scenarios <- design$scenarios[design$manuscript$practical]
  horizon <- design$practical$horizon
  replicates <- design$practical$replicates
  r_grid <- design$practical$r_grid

  purrr::imap_dfr(scenarios, function(scenario, scenario_id) {
    purrr::map_dfr(seq_len(replicates), function(rep_id) {
      sim <- simulate_hsmm(scenario, horizon = horizon)
      purrr::map_dfr(r_grid, function(r_max) {
        practical_metrics_one(
          scenario = scenario,
          y = sim$y,
          hidden = sim$hidden,
          r_max = r_max
        ) |>
          dplyr::mutate(
            scenario_id = scenario_id,
            scenario_label = scenario$label,
            family = scenario$family,
            persistence = scenario$persistence,
            overlap = scenario$overlap,
            replicate = rep_id
          )
      })
    })
  })
}

fit_metrics <- function(fit, benchmark_fit, true_scenario, hidden_true) {
  true_occ <- time_occupancy(true_scenario)
  fit_occ <- time_occupancy(fit$scenario)
  true_dwell <- vapply(true_scenario$dwell, dwell_mean, numeric(1))
  fit_dwell <- vapply(fit$scenario$dwell, dwell_mean, numeric(1))
  dwell_tv <- mean(mapply(
    dwell_tv_against_truth,
    true_scenario$dwell,
    fit$scenario$dwell
  ))

  tibble::tibble(
    dwell_mean_mae = mean(abs(true_dwell - fit_dwell)),
    dwell_mean_rel_error = mean(abs(true_dwell - fit_dwell) / pmax(true_dwell, 1e-8)),
    emission_mae = mean(abs(true_scenario$emissions - fit$scenario$emissions)),
    occupancy_mae = mean(abs(true_occ - fit_occ)),
    dwell_tv = dwell_tv,
    exact_loglik_loss = max(benchmark_fit$exact_loglik - fit$exact_loglik, 0),
    decode_disagreement_to_exact = mean(benchmark_fit$viterbi != fit$viterbi),
    decode_error_to_truth = mean(fit$viterbi != hidden_true),
    fit_time = fit$elapsed
  )
}

run_estimation_module <- function(design) {
  set.seed(design$seeds$estimation)
  scenarios <- design$scenarios[design$manuscript$estimation]
  sample_sizes <- design$estimation$sample_sizes
  replicates <- design$estimation$replicates
  r_grid <- design$estimation$r_grid
  base_starts <- design$estimation$starts
  maxit <- design$estimation$maxit
  target_bound <- design$rule_of_thumb$target_bound

  out <- list()
  idx <- 1L

  for (scenario_id in names(scenarios)) {
    scenario <- scenarios[[scenario_id]]

    for (n_obs in sample_sizes) {
      recommended_r <- recommended_truncation(
        scenario = scenario,
        horizon = n_obs,
        target_bound = target_bound
      )

      for (rep_id in seq_len(replicates)) {
        sim <- simulate_hsmm(scenario, horizon = n_obs)

        benchmark_fit <- fit_single_model(
          y = sim$y,
          template_scenario = scenario,
          exact = TRUE,
          starts = c(list(estimation_parameter_vector(scenario)), base_starts),
          maxit = maxit
        )

        approx_fits <- list()
        warm_start <- benchmark_fit$par

        for (r_max in r_grid) {
          fit <- fit_single_model(
            y = sim$y,
            template_scenario = scenario,
            exact = FALSE,
            r_max = r_max,
            starts = c(list(warm_start), list(estimation_parameter_vector(scenario)), base_starts),
            maxit = maxit
          )
          approx_fits[[as.character(r_max)]] <- fit
          warm_start <- fit$par
        }

        best_exact_loglik <- max(c(
          benchmark_fit$exact_loglik,
          vapply(approx_fits, function(x) x$exact_loglik, numeric(1))
        ))

        if (best_exact_loglik > benchmark_fit$exact_loglik + 1e-6) {
          refined_starts <- c(
            list(benchmark_fit$par),
            lapply(approx_fits, function(x) x$par),
            list(estimation_parameter_vector(scenario)),
            base_starts
          )

          benchmark_fit <- fit_single_model(
            y = sim$y,
            template_scenario = scenario,
            exact = TRUE,
            starts = refined_starts,
            maxit = max(maxit, 120L)
          )
        }

        out[[idx]] <- fit_metrics(
          fit = benchmark_fit,
          benchmark_fit = benchmark_fit,
          true_scenario = scenario,
          hidden_true = sim$hidden
        ) |>
          dplyr::mutate(
            scenario_id = scenario_id,
            scenario_label = scenario$label,
            family = scenario$family,
            persistence = scenario$persistence,
            overlap = scenario$overlap,
            n_obs = n_obs,
            replicate = rep_id,
            fit_type = "exact",
            r = n_obs,
            recommended_r = recommended_r
          )
        idx <- idx + 1L

        for (r_max in names(approx_fits)) {
          fit <- approx_fits[[r_max]]
          out[[idx]] <- fit_metrics(
            fit = fit,
            benchmark_fit = benchmark_fit,
            true_scenario = scenario,
            hidden_true = sim$hidden
          ) |>
            dplyr::mutate(
              scenario_id = scenario_id,
              scenario_label = scenario$label,
              family = scenario$family,
              persistence = scenario$persistence,
              overlap = scenario$overlap,
              n_obs = n_obs,
              replicate = rep_id,
              fit_type = "approximate",
              r = as.integer(r_max),
              recommended_r = recommended_r
            )
          idx <- idx + 1L
        }
      }
    }
  }

  dplyr::bind_rows(out)
}
