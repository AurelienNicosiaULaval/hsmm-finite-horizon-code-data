enumerate_state_sequences <- function(k, horizon) {
  n_seq <- k^horizon
  idx <- 0:(n_seq - 1L)
  out <- matrix(0L, nrow = n_seq, ncol = horizon)

  for (tt in seq(from = horizon, to = 1L, by = -1L)) {
    out[, tt] <- (idx %% k) + 1L
    idx <- idx %/% k
  }

  out
}

enumerate_binary_sequences <- function(horizon) {
  n_seq <- 2^horizon
  idx <- 0:(n_seq - 1L)
  out <- matrix(0L, nrow = n_seq, ncol = horizon)

  for (tt in seq(from = horizon, to = 1L, by = -1L)) {
    out[, tt] <- idx %% 2L
    idx <- idx %/% 2L
  }

  out
}

run_decomposition <- function(path) {
  ends <- c(which(diff(path) != 0L), length(path))
  starts <- c(1L, head(ends, -1L) + 1L)
  list(
    state = path[starts],
    length = ends - starts + 1L
  )
}

macro_path_probability <- function(path, model) {
  runs <- run_decomposition(path)
  states <- runs$state
  lengths <- runs$length
  n_runs <- length(states)

  prob <- model$mu[states[1]]

  if (n_runs > 1L) {
    for (rr in seq_len(n_runs - 1L)) {
      state <- states[rr]
      run_length <- lengths[rr]
      if (run_length > model$r[state]) {
        return(0)
      }
      prob <- prob *
        model$pmf[[state]][run_length] *
        model$q[state, states[rr + 1L]]
    }
  }

  last_state <- states[n_runs]
  last_length <- lengths[n_runs]
  if (last_length > model$r[last_state]) {
    return(0)
  }

  prob * model$survival[[last_state]][last_length]
}

hidden_tv_exact <- function(scenario, approx_model, horizon) {
  exact_model <- exact_model_for_horizon(scenario, horizon)
  paths <- enumerate_state_sequences(scenario$k, horizon)

  exact_prob <- apply(paths, 1L, macro_path_probability, model = exact_model)
  approx_prob <- apply(paths, 1L, macro_path_probability, model = approx_model)

  0.5 * sum(abs(exact_prob - approx_prob))
}

observed_tv_exact <- function(scenario, approx_model, horizon) {
  exact_model <- exact_model_for_horizon(scenario, horizon)
  y_mat <- enumerate_binary_sequences(horizon)

  exact_prob <- apply(y_mat, 1L, function(y) exp(forward_pass(exact_model, y)$loglik))
  approx_prob <- apply(y_mat, 1L, function(y) exp(forward_pass(approx_model, y)$loglik))

  0.5 * sum(abs(exact_prob - approx_prob))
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

bound_summary <- function(model, horizon) {
  delta <- model$delta
  tibble::tibble(
    segment_bound = segment_count_bound_value(model, horizon),
    embedded_bound = embedded_chain_bound_value(model$mu, model$q, delta, horizon),
    coarse_bound = horizon * max(delta)
  )
}

bound_tracking_results <- function(scenario, r_value, method = "glued") {
  horizons <- if (scenario$k == 2L) 2:12 else 2:10

  purrr::map_dfr(horizons, function(horizon) {
    approx_model <- build_augmented_model(
      scenario = scenario,
      r_max = r_value,
      method = method
    )
    bounds <- bound_summary(approx_model, horizon)
    tibble::tibble(
      scenario_id = scenario$id,
      scenario_label = scenario$label,
      family = scenario$family,
      persistence = scenario$persistence,
      overlap = scenario$overlap,
      k = scenario$k,
      method = method,
      r = r_value,
      horizon = horizon,
      hidden_tv = hidden_tv_exact(scenario, approx_model, horizon),
      observed_tv = observed_tv_exact(scenario, approx_model, horizon),
      delta_max = max(approx_model$delta)
    ) |>
      dplyr::bind_cols(bounds)
  })
}

exact_error_grid <- function(design) {
  scenarios <- design$scenarios
  selected <- design$manuscript$bound_tracking
  trunc_grid <- design$exact_error$truncation_grid
  methods <- design$exact_error$approx_methods

  purrr::map_dfr(selected, function(id) {
    scenario <- scenarios[[id]]
    purrr::map_dfr(methods, function(method) {
      purrr::map_dfr(trunc_grid, function(r_value) {
        horizons <- if (scenario$k == 2L) 2:12 else 2:10
        purrr::map_dfr(horizons, function(horizon) {
          approx_model <- build_augmented_model(
            scenario = scenario,
            r_max = r_value,
            method = method
          )
          bounds <- bound_summary(approx_model, horizon)
          tibble::tibble(
            scenario_id = scenario$id,
            scenario_label = scenario$label,
            family = scenario$family,
            persistence = scenario$persistence,
            overlap = scenario$overlap,
            k = scenario$k,
            method = method,
            r = r_value,
            horizon = horizon,
            hidden_tv = hidden_tv_exact(scenario, approx_model, horizon),
            observed_tv = observed_tv_exact(scenario, approx_model, horizon),
            delta_max = max(approx_model$delta)
          ) |>
            dplyr::bind_cols(bounds)
        })
      })
    })
  })
}
