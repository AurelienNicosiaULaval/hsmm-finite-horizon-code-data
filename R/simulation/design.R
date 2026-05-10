binary_emission_profile <- function(k, overlap) {
  overlap <- match.arg(overlap, choices = c("easy", "moderate", "hard"))

  if (k == 2L) {
    switch(
      overlap,
      easy = c(0.15, 0.85),
      moderate = c(0.30, 0.70),
      hard = c(0.45, 0.55)
    )
  } else if (k == 3L) {
    switch(
      overlap,
      easy = c(0.10, 0.50, 0.90),
      moderate = c(0.25, 0.50, 0.75),
      hard = c(0.40, 0.50, 0.60)
    )
  } else {
    stop("Unsupported number of macro-states: ", k)
  }
}

dwell_specs_for <- function(k, family, persistence) {
  family <- match.arg(family, choices = c("finite", "light", "heavy"))
  persistence <- match.arg(persistence, choices = c("moderate", "long"))

  if (k == 2L) {
    if (family == "finite" && persistence == "moderate") {
      return(list(
        list(family = "shifted_binomial", size = 5, prob = 0.50),
        list(family = "shifted_binomial", size = 6, prob = 0.45)
      ))
    }
    if (family == "finite" && persistence == "long") {
      return(list(
        list(family = "shifted_binomial", size = 9, prob = 0.55),
        list(family = "shifted_binomial", size = 10, prob = 0.50)
      ))
    }
    if (family == "light" && persistence == "moderate") {
      return(list(
        list(family = "shifted_poisson", lambda = 2.5),
        list(family = "shifted_poisson", lambda = 3.5)
      ))
    }
    if (family == "light" && persistence == "long") {
      return(list(
        list(family = "shifted_poisson", lambda = 5.5),
        list(family = "shifted_poisson", lambda = 6.5)
      ))
    }
    if (family == "heavy" && persistence == "moderate") {
      return(list(
        list(family = "shifted_nbinom", size = 2.0, mu = 2.5),
        list(family = "shifted_nbinom", size = 2.5, mu = 3.5)
      ))
    }
    if (family == "heavy" && persistence == "long") {
      return(list(
        list(family = "shifted_nbinom", size = 2.0, mu = 5.5),
        list(family = "shifted_nbinom", size = 2.5, mu = 6.5)
      ))
    }
  }

  if (k == 3L) {
    if (family == "finite" && persistence == "moderate") {
      return(list(
        list(family = "shifted_binomial", size = 5, prob = 0.45),
        list(family = "shifted_binomial", size = 6, prob = 0.50),
        list(family = "shifted_binomial", size = 7, prob = 0.45)
      ))
    }
    if (family == "finite" && persistence == "long") {
      return(list(
        list(family = "shifted_binomial", size = 9, prob = 0.50),
        list(family = "shifted_binomial", size = 10, prob = 0.55),
        list(family = "shifted_binomial", size = 11, prob = 0.50)
      ))
    }
    if (family == "light" && persistence == "moderate") {
      return(list(
        list(family = "shifted_poisson", lambda = 2.0),
        list(family = "shifted_poisson", lambda = 3.0),
        list(family = "shifted_poisson", lambda = 4.0)
      ))
    }
    if (family == "light" && persistence == "long") {
      return(list(
        list(family = "shifted_poisson", lambda = 5.0),
        list(family = "shifted_poisson", lambda = 6.0),
        list(family = "shifted_poisson", lambda = 7.0)
      ))
    }
    if (family == "heavy" && persistence == "moderate") {
      return(list(
        list(family = "shifted_nbinom", size = 2.0, mu = 2.5),
        list(family = "shifted_nbinom", size = 2.5, mu = 3.5),
        list(family = "shifted_nbinom", size = 3.0, mu = 4.5)
      ))
    }
    if (family == "heavy" && persistence == "long") {
      return(list(
        list(family = "shifted_nbinom", size = 2.0, mu = 5.0),
        list(family = "shifted_nbinom", size = 2.5, mu = 6.0),
        list(family = "shifted_nbinom", size = 3.0, mu = 7.0)
      ))
    }
  }

  stop("Unsupported design combination")
}

embedded_chain_for <- function(k) {
  if (k == 2L) {
    matrix(c(0, 1, 1, 0), nrow = 2, byrow = TRUE)
  } else if (k == 3L) {
    matrix(
      c(
        0.00, 0.65, 0.35,
        0.40, 0.00, 0.60,
        0.55, 0.45, 0.00
      ),
      nrow = 3,
      byrow = TRUE
    )
  } else {
    stop("Unsupported number of macro-states: ", k)
  }
}

make_scenario <- function(k, family, persistence, overlap) {
  q_mat <- embedded_chain_for(k)
  mu <- if (k == 2L) c(0.5, 0.5) else stationary_distribution(q_mat)

  id <- paste(family, paste0("K", k), persistence, overlap, sep = "_")
  label <- paste(
    if (family == "finite") "Finite support" else if (family == "light") "Light tail" else "Heavier tail",
    paste0("(K = ", k, ", ", persistence, " dwell, ", overlap, " overlap)")
  )

  list(
    id = id,
    label = label,
    k = as.integer(k),
    family = family,
    persistence = persistence,
    overlap = overlap,
    q = q_mat,
    mu = mu,
    dwell = dwell_specs_for(k, family, persistence),
    emissions = binary_emission_profile(k, overlap)
  )
}

build_scenario_catalog <- function() {
  scenarios <- list()
  for (k in c(2L, 3L)) {
    for (family in c("finite", "light", "heavy")) {
      for (persistence in c("moderate", "long")) {
        for (overlap in c("easy", "moderate", "hard")) {
          scn <- make_scenario(
            k = k,
            family = family,
            persistence = persistence,
            overlap = overlap
          )
          scenarios[[scn$id]] <- scn
        }
      }
    }
  }
  scenarios
}

simulation_design <- function() {
  scenarios <- build_scenario_catalog()

  list(
    seeds = list(
      practical = 20260420L,
      estimation = 20260421L,
      continuous_practical = 20260422L
    ),
    scenarios = scenarios,
    manuscript = list(
      bound_tracking = c(
        "finite_K2_moderate_moderate",
        "light_K2_moderate_moderate",
        "heavy_K2_long_moderate",
        "light_K3_moderate_moderate"
      ),
      practical = c(
        "light_K2_moderate_easy",
        "light_K2_moderate_moderate",
        "light_K2_moderate_hard",
        "heavy_K2_long_easy",
        "heavy_K2_long_moderate",
        "heavy_K2_long_hard"
      ),
      continuous_practical = c(
        "light_K2_moderate_easy",
        "light_K2_moderate_moderate",
        "light_K2_moderate_hard",
        "heavy_K2_long_easy",
        "heavy_K2_long_moderate",
        "heavy_K2_long_hard"
      ),
      estimation = c(
        "light_K2_moderate_moderate",
        "heavy_K2_long_hard"
      )
    ),
    exact_error = list(
      approx_methods = c("glued", "normalized"),
      horizons_by_k = list(
        `2` = 2:12,
        `3` = 2:10
      ),
      figure_r = c(
        finite_K2_moderate_moderate = 5L,
        light_K2_moderate_moderate = 6L,
        heavy_K2_long_moderate = 8L,
        light_K3_moderate_moderate = 6L
      ),
      truncation_grid = c(4L, 5L, 6L, 8L, 10L, 12L)
    ),
    practical = list(
      horizon = 120L,
      replicates = 80L,
      r_grid = c(4L, 6L, 8L, 10L, 12L, 15L, 20L, 25L)
    ),
    continuous_practical = list(
      horizon = 120L,
      holdout_size = 40L,
      replicates = 60L,
      r_grid = c(4L, 6L, 8L, 10L, 12L, 15L, 20L, 25L)
    ),
    estimation = list(
      sample_sizes = c(100L, 160L),
      replicates = 24L,
      r_grid = c(4L, 6L, 8L, 10L, 12L, 15L, 20L),
      starts = list(
        c(2.0, 4.0, 0.25, 0.75),
        c(3.0, 5.0, 0.35, 0.65),
        c(1.5, 6.0, 0.20, 0.80)
      ),
      maxit = 60L
    ),
    rule_of_thumb = list(
      target_bound = 0.05
    )
  )
}
