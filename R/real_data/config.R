real_data_design <- function(quick = FALSE) {
  r_grid <- if (quick) {
    c(4L, 8L, 16L, 32L)
  } else {
    c(4L, 6L, 8L, 12L, 16L, 24L, 32L, 48L)
  }

  list(
    seed = 20260422L,
    animal_id = "Cilla",
    gap_range_minutes = c(50, 70),
    holdout_size = 36L,
    max_observations = 180L,
    zero_step_offset = 1e-4,
    r_grid = r_grid,
    k3_r_grid = c(8L, 16L, 24L, 32L),
    target_bound = 0.05
  )
}
