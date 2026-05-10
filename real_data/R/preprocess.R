wrap_angle <- function(x) {
  atan2(sin(x), cos(x))
}

longest_regular_block <- function(track_df, gap_range = c(50, 70)) {
  if (length(gap_range) != 2L || gap_range[1] >= gap_range[2]) {
    stop("gap_range must contain two increasing values")
  }

  ordered <- track_df[order(track_df$timestamp), , drop = FALSE]
  delta_minutes <- c(NA_real_, diff(as.numeric(ordered$timestamp)) / 60)
  keep <- is.na(delta_minutes) |
    (delta_minutes >= gap_range[1] & delta_minutes <= gap_range[2])

  runs <- rle(keep)
  run_end <- cumsum(runs$lengths)
  run_start <- run_end - runs$lengths + 1L
  keep_idx <- which(runs$values)

  if (!length(keep_idx)) {
    stop("No regular block found in the selected track")
  }

  best <- keep_idx[which.max(runs$lengths[keep_idx])]
  start_idx <- run_start[best]
  end_idx <- run_end[best]
  block <- ordered[start_idx:end_idx, , drop = FALSE]
  block$delta_minutes <- c(NA_real_, diff(as.numeric(block$timestamp)) / 60)

  list(
    block = block,
    start_idx = start_idx,
    end_idx = end_idx,
    length = nrow(block),
    start_time = block$timestamp[1],
    end_time = block$timestamp[nrow(block)],
    proportion_regular = mean(
      is.na(block$delta_minutes) |
        (block$delta_minutes >= gap_range[1] & block$delta_minutes <= gap_range[2])
    )
  )
}

compute_movement_features <- function(block_df) {
  if (nrow(block_df) < 3L) {
    stop("At least three fixes are required to compute turning angles")
  }

  dx <- diff(block_df$x)
  dy <- diff(block_df$y)
  step_km <- sqrt(dx^2 + dy^2) / 1000
  heading <- atan2(dy, dx)
  turning_angle <- wrap_angle(diff(heading))

  data.frame(
    obs_index = seq_along(turning_angle),
    timestamp = block_df$timestamp[-c(1L, 2L)],
    x = block_df$x[-c(1L, 2L)],
    y = block_df$y[-c(1L, 2L)],
    longitude = block_df$longitude[-c(1L, 2L)],
    latitude = block_df$latitude[-c(1L, 2L)],
    step_km = step_km[-1L],
    turning_angle = turning_angle,
    abs_turn = abs(turning_angle),
    stringsAsFactors = FALSE
  )
}

safe_quantile_breaks <- function(x, probs, digits = 8L) {
  breaks <- as.numeric(quantile(x, probs = probs, na.rm = TRUE, names = FALSE))
  breaks <- round(breaks, digits = digits)

  if (length(unique(breaks)) != length(breaks)) {
    breaks <- pretty(range(x, na.rm = TRUE), n = length(probs) - 1L)
  }

  if (breaks[1] > min(x, na.rm = TRUE)) {
    breaks[1] <- min(x, na.rm = TRUE)
  }
  if (breaks[length(breaks)] < max(x, na.rm = TRUE)) {
    breaks[length(breaks)] <- max(x, na.rm = TRUE)
  }

  if (length(unique(breaks)) != length(breaks)) {
    stop("Could not construct strictly increasing bin boundaries")
  }

  breaks
}

categorize_feature <- function(x, breaks) {
  as.integer(cut(
    x,
    breaks = breaks,
    include.lowest = TRUE,
    right = TRUE,
    labels = FALSE
  ))
}

joint_category_index <- function(step_bin, turn_bin, n_turn_bins) {
  (step_bin - 1L) * n_turn_bins + turn_bin
}

joint_category_labels <- function(n_step_bins, n_turn_bins) {
  out <- character(n_step_bins * n_turn_bins)
  idx <- 1L
  for (ii in seq_len(n_step_bins)) {
    for (jj in seq_len(n_turn_bins)) {
      out[idx] <- paste0("step", ii, "_turn", jj)
      idx <- idx + 1L
    }
  }
  out
}

prepare_buffalo_case <- function(animal_id = "Cilla",
                                 gap_range = c(50, 70),
                                 holdout_size = 168L,
                                 max_observations = NULL,
                                 zero_step_offset = 1e-4,
                                 step_probs = c(0, 1 / 3, 2 / 3, 1),
                                 turn_probs = c(0, 1 / 3, 2 / 3, 1)) {
  if (!requireNamespace("ctmm", quietly = TRUE)) {
    stop("Package 'ctmm' is required for the buffalo case study")
  }

  data("buffalo", package = "ctmm")
  if (!animal_id %in% names(buffalo)) {
    stop("Unknown buffalo identifier: ", animal_id)
  }

  raw_track <- as.data.frame(buffalo[[animal_id]])
  raw_track <- raw_track[order(raw_track$timestamp), c(
    "timestamp",
    "longitude",
    "latitude",
    "x",
    "y"
  )]

  selected <- longest_regular_block(raw_track, gap_range = gap_range)
  analysis_data <- compute_movement_features(selected$block)
  analysis_data$step_km_adj <- pmax(analysis_data$step_km, zero_step_offset)
  analysis_data_full <- analysis_data

  if (!is.null(max_observations)) {
    max_observations <- as.integer(max_observations)
    if (max_observations < 50L) {
      stop("max_observations must be at least 50 when provided")
    }
    if (max_observations > nrow(analysis_data)) {
      stop("max_observations exceeds the available analysis sequence length")
    }
    analysis_data <- analysis_data[seq_len(max_observations), , drop = FALSE]
  }

  if (holdout_size >= nrow(analysis_data)) {
    stop("holdout_size must be smaller than the number of analysis observations")
  }

  train_end <- nrow(analysis_data) - holdout_size
  step_breaks <- safe_quantile_breaks(
    analysis_data$step_km[seq_len(train_end)],
    probs = step_probs
  )
  turn_breaks <- safe_quantile_breaks(
    analysis_data$abs_turn[seq_len(train_end)],
    probs = turn_probs
  )
  step_breaks[1] <- min(analysis_data$step_km)
  step_breaks[length(step_breaks)] <- max(analysis_data$step_km)
  turn_breaks[1] <- min(analysis_data$abs_turn)
  turn_breaks[length(turn_breaks)] <- max(analysis_data$abs_turn)

  analysis_data$step_bin <- categorize_feature(analysis_data$step_km, step_breaks)
  analysis_data$turn_bin <- categorize_feature(analysis_data$abs_turn, turn_breaks)
  analysis_data$category <- joint_category_index(
    analysis_data$step_bin,
    analysis_data$turn_bin,
    n_turn_bins = length(turn_breaks) - 1L
  )
  analysis_data$category_label <- joint_category_labels(
    n_step_bins = length(step_breaks) - 1L,
    n_turn_bins = length(turn_breaks) - 1L
  )[analysis_data$category]
  analysis_data$set <- ifelse(
    analysis_data$obs_index <= train_end,
    "train",
    "test"
  )

  list(
    metadata = list(
      source = "ctmm::buffalo",
      animal_id = animal_id,
      gap_range_minutes = gap_range,
      selected_fix_count = selected$length,
      selected_start_time = selected$start_time,
      selected_end_time = selected$end_time,
      selected_proportion_regular = selected$proportion_regular,
      analysis_start_time = analysis_data$timestamp[1],
      analysis_end_time = analysis_data$timestamp[nrow(analysis_data)],
      analysis_observation_count = nrow(analysis_data),
      full_observation_count = nrow(analysis_data_full),
      training_observation_count = train_end,
      test_observation_count = holdout_size,
      zero_step_count = sum(analysis_data_full$step_km <= 0),
      zero_step_offset = zero_step_offset
    ),
    raw_track = raw_track,
    selected_block = selected$block,
    analysis_data_full = analysis_data_full,
    analysis_data = analysis_data,
    binning = list(
      step_breaks = step_breaks,
      turn_breaks = turn_breaks,
      n_categories = max(analysis_data$category),
      category_labels = joint_category_labels(
        n_step_bins = length(step_breaks) - 1L,
        n_turn_bins = length(turn_breaks) - 1L
      )
    )
  )
}
