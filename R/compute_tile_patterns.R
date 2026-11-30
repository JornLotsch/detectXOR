#' Tile levels of the 3x3 grid (row-wise from upper left)
#' @noRd
TILE_LEVELS <- c(
  "Upper Left", "Upper Mid", "Upper Right",
  "Mid Left", "Center", "Mid Right",
  "Lower Left", "Lower Mid", "Lower Right"
)

#' Critical tiles of the two XOR manifestations
#'
#' Within each pattern, the first two tiles share one XOR parity (expected to be
#' populated by one class) and the last two tiles share the opposite parity
#' (expected to be populated by the other class).
#' @noRd
XOR_PATTERNS <- list(
  default = c("Lower Left", "Upper Right", "Upper Left", "Lower Right"),
  rotated = c("Mid Left", "Mid Right", "Upper Mid", "Lower Mid")
)

#' Assign 3x3 tiles to data points based on two variables
#' @noRd
assign_3x3_tiles <- function(data, var1_name, var2_name, split_method = "range",
                             split_quantiles = c(1/3, 2/3)) {
  # Input validation
  if (!is.data.frame(data) || nrow(data) == 0) {
    stop("'data' must be a non-empty data frame", call. = FALSE)
  }
  if (!all(c(var1_name, var2_name) %in% names(data))) {
    stop("Variables '", var1_name, "' and '", var2_name, "' must exist in data", call. = FALSE)
  }
  if (!split_method %in% c("quantile", "range")) {
    stop("'split_method' must be either 'quantile' or 'range'", call. = FALSE)
  }

  # Get variable vectors
  var1_values <- data[[var1_name]]
  var2_values <- data[[var2_name]]

  # Check for sufficient variation
  if (length(unique(var1_values[!is.na(var1_values)])) < 2) {
    warning("Variable '", var1_name, "' has insufficient variation for tile assignment", call. = FALSE)
  }
  if (length(unique(var2_values[!is.na(var2_values)])) < 2) {
    warning("Variable '", var2_name, "' has insufficient variation for tile assignment", call. = FALSE)
  }

  # Determine split points (the data are already preprocessed, i.e., winsorized
  # if requested, so no further winsorization here)
  x_limits <- tile_cutpoints(var1_values, split_method, split_quantiles, winsorize = FALSE)
  y_limits <- tile_cutpoints(var2_values, split_method, split_quantiles, winsorize = FALSE)

  # Internal function for flexible group assignment: if no values fall strictly
  # between the limits (e.g., binary data), values at the upper limit are "high"
  assign_flex_groups <- function(values, limits, labels) {
    breaks <- c(-Inf, limits, Inf)
    groups <- cut(values, breaks = breaks, labels = labels, include.lowest = TRUE)
    if (!any(values > limits[1] & values < limits[2], na.rm = TRUE) &&
        any(values == limits[2], na.rm = TRUE) &&
        !any(values > limits[2], na.rm = TRUE)) {
      groups[which(values == limits[2])] <- labels[length(labels)]
      groups <- factor(groups, levels = labels)
    }
    return(groups)
  }

  # Create group assignments
  x_group <- assign_flex_groups(var1_values, x_limits, c("Left", "Mid", "Right"))
  y_group <- assign_flex_groups(var2_values, y_limits, c("Lower", "Mid", "Upper"))

  tiles <- factor(map_coordinates_to_tile(x_group, y_group), levels = TILE_LEVELS)

  # Keep the partitioning box and cutpoints, required for the tile areas
  attr(tiles, "x_breaks") <- unname(c(min(var1_values, na.rm = TRUE), x_limits, max(var1_values, na.rm = TRUE)))
  attr(tiles, "y_breaks") <- unname(c(min(var2_values, na.rm = TRUE), y_limits, max(var2_values, na.rm = TRUE)))
  tiles
}

#' Reference share of the diagnostic tiles of an XOR manifestation
#'
#' Expected share of observations in the diagnostic tiles if the observations
#' were spread uniformly over the plane before winsorization. The partitioning
#' box spans the range of the (preprocessed) values of each variable and is
#' divided at the cutpoints into three intervals per axis. Without
#' winsorization, the expected share of an interval is its share of the range,
#' so that for equal-width range partitioning each tile covers 1/9 of the box and
#' the diagnostic tiles of either manifestation 4/9. Winsorization moves the
#' observations outside the winsorization limits onto the bounds of the box, so
#' that the outer intervals additionally receive the clipped tail masses
#' (\code{tail_mass}); e.g., 0.35, 0.30, 0.35 for equal-width thirds and
#' winsorization at the 5th and 95th percentiles (diagnostic share 0.49 for the
#' default and 0.42 for the rotated manifestation). For quantile partitioning,
#' the expected shares follow from the interval widths in the same way.
#' @param x_breaks,y_breaks Numeric vectors of length 4: minimum, two cutpoints, maximum.
#' @param pattern Character, "default" or "rotated".
#' @param tail_mass Numeric vector of length 2: proportions of observations
#'   moved onto the lower and upper bound by winsorization (c(0, 0) without
#'   winsorization).
#' @return Expected share in [0, 1], or NA if any interval has zero or undefined
#'   width (e.g., discrete variables with cutpoints at observed values).
#' @noRd
diagnostic_area_share <- function(x_breaks, y_breaks, pattern, tail_mass = c(0, 0)) {
  wx <- diff(x_breaks)
  wy <- diff(y_breaks)
  if (length(wx) != 3 || length(wy) != 3 || any(!is.finite(c(wx, wy))) || any(c(wx, wy) <= 0)) {
    return(NA_real_)
  }
  interval_mass <- function(w) {
    m <- w / sum(w) * (1 - sum(tail_mass))
    m[1] <- m[1] + tail_mass[1]
    m[3] <- m[3] + tail_mass[2]
    m
  }
  # Expected share of each tile, in the order of TILE_LEVELS (rows from upper to lower)
  shares <- as.vector(t(outer(rev(interval_mass(wy)), interval_mass(wx))))
  names(shares) <- TILE_LEVELS
  sum(shares[XOR_PATTERNS[[pattern]]])
}

#' Diagnostic-tile occupancy test
#'
#' Tests whether the diagnostic tiles of the selected manifestation contain more
#' observations than expected if the observations were spread uniformly over the
#' plane (\code{diagnostic_area_share}), using a one-sided exact binomial test.
#' @param tiles Factor of tile assignments with attributes \code{x_breaks} and
#'   \code{y_breaks} (output of \code{assign_3x3_tiles}).
#' @param pattern Character, "default" or "rotated".
#' @param tail_mass Proportions of observations moved onto the bounds by winsorization.
#' @return List with the observed share, the expected share, and the
#'   p-value (NA if the expected share is undefined).
#' @noRd
diagnostic_occupancy_test <- function(tiles, pattern, tail_mass = c(0, 0)) {
  ok <- !is.na(tiles)
  n <- sum(ok)
  n_diag <- sum(tiles[ok] %in% XOR_PATTERNS[[pattern]])
  expected <- diagnostic_area_share(attr(tiles, "x_breaks"), attr(tiles, "y_breaks"), pattern, tail_mass)
  p_value <- if (is.na(expected) || n == 0) {
    NA_real_
  } else {
    stats::pbinom(n_diag - 1, n, expected, lower.tail = FALSE)
  }
  list(
    occupancy_share = if (n > 0) n_diag / n else NA_real_,
    occupancy_expected = expected,
    occupancy_p_value = p_value
  )
}


#' Tile cutpoints of one variable, as used by detect_xor()
#'
#' Computes the two cutpoints of the 3 x 3 grid for one variable: optional
#' winsorization at the quantiles \code{winsor_limits} (as in the preprocessing
#' of \code{detect_xor()} with \code{extreme_handling = "winsorize"}), followed
#' by range-based or quantile-based splitting. Cutpoints are equivariant under
#' linear transformations, so they can be computed on standardized or raw values.
#' Used by the tile assignment and by the reference lines of the plots, so that
#' both use identical boundaries.
#' @param x Numeric vector.
#' @param split_method "range" or "quantile".
#' @param split_quantiles Positions of the cutpoints (range fractions or quantiles).
#' @param winsor_limits Lower and upper winsorization quantiles.
#' @param winsorize Logical; whether to winsorize before splitting.
#' @return Numeric vector of length 2.
#' @noRd
tile_cutpoints <- function(x, split_method = "range", split_quantiles = c(1/3, 2/3),
                           winsor_limits = c(0.05, 0.95), winsorize = TRUE) {
  if (winsorize) {
    lims <- stats::quantile(x, probs = winsor_limits, na.rm = TRUE, names = FALSE)
    x <- pmin(pmax(x, lims[1]), lims[2])
  }
  if (split_method == "quantile") {
    unname(compute_quantile_splits(x, split_quantiles))
  } else {
    split_range_into_thirds(x, split_quantiles)
  }
}

#' Compute robust quantile splits with fallback to range splits
#' @noRd
compute_quantile_splits <- function(x, probs = c(1/3, 2/3)) {
  # Try quantile method first
  quantile_splits <- quantile(x, probs = probs, na.rm = TRUE)

  # Check if quantiles provide sufficient separation
  if (length(unique(quantile_splits)) < 2) {
    # Fall back to range-based splitting
    return(split_range_into_thirds(x, probs))
  }

  return(quantile_splits)
}

#' Split a numeric vector's range at specified fractions
#'
#' @param x A numeric vector.
#' @param split_quantiles Numeric vector of split positions, expressed as
#'   fractions of the range between `min(x)` and `max(x)`.
#'   Defaults to `c(1/3, 2/3)`.
#'
#' @return A sorted numeric vector of internal break points.
#' @noRd
split_range_into_thirds <- function(
    x,
    split_quantiles = c(1/3, 2/3)
) {
  default_splits <- c(1/3, 2/3)

  min_val <- min(x, na.rm = TRUE)
  max_val <- max(x, na.rm = TRUE)

  if (is.infinite(min_val) || is.infinite(max_val) || min_val == max_val) {
    # Handle edge cases
    return(c(min_val, min_val))
  }

  breaks <- tryCatch(
    {
      validate_split_quantiles(split_quantiles)

      range_size <- max_val - min_val
      breaks <- min_val + split_quantiles * range_size

      validate_breaks(breaks, min_val, max_val)

      sort(breaks)
    },
    error = function(e) {
      warning(
        "Invalid `split_quantiles` or resulting breaks; ",
        "falling back to c(1/3, 2/3).",
        call. = FALSE
      )

      min_val + default_splits * (max_val - min_val)
    }
  )

  breaks
}

validate_split_quantiles <- function(split_quantiles) {
  if (
    !is.numeric(split_quantiles) ||
    length(split_quantiles) == 0 ||
    anyNA(split_quantiles)
  ) {
    stop(
      "`split_quantiles` must be a non-empty numeric vector without NA values."
    )
  }

  if (any(split_quantiles <= 0) || any(split_quantiles >= 1)) {
    stop("`split_quantiles` must contain values strictly between 0 and 1.")
  }

  if (anyDuplicated(split_quantiles)) {
    stop("`split_quantiles` must not contain duplicate values.")
  }

  invisible(NULL)
}

validate_breaks <- function(breaks, min_val, max_val) {
  if (
    !is.numeric(breaks) ||
    length(breaks) == 0 ||
    anyNA(breaks) ||
    any(!is.finite(breaks))
  ) {
    stop("Could not calculate valid break points.")
  }

  if (any(breaks <= min_val) || any(breaks >= max_val)) {
    stop("Break points must lie strictly between the minimum and maximum.")
  }

  if (anyDuplicated(breaks)) {
    stop("Break points must be unique.")
  }

  invisible(NULL)
}


#' Map x,y group labels to tile names (vectorized)
#' @noRd
map_coordinates_to_tile <- function(x, y) {
  tile_mapping <- c(
    "Left Upper" = "Upper Left",
    "Right Upper" = "Upper Right",
    "Left Lower" = "Lower Left",
    "Right Lower" = "Lower Right",
    "Mid Upper" = "Upper Mid",
    "Left Mid" = "Mid Left",
    "Right Mid" = "Mid Right",
    "Mid Lower" = "Lower Mid",
    "Mid Mid" = "Center"
  )

  result <- unname(tile_mapping[paste(x, y)])
  result[is.na(x) | is.na(y)] <- NA
  result
}

#' Count class members per tile for one or many class labelings
#'
#' @param tiles Factor of tile assignments with levels \code{TILE_LEVELS}.
#' @param class2 Numeric 0/1 matrix (n x B); 1 marks the second class. Each
#'   column is one labeling (observed or permuted).
#' @return List with 9 x B matrices \code{n1} and \code{n2} of class counts per tile.
#' @noRd
tile_class_counts <- function(tiles, class2) {
  ok <- !is.na(tiles)
  onehot <- outer(as.integer(tiles[ok]), seq_along(TILE_LEVELS), "==") * 1
  n2 <- crossprod(onehot, class2[ok, , drop = FALSE])
  n1 <- colSums(onehot) - n2
  rownames(n1) <- rownames(n2) <- TILE_LEVELS
  list(n1 = n1, n2 = n2)
}

#' Balanced accuracy of the XOR rule within the critical tiles of a pattern
#'
#' The rule assigns class 1 to the first parity (first two critical tiles) and
#' class 2 to the second parity. Values below 0.5 indicate the reversed label
#' assignment; the label-invariant XOR purity is \code{0.5 + abs(ba - 0.5)}.
#' @param counts Output of \code{tile_class_counts}.
#' @param pattern Character, "default" or "rotated".
#' @return Numeric vector of length B.
#' @noRd
compute_xor_balanced_accuracy <- function(counts, pattern) {
  tiles <- XOR_PATTERNS[[pattern]]
  n1 <- counts$n1[tiles, , drop = FALSE]
  n2 <- counts$n2[tiles, , drop = FALSE]
  m1 <- colSums(n1)
  m2 <- colSums(n2)
  ba <- 0.5 * (colSums(n1[1:2, , drop = FALSE]) / m1 + colSums(n2[3:4, , drop = FALSE]) / m2)
  ba[m1 == 0 | m2 == 0] <- 0.5
  ba
}

#' Label-invariant XOR purity, maximized over both XOR manifestations
#' @noRd
compute_max_xor_purity <- function(counts) {
  purities <- lapply(names(XOR_PATTERNS), function(p) {
    0.5 + abs(compute_xor_balanced_accuracy(counts, p) - 0.5)
  })
  do.call(pmax, purities)
}

#' One-sided lower confidence bound of the XOR purity
#'
#' Purity is the mean of two binomial proportions (class 1 and class 2 points in
#' their expected tiles). The bound uses the Agresti-Caffo adjustment (one
#' pseudo-success and one pseudo-failure per class) and a normal approximation.
#' @noRd
purity_lower_bound <- function(x1, m1, x2, m2, alpha = 0.05) {
  p1 <- (x1 + 1) / (m1 + 2)
  p2 <- (x2 + 1) / (m2 + 2)
  se <- 0.5 * sqrt(p1 * (1 - p1) / (m1 + 2) + p2 * (1 - p2) / (m2 + 2))
  0.5 * (p1 + p2) - stats::qnorm(1 - alpha) * se
}

#' Label-invariant lower-bound statistic L of an XOR manifestation
#'
#' Computes the lower confidence bound of the purity for the better of the two
#' class-label assignments. Because the Agresti-Caffo adjusted proportions of
#' the reversed assignment are one minus those of the original assignment, and
#' the standard error is the same, L = 0.5 + |mean - 0.5| - z * se.
#' @param counts Output of \code{tile_class_counts}.
#' @param pattern Character, "default" or "rotated".
#' @param alpha Numeric, one-sided level of the bound.
#' @return List with numeric vectors (length B) \code{L} and \code{reversed}
#'   (TRUE if the reversed assignment is the better one).
#' @noRd
compute_xor_lower_bound <- function(counts, pattern, alpha = 0.05) {
  tiles <- XOR_PATTERNS[[pattern]]
  n1 <- counts$n1[tiles, , drop = FALSE]
  n2 <- counts$n2[tiles, , drop = FALSE]
  m1 <- colSums(n1)
  m2 <- colSums(n2)
  p1 <- (colSums(n1[1:2, , drop = FALSE]) + 1) / (m1 + 2)
  p2 <- (colSums(n2[3:4, , drop = FALSE]) + 1) / (m2 + 2)
  centre <- 0.5 * (p1 + p2)
  se <- 0.5 * sqrt(p1 * (1 - p1) / (m1 + 2) + p2 * (1 - p2) / (m2 + 2))
  list(L = 0.5 + abs(centre - 0.5) - stats::qnorm(1 - alpha) * se, reversed = centre < 0.5)
}

#' Single-variable class separation of a rotated XOR pattern
#'
#' In a rotated XOR pattern, each of the two variables separates the classes on
#' its own in a non-monotone way: the class expected in the left and right edge
#' tiles (Mid Left, Mid Right) lies in the middle interval of the vertical
#' variable and in both outer intervals of the horizontal variable, and the class
#' expected in the upper and lower edge tiles (Upper Mid, Lower Mid) the other
#' way round. A single variable with a non-monotone class effect combined with a
#' second variable that does not carry this information can meet the tile-based
#' criteria for a rotated pattern. For each variable and each side (low versus
#' middle interval, high versus middle interval), the balanced accuracy of the
#' single-variable rule implied by the rotated pattern is computed over all
#' observations in these two intervals and tested by the class-label
#' permutations (one-sided). Requiring both sides excludes monotone class
#' differences, which separate the classes on one side only.
#' @param observed_counts,perm_counts Outputs of \code{tile_class_counts} for the
#'   observed and the permuted class labels.
#' @param reversed Logical; TRUE if the second class is expected in the left and
#'   right edge tiles.
#' @return List with the balanced accuracies \code{ba} and permutation p-values
#'   \code{p_value} for the horizontal (x) and vertical (y) variable, each the
#'   weaker of the two sides (minimum balanced accuracy, maximum p-value).
#' @noRd
rotated_axes_test <- function(observed_counts, perm_counts, reversed = FALSE) {
  col_of <- c(1, 2, 3, 1, 2, 3, 1, 2, 3)  # left, middle, right (TILE_LEVELS order)
  row_of <- c(3, 3, 3, 2, 2, 2, 1, 1, 1)  # lower, middle, upper
  side_ba <- function(counts) {
    # Class A: expected in Mid Left / Mid Right; class B: in Upper Mid / Lower Mid
    nA <- if (reversed) counts$n2 else counts$n1
    nB <- if (reversed) counts$n1 else counts$n2
    ba <- function(in_a, in_b) {
      # Class A expected in intervals in_a, class B in in_b (restricted to both)
      a_in <- colSums(nA[in_a, , drop = FALSE]); a_all <- a_in + colSums(nA[in_b, , drop = FALSE])
      b_in <- colSums(nB[in_b, , drop = FALSE]); b_all <- b_in + colSums(nB[in_a, , drop = FALSE])
      out <- 0.5 * (a_in / a_all + b_in / b_all)
      out[a_all == 0 | b_all == 0] <- 0.5
      out
    }
    cbind(
      x_low = ba(col_of == 1, col_of == 2), x_high = ba(col_of == 3, col_of == 2),
      y_low = ba(row_of == 2, row_of == 1), y_high = ba(row_of == 2, row_of == 3)
    )
  }
  obs <- side_ba(observed_counts)[1, ]
  perm <- side_ba(perm_counts)
  p <- vapply(colnames(perm), function(k) (1 + sum(perm[, k] >= obs[k] - 1e-12)) / (nrow(perm) + 1), numeric(1))
  list(
    ba = c(x = min(obs[c("x_low", "x_high")]), y = min(obs[c("y_low", "y_high")])),
    p_value = c(x = max(p[c("x_low", "x_high")]), y = max(p[c("y_low", "y_high")]))
  )
}

#' Lower-bound statistic L, maximized over both XOR manifestations
#' @noRd
compute_max_xor_lower_bound <- function(counts, alpha = 0.05) {
  do.call(pmax, lapply(names(XOR_PATTERNS), function(p) compute_xor_lower_bound(counts, p, alpha)$L))
}

#' Main tile pattern analysis for a single pair
#'
#' @param data Data frame with the two variables and the class column.
#' @param var1_name,var2_name Variable names.
#' @param class_name Name of the class column.
#' @param class_levels Character vector of the two class labels.
#' @param perm_class2 Numeric 0/1 matrix (n x B) of permuted class-2 indicators,
#'   shared by all pairs.
#' @param p_threshold Alpha for the lower confidence bound of the purity.
#' @param split_method "quantile" or "range".
#' @param split_quantiles Lower and upper quantile of the tile boundaries.
#' @param min_tile_share Minimum share of a class' critical-tile points that each
#'   of its two expected tiles must hold.
#' @param tail_mass Proportions of observations moved onto the lower and upper
#'   bounds by winsorization (for the occupancy reference).
#' @return List with tile pattern results, including the diagnostic-tile
#'   occupancy of the selected manifestation and the permutation null
#'   distribution \code{perm_stat} of the maximized lower-bound statistic L.
#' @noRd
analyze_tile_dominance <- function(
  data, var1_name, var2_name, class_name, class_levels, perm_class2,
  p_threshold = 0.05,
  split_method = "range",
  split_quantiles = c(1/3, 2/3),
  min_tile_share = 0.05,
  tail_mass = c(0, 0)
) {
  # Input validation
  validate_tile_analysis_inputs(data, var1_name, var2_name, class_name, p_threshold)

  # Assign tiles and count classes per tile
  tiles <- assign_3x3_tiles(data, var1_name, var2_name, split_method, split_quantiles)
  is_class2 <- as.character(data[[class_name]]) == class_levels[2]
  observed_counts <- tile_class_counts(tiles, matrix(as.numeric(is_class2)))

  # Observed purity and lower-bound statistic L for both manifestations. The
  # manifestation is selected by L, which accounts for the number of
  # observations in the diagnostic tiles: with range partitioning, the
  # diagnostic tiles of one manifestation may hold very few observations, for
  # which a high purity can arise by chance.
  ba <- vapply(names(XOR_PATTERNS), function(p) compute_xor_balanced_accuracy(observed_counts, p), numeric(1))
  purity <- 0.5 + abs(ba - 0.5)
  lb <- lapply(names(XOR_PATTERNS), function(p) compute_xor_lower_bound(observed_counts, p, p_threshold))
  names(lb) <- names(XOR_PATTERNS)
  stat <- vapply(lb, `[[`, numeric(1), "L")
  scenario <- names(XOR_PATTERNS)[which.max(stat)]

  # Permutation null distribution of the maximized lower-bound statistic
  perm_counts <- tile_class_counts(tiles, perm_class2)
  perm_stat <- compute_max_xor_lower_bound(perm_counts, p_threshold)
  p_value <- (1 + sum(perm_stat >= max(stat) - 1e-12)) / (length(perm_stat) + 1)

  # Observed table of the chosen pattern, oriented so that class 1 is expected
  # in the first two columns and class 2 in the last two columns
  chosen_tiles <- XOR_PATTERNS[[scenario]]
  if (lb[[scenario]]$reversed) chosen_tiles <- chosen_tiles[c(3, 4, 1, 2)]
  observed_table <- rbind(observed_counts$n1[chosen_tiles, 1], observed_counts$n2[chosen_tiles, 1])
  dimnames(observed_table) <- list(class_levels, chosen_tiles)

  x1 <- sum(observed_table[1, 1:2])
  m1 <- sum(observed_table[1, ])
  x2 <- sum(observed_table[2, 3:4])
  m2 <- sum(observed_table[2, ])
  purity_lower <- purity_lower_bound(x1, m1, x2, m2, alpha = p_threshold)

  # Coverage: each class must populate both of its expected tiles
  tile_shares <- c(
    observed_table[1, 1] / x1, observed_table[1, 2] / x1,
    observed_table[2, 3] / x2, observed_table[2, 4] / x2
  )
  names(tile_shares) <- chosen_tiles
  coverage_ok <- x1 > 0 && x2 > 0 && all(tile_shares >= min_tile_share)

  # Diagnostic-tile occupancy of the selected manifestation
  occupancy <- diagnostic_occupancy_test(tiles, scenario, tail_mass)

  # Rotated configuration: both variables must separate the classes on their own
  rotated_axes <- if (scenario == "rotated") {
    rotated_axes_test(observed_counts, perm_counts, reversed = lb[["rotated"]]$reversed)
  } else {
    list(ba = c(x = NA_real_, y = NA_real_), p_value = c(x = NA_real_, y = NA_real_))
  }

  list(
    observed_table = observed_table,
    xor_pattern = scenario,
    purity = unname(purity[scenario]),
    purity_default = unname(purity["default"]),
    purity_rotated = unname(purity["rotated"]),
    purity_lower = purity_lower,
    tile_shares = tile_shares,
    coverage_ok = coverage_ok,
    p_value = p_value,
    occupancy_share = occupancy$occupancy_share,
    occupancy_expected = occupancy$occupancy_expected,
    occupancy_p_value = occupancy$occupancy_p_value,
    rotated_axes_ba = rotated_axes$ba,
    rotated_axes_p_value = rotated_axes$p_value,
    perm_stat = perm_stat
  )
}

#' Validate inputs for tile analysis
#' @noRd
validate_tile_analysis_inputs <- function(data, var1_name, var2_name, class_name, p_threshold) {
  if (!is.data.frame(data) || nrow(data) == 0) {
    stop("'data' must be a non-empty data frame", call. = FALSE)
  }

  required_vars <- c(var1_name, var2_name, class_name)
  missing_vars <- setdiff(required_vars, names(data))
  if (length(missing_vars) > 0) {
    stop("Missing variables in data: ", paste(missing_vars, collapse = ", "), call. = FALSE)
  }

  if (!is.numeric(p_threshold) || p_threshold <= 0 || p_threshold >= 1) {
    stop("'p_threshold' must be between 0 and 1", call. = FALSE)
  }
}

#' Compute tile pattern analysis for all pairwise datasets
#'
#' @param orig_pair_list List. Output from create_pairwise_datasets.
#' @param class_col Character. Name of the class column.
#' @param class_levels Character vector of the two class labels.
#' @param perm_class2 Numeric 0/1 matrix (n x B) of permuted class-2 indicators.
#' @param p_threshold Numeric. Alpha for the lower confidence bound of the purity.
#' @param split_method Character. Method for splitting tiles ("quantile" or "range").
#' @param split_quantiles Numeric. Lower and upper quantile of the tile boundaries.
#' @param min_tile_share Numeric. Minimum share per expected tile.
#' @param tail_mass Numeric. Proportions moved onto the bounds by winsorization.
#' @return List with \code{pair_list} (the input list with results$tile_pattern
#'   filled for each pair) and \code{perm_max}, the maximum of the permuted
#'   lower-bound statistics over all pairs for each permutation (for max-T adjustment).
#' @noRd
compute_tile_patterns_for_pairs <- function(
  orig_pair_list,
  class_col,
  class_levels,
  perm_class2,
  p_threshold = 0.05,
  split_method = "range",
  split_quantiles = c(1/3, 2/3),
  min_tile_share = 0.05,
  tail_mass = c(0, 0)
) {
  perm_max <- rep(-Inf, ncol(perm_class2))

  for (nm in names(orig_pair_list)) {
    df <- orig_pair_list[[nm]]$data
    var_names <- setdiff(names(df), class_col)

    tile_pattern_result <- tryCatch(
      analyze_tile_dominance(
        data = df,
        var1_name = var_names[1],
        var2_name = var_names[2],
        class_name = class_col,
        class_levels = class_levels,
        perm_class2 = perm_class2,
        p_threshold = p_threshold,
        split_method = split_method,
        split_quantiles = split_quantiles,
        min_tile_share = min_tile_share,
        tail_mass = tail_mass
      ),
      error = function(e) {
        warning("Error processing pair '", nm, "': ", e$message, call. = FALSE)
        NULL
      }
    )
    if (is.null(tile_pattern_result)) next

    # Keep only the running maximum of the permutation statistics
    perm_max <- pmax(perm_max, tile_pattern_result$perm_stat)
    tile_pattern_result$perm_stat <- NULL
    orig_pair_list[[nm]]$results$tile_pattern <- tile_pattern_result
  }

  list(pair_list = orig_pair_list, perm_max = perm_max)
}
