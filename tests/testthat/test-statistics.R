test_that("purity of a perfect XOR table is 1 and invariant to label assignment", {
  tiles <- factor(c("Lower Left", "Upper Right", "Upper Left", "Lower Right"), levels = TILE_LEVELS)
  class2 <- matrix(c(0, 0, 1, 1))
  counts <- tile_class_counts(tiles, class2)
  expect_equal(compute_xor_balanced_accuracy(counts, "default"), 1)
  expect_equal(compute_xor_balanced_accuracy(tile_class_counts(tiles, 1 - class2), "default"), 0)
  expect_equal(compute_max_xor_purity(tile_class_counts(tiles, 1 - class2)), 1)
})

test_that("the lower-bound statistic is label invariant and penalizes few observations", {
  few <- factor(c("Lower Left", "Upper Right", "Upper Left", "Lower Right"), levels = TILE_LEVELS)
  many <- factor(rep(c("Lower Left", "Upper Right", "Upper Left", "Lower Right"), each = 50), levels = TILE_LEVELS)
  l_few <- compute_xor_lower_bound(tile_class_counts(few, matrix(c(0, 0, 1, 1))), "default")
  l_rev <- compute_xor_lower_bound(tile_class_counts(few, matrix(c(1, 1, 0, 0))), "default")
  l_many <- compute_xor_lower_bound(tile_class_counts(many, matrix(rep(c(0, 0, 1, 1), each = 50))), "default")
  expect_equal(l_few$L, l_rev$L)
  expect_false(l_few$reversed)
  expect_true(l_rev$reversed)
  expect_lt(l_few$L, 0.6)
  expect_gt(l_many$L, 0.95)
  expect_equal(l_many$L, purity_lower_bound(100, 100, 100, 100))
})

test_that("purity is 0.5 when a class is absent from the critical tiles", {
  tiles <- factor(c("Lower Left", "Upper Right", "Center", "Center"), levels = TILE_LEVELS)
  counts <- tile_class_counts(tiles, matrix(c(0, 0, 1, 1)))
  expect_equal(compute_xor_balanced_accuracy(counts, "default"), 0.5)
})

test_that("the purity lower bound is below the estimate and increases with n", {
  small <- purity_lower_bound(10, 10, 10, 10)
  large <- purity_lower_bound(100, 100, 100, 100)
  expect_lt(small, 1)
  expect_lt(small, large)
})

test_that("binary variables are split into low and high tiles", {
  data <- data.frame(a = c(0, 0, 1, 1), b = c(0, 1, 0, 1))
  tiles <- assign_3x3_tiles(data, "a", "b")
  expect_equal(as.character(tiles), c("Lower Left", "Upper Left", "Lower Right", "Upper Right"))
})

test_that("expected diagnostic-tile shares follow interval widths and winsorized tails", {
  br <- c(0, 1, 2, 3)
  expect_equal(diagnostic_area_share(br, br, "default"), 4 / 9)
  expect_equal(diagnostic_area_share(br, br, "rotated"), 4 / 9)
  # Unequal intervals (quantile partitioning): outer intervals of width 1, middle of width 2
  br2 <- c(0, 1, 3, 4)
  expect_equal(diagnostic_area_share(br2, br2, "default"), 4 / 16)
  expect_equal(diagnostic_area_share(br2, br2, "rotated"), 8 / 16)
  # Winsorization at the 5th and 95th percentiles: outer intervals receive the tails
  expect_equal(diagnostic_area_share(br, br, "default", c(0.05, 0.05)), 0.35 * 0.35 * 4)
  expect_equal(diagnostic_area_share(br, br, "rotated", c(0.05, 0.05)), 0.30 * 0.35 * 4)
  # Zero-width interval: area share undefined
  expect_true(is.na(diagnostic_area_share(c(0, 0, 1, 1), br, "default")))
})

test_that("the occupancy test separates localized from area-filling XOR patterns", {
  set.seed(21)
  n <- 400
  a <- stats::rbinom(n, 1, 0.5)
  b <- stats::rbinom(n, 1, 0.5)
  localized <- data.frame(x = stats::rnorm(n, 7 * a), y = stats::rnorm(n, 7 * b))
  filled <- data.frame(x = stats::runif(n), y = stats::runif(n))
  for (method in c("range", "quantile")) {
    t1 <- assign_3x3_tiles(localized, "x", "y", method)
    t2 <- assign_3x3_tiles(filled, "x", "y", method)
    expect_lt(diagnostic_occupancy_test(t1, "default")$occupancy_p_value, 0.001)
    expect_gt(diagnostic_occupancy_test(t2, "default")$occupancy_p_value, 0.01)
  }
})

test_that("plot reference lines equal the tile boundaries of detect_xor", {
  set.seed(22)
  data(XOR_data, package = "detectXOR")
  result <- suppressMessages(detect_xor(XOR_data, n_perm = 99))
  pair <- result$pair_list[["Variable_C||Variable_D"]]$data
  for (method in c("range", "quantile")) {
    tiles <- assign_3x3_tiles(pair, "Variable_C", "Variable_D", method)
    # Cutpoints from raw, standardized values with winsorization in tile_cutpoints()
    z <- as.numeric(scale(XOR_data$Variable_C))
    w <- XOR_data$Variable_C
    lims <- stats::quantile(w, c(0.05, 0.95))
    w <- pmin(pmax(w, lims[1]), lims[2])
    expected <- (attr(tiles, "x_breaks")[2:3] * stats::sd(w) + mean(w) - mean(XOR_data$Variable_C)) /
      stats::sd(XOR_data$Variable_C)
    expect_equal(tile_cutpoints(z, method), expected, tolerance = 1e-8)
  }
})

test_that("the rotated two-axis criterion separates genuine from single-variable patterns", {
  mk <- function(tiles, cls2) tile_class_counts(factor(tiles, levels = TILE_LEVELS), matrix(cls2))
  perm <- function(tiles, cls2) {
    set.seed(31)
    tile_class_counts(factor(tiles, levels = TILE_LEVELS), sapply(1:199, function(b) sample(cls2)))
  }
  # Genuine rotated XOR: class 1 in Mid Left / Mid Right, class 2 in Upper Mid / Lower Mid
  t_gen <- rep(c("Mid Left", "Mid Right", "Upper Mid", "Lower Mid"), each = 25)
  c_gen <- rep(c(0, 0, 1, 1), each = 25)
  res <- rotated_axes_test(mk(t_gen, c_gen), perm(t_gen, c_gen))
  expect_true(all(res$p_value < 0.05))
  # Only the vertical variable carries class information: class 1 spread over the
  # whole middle row, class 2 over the whole upper and lower rows
  t_one <- c(rep(c("Mid Left", "Center", "Mid Right"), each = 17),
             rep(c("Upper Left", "Upper Mid", "Upper Right", "Lower Left", "Lower Mid", "Lower Right"), each = 8))
  c_one <- c(rep(0, 51), rep(1, 48))
  res <- rotated_axes_test(mk(t_one, c_one), perm(t_one, c_one))
  expect_gt(res$p_value[["x"]], 0.05)
})
