# detectXOR 0.3.0

## Changes to the detection rule

* The tile boundaries are now placed by default at equal-width thirds of the
  range of the preprocessed (by default winsorized at the 5th and 95th
  percentiles) values (`split_method = "range"`); tertiles remain available
  with `split_method = "quantile"`. `split_quantiles` now also sets the
  positions of range-based boundaries (fractions of the range).
* The XOR manifestation (default, rotated) is selected by the one-sided lower
  confidence bound L of the XOR purity instead of the purity itself, and L is
  the statistic of the class-label permutation test and of the max-T
  adjustment. L accounts for the number of observations in the diagnostic
  tiles. With range-based boundaries, the diagnostic tiles of one manifestation
  can contain very few observations, for which chance purities of 1 would
  otherwise dominate the permutation null distribution of the max-T procedure.
* New optional criterion `check_occupancy` (default FALSE): the diagnostic tiles
  of the selected manifestation must contain more observations than expected
  for observations spread uniformly over the plane before winsorization
  (one-sided exact binomial test at `p_threshold`). It rejects XOR-like class
  arrangements without concentrated clusters (e.g., uniformly filled
  quadrants), but also XOR patterns with only moderately separated modes.
* New criterion `check_rotated_axes` (default TRUE) for pairs detected as
  rotated XOR patterns: each of the two variables must separate the classes on
  its own as implied by the rotated pattern, on both sides of its middle
  interval (permutation tests of the single-variable balanced accuracies).
  Without it, a single variable with a non-monotone class effect combined with
  an unrelated second variable could be detected as a rotated XOR pattern.
* New columns in the results table: `occupancy_share`, `occupancy_expected`,
  `occupancy_p_value`, `occupancy_ok`, `rotated_axes_p_value`,
  `rotated_axes_ok`.

## Other

* The reference lines of `generate_xy_plot_from_results()` and the reports are
  computed with the same function as the tile boundaries of `detect_xor()`
  (winsorization, then range-based or quantile-based splitting); new argument
  `winsor_limits`, and with the full `detect_xor()` output the detection
  settings are used by default. `line_method = "range"` is the new default.
* Invalid `split_quantiles` in range-based splitting fall back to c(1/3, 2/3)
  with a warning.

# detectXOR 0.2.0

## Changes to the detection rule

* The chi-square comparison of observed and expected tile counts and the fixed
  absolute-difference threshold (`abs_diff_threshold`) were replaced. A pair is
  now tested with the XOR purity: the balanced accuracy of the XOR rule within
  the four critical tiles, maximized over both label assignments and both XOR
  manifestations (default, rotated). A pair is called XOR-positive if
  - the purity exceeds chance in a class-label permutation test, adjusted for
    the number of variable pairs (Westfall-Young max-T by default,
    `p_adjust_method`, `n_perm`);
  - the one-sided lower confidence bound of the purity reaches
    `purity_threshold` (default 0.8);
  - each class populates both of its expected tiles (`min_tile_share`, default 0.05);
  - the class-wise Kendall tau criterion is met (`check_tau`, as before);
  - optionally, all four group-wise Wilcoxon tests are significant
    (`compute_axes_parallel_significance`, now FALSE by default). Previously
    these tests were computed but did not affect the decision.
* `abs_diff_threshold` is deprecated and ignored.
* The results table has new columns (`xor_purity`, `purity_lower`,
  `coverage_ok`, `p_value`, `p_adjusted`, `candidate_pattern`,
  `axis_tests_passed`); `chi_sq` and `chi_sq_p_value` were removed.

## Bug fixes

* Detection no longer depends on which class label is coded first.
* Class columns not named `"class"` no longer cause an error.
* `extreme_handling = "remove"` is accepted as a synonym of `"trim"`, and
  trimming no longer considers the class column.
* Tile assignment for the Wilcoxon tests now uses the same grid as the main
  analysis; pairs of binary variables are exempt from these tests.
* The sequential fallback of the parallel processing wrapper was repaired.
* Winsorization handles missing values when `use_complete = FALSE`.

## Other

* New argument `split_quantiles` to change the tile boundaries (default: tertiles).
* New argument `balance_classes` to down-sample the larger class before screening,
  recommended for marked class imbalance.
* Unit tests were added (testthat).
* Examples use `XOR_data` instead of the three-class `iris` data.
