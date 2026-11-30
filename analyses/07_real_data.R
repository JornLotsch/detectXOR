# Application to real data (manuscript Sections 3.4.9 and 4.6).
#  1. Serum lipid mediators in multiple sclerosis (102 patients, 301 controls,
#     43 markers, mainly lipid mediators; Lötsch et al., Sci Rep 2018). The data are not part of
#     the repository; set the environment variable XOR_LIPIDOMICS_DIR to the
#     directory containing the .lrn and .cls files to include this analysis.
#  2. Pima Indians Diabetes data (R package MASS, 532 complete cases).
#  3. Spike-in: XOR pairs (default or rotated) embedded into the lipidomics data,
#     with the real class labels, to assess detection in a realistic background.
#  4. Runtime of detect_xor() for increasing numbers of variables.
# Output: results/real_data_*.csv, results/real_data_summary.csv,
#         results/spike_in_lipidomics.csv, results/runtime.csv,
#         figures/Figure13_*.{svg,eps} for data sets with detected XOR pairs

source("00_setup.R")
library(ggplot2)

N_PERM_REAL <- 9999

real_data <- list()

# 1. Lipidomics data
lipid_dir <- Sys.getenv("XOR_LIPIDOMICS_DIR", "/home/joern/Dokumente/BiomarkerLipide")
lrn_file <- file.path(lipid_dir, "09Originale", "DatenAgeSexCorrectedImputed.lrn")
cls_file <- file.path(lipid_dir, "04ESOMUmatrix", "DatenAgeSexCorrectedImputedAllUmxTransformed.cls")
if (file.exists(lrn_file) && file.exists(cls_file)) {
  lrn <- utils::read.table(lrn_file, header = FALSE, comment.char = "%", sep = "\t")
  header <- strsplit(grep("^% Key", readLines(lrn_file), value = TRUE), "\t")[[1]][-1]
  names(lrn) <- c("Key", header)
  cls <- utils::read.table(cls_file, header = FALSE, comment.char = "%", skip = 2, col.names = c("Key", "class"))
  lipids <- merge(cls, lrn, by = "Key")
  # Class 1 = multiple sclerosis, class 2 = healthy controls
  real_data$MS_lipidomics <- lipids[, setdiff(names(lipids), "Key")]
} else {
  message("Lipidomics data not found; skipping. Set XOR_LIPIDOMICS_DIR to include them.")
}

# 2. Pima Indians Diabetes data (complete cases, R package MASS)
pima <- rbind(MASS::Pima.tr, MASS::Pima.te)
real_data$Pima_diabetes <- data.frame(class = ifelse(pima$type == "Yes", 2, 1), pima[, setdiff(names(pima), "type")])

summary_rows <- list()
for (name in names(real_data)) {
  data <- real_data[[name]]
  message("Screening ", name, ": ", nrow(data), " cases, ", ncol(data) - 1, " variables")
  set.seed(42)
  res <- suppressMessages(detect_xor(data, class_col = "class", n_perm = N_PERM_REAL, max_cores = N_CORES,
                                         split_method = SPLIT_METHOD, split_quantiles = SPLIT_QUANTILES,
                                         winsor_limits = WINSOR_LIMITS))$results_df
  write.csv(res, file.path(RESULTS_DIR, paste0("real_data_", name, ".csv")), row.names = FALSE)

  # Univariate class differences for comparison (Wilcoxon tests, Benjamini-Hochberg)
  vars <- setdiff(names(data), "class")
  p_univariate <- stats::p.adjust(vapply(vars, function(v) stats::wilcox.test(data[[v]] ~ data$class)$p.value, numeric(1)), "BH")

  summary_rows[[name]] <- data.frame(
    dataset = name, n_class1 = sum(data$class == 1), n_class2 = sum(data$class == 2),
    variables = length(vars), pairs = nrow(res),
    univariate_significant = sum(p_univariate < 0.05),
    purity_significant = sum(res$p_adjusted < 0.05),
    tile_criteria_met = sum(res$p_adjusted < 0.05 & res$purity_lower >= 0.8 & res$coverage_ok),
    xor_detected = sum(res$xor_shape_detected),
    max_purity = max(res$xor_purity),
    detected_pairs = paste(res$var1[res$xor_shape_detected], res$var2[res$xor_shape_detected], sep = "-", collapse = ", ")
  )

  if (any(res$xor_shape_detected)) {
    figure <- cowplot::plot_grid(
      generate_spaghetti_plot_from_results(res, data, "class"),
      xy_plot(res, data),
      ncol = 1, labels = "AUTO"
    )
    ggsave(file.path(FIGURES_DIR, paste0("Figure13_", name, ".svg")), figure, width = 12, height = 12)
    ggsave(file.path(FIGURES_DIR, paste0("Figure13_", name, ".eps")), figure, width = 12, height = 12, device = grDevices::cairo_ps)
  }
}
summary_table <- do.call(rbind, summary_rows)
write.csv(summary_table, file.path(RESULTS_DIR, "real_data_summary.csv"), row.names = FALSE)
print(summary_table)

# Most XOR-like pairs per data set, for the manuscript text
top <- do.call(rbind, lapply(names(real_data), function(name) {
  res <- utils::read.csv(file.path(RESULTS_DIR, paste0("real_data_", name, ".csv")))
  head(cbind(dataset = name, res[order(-res$xor_purity), c("var1", "var2", "xor_shape_detected", "candidate_pattern",
                                                            "xor_purity", "purity_lower", "coverage_ok", "p_adjusted",
                                                            "tau_class1", "tau_class2")]), 5)
}))
write.csv(top, file.path(RESULTS_DIR, "real_data_top_pairs.csv"), row.names = FALSE)
print(top, digits = 3)

# 3. Spike-in: a pair of XOR variables built from the real class labels is added
# to the 43 lipid markers (45 variables, 990 pairs); modes 2, 3 or 4 standard
# deviations apart, default or rotated configuration, 100 replicates each
SPIKE_SEPARATIONS <- c(2, 3, 4)
SPIKE_REPLICATES <- 100
if (!is.null(real_data$MS_lipidomics)) {
  base <- real_data$MS_lipidomics
  spike_jobs <- expand.grid(separation = SPIKE_SEPARATIONS, configuration = c("default", "rotated"),
                            replicate = seq_len(SPIKE_REPLICATES), stringsAsFactors = FALSE)
  message("Spike-in: ", nrow(spike_jobs), " screenings")
  spike_raw <- parallel::mclapply(seq_len(nrow(spike_jobs)), function(j) {
    job <- spike_jobs[j, ]
    set.seed(6e6 + j)
    a <- stats::rbinom(nrow(base), 1, 0.5)
    b <- ifelse(base$class == 1, a, 1 - a)
    x <- job$separation * a + stats::rnorm(nrow(base))
    y <- job$separation * b + stats::rnorm(nrow(base))
    if (job$configuration == "rotated") {
      xy <- cbind(x + y, x - y)
      x <- xy[, 1]
      y <- xy[, 2]
    }
    data <- cbind(base, Spike_1 = x, Spike_2 = y)
    res <- suppressMessages(detect_xor(data, class_col = "class", n_perm = N_PERM,
                                       split_method = SPLIT_METHOD, split_quantiles = SPLIT_QUANTILES,
                                       winsor_limits = WINSOR_LIMITS))$results_df
    is_spike <- res$var1 == "Spike_1" & res$var2 == "Spike_2"
    # Same screening without the two-variable criterion for rotated patterns
    set.seed(6e6 + j)
    res_off <- suppressMessages(detect_xor(data, class_col = "class", n_perm = N_PERM, check_rotated_axes = FALSE,
                                           split_method = SPLIT_METHOD, split_quantiles = SPLIT_QUANTILES,
                                           winsor_limits = WINSOR_LIMITS))$results_df
    data.frame(job, spike_detected = res$xor_shape_detected[is_spike] && res$xor_pattern[is_spike] == job$configuration,
               other_detections = sum(res$xor_shape_detected[!is_spike]),
               other_detections_without_rotated_axes = sum(res_off$xor_shape_detected[!is_spike]))
  }, mc.cores = N_CORES)
  spike_raw <- do.call(rbind, spike_raw)
  spike_summary <- do.call(rbind, lapply(split(spike_raw, spike_raw[c("configuration", "separation")], drop = TRUE), function(d) {
    ci <- wilson_ci(sum(d$spike_detected), nrow(d))
    data.frame(configuration = d$configuration[1], separation = d$separation[1], replicates = nrow(d),
               spike_detection_rate = mean(d$spike_detected), lower = ci[1], upper = ci[2],
               datasets_with_other_detections = sum(d$other_detections > 0),
               max_other_detections = max(d$other_detections),
               datasets_with_other_detections_without_rotated_axes = sum(d$other_detections_without_rotated_axes > 0))
  }))
  write.csv(spike_summary, file.path(RESULTS_DIR, "spike_in_lipidomics.csv"), row.names = FALSE)
  print(spike_summary)
}

# 4. Runtime of one screening (single core, B = 999 permutations) for n = 400
# cases and increasing numbers of variables, and for the lipidomics data
runtime_rows <- lapply(c(10, 25, 50, 100), function(d) {
  set.seed(7e6 + d)
  data <- data.frame(matrix(stats::rnorm(400 * d), 400), class = rep(1:2, each = 200))
  t <- system.time(suppressMessages(detect_xor(data, n_perm = N_PERM, max_cores = 1)))[["elapsed"]]
  data.frame(data = "simulated", n = 400, variables = d, pairs = choose(d, 2), n_perm = N_PERM, cores = 1, seconds = t)
})
if (!is.null(real_data$MS_lipidomics)) {
  for (b in c(N_PERM, N_PERM_REAL)) {
    set.seed(42)
    t <- system.time(suppressMessages(detect_xor(real_data$MS_lipidomics, n_perm = b, max_cores = 1)))[["elapsed"]]
    runtime_rows[[length(runtime_rows) + 1]] <- data.frame(data = "MS_lipidomics", n = nrow(real_data$MS_lipidomics),
                                                           variables = 43, pairs = choose(43, 2), n_perm = b,
                                                           cores = 1, seconds = t)
  }
}
runtime <- do.call(rbind, runtime_rows)
runtime$cpu <- tryCatch(sub(".*: ", "", grep("model name", readLines("/proc/cpuinfo"), value = TRUE)[1]),
                        error = function(e) NA)
write.csv(runtime, file.path(RESULTS_DIR, "runtime.csv"), row.names = FALSE)
print(runtime)

write_session_info("07_real_data")
