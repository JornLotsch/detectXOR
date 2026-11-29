###############################################################################
# XOR-like datasets: generation, detection, and visualisation
# (manuscript Figure 4).
#
# Output: results/detection_xor_like_datasets.csv (default settings),
#         results/detection_xor_like_datasets_occupancy.csv (occupancy criterion
#         enabled), results/detection_xor_like_datasets_occupancy_no_tau.csv
#         (occupancy enabled, class-wise tau criterion disabled; highlighted in
#         the pairs plot), figures/xor_like_datasets_pairs.svg,
#         figures/Figure4.{svg,eps}
#
# This script:
#   1. Creates several synthetic two-class datasets with XOR-like structure.
#   2. Combines selected datasets into long and wide formats.
#   3. Runs detectXOR::detect_xor() on the wide data.
#   4. Produces:
#        - a faceted scatterplot;
#        - a GGally pairs plot with detected XOR pairs highlighted;
#        - a 2 x 2 block-framed version of the pairs plot;
#        - side-by-side dotplots and spaghetti plots.
#   5. Saves the pairs plot (SVG) and Figure 4 (SVG and EPS).
###############################################################################

# -----------------------------------------------------------------------------
# 0. Packages and global settings
# -----------------------------------------------------------------------------

source("00_setup.R")
library(ggplot2)
library(dplyr)
library(ggthemes)
library(GGally)
library(patchwork)
library(reshape2)
library(svglite)

# Output file names
grDevices::pdf(NULL)  # suppress Rplots.pdf from print() calls
pairs_svg_file <- file.path(FIGURES_DIR, "xor_like_datasets_pairs.svg")
combined_svg_file <- file.path(FIGURES_DIR, "Figure4.svg")
combined_eps_file <- file.path(FIGURES_DIR, "Figure4.eps")

# Whether log data should be used
LOG_Transform = FALSE

# Log helper functions

#' Sign-preserving logarithmic transformation (zero-invariant)
#'
#' @param x Numeric vector to transform
#' @param base Logarithm base (0 = natural log, 2, 10, or custom)
#' @return Transformed vector maintaining sign of original values
slog <- function(x, base = 10) {
  absX <- abs(x)
  s <- sign(x)
  
  if (base == 0) {
    return(s * log1p(absX))
  } else if (base == 2) {
    return(s * log2(absX + 1))
  } else if (base == 10) {
    return(s * log10(absX + 1))
  } else {
    return(s * log1p(absX) * log(base))
  }
}

#' Inverse slog transformation
inv_slog <- function(y, base = 10) {
  s <- sign(y)
  absY <- abs(y)
  
  if (base == 0) {
    # inverse of slog with natural log: x = exp(absY) - 1
    val <- expm1(absY)
  } else if (base == 2) {
    # inverse of slog with log2: x = 2^(absY) - 1
    val <- 2 ^ absY - 1
  } else if (base == 10) {
    # inverse of slog with log10: x = 10^(absY) - 1
    val <- 10 ^ absY - 1
  } else {
    # inverse with custom base: solve log1p(absX)*log(base) = absY => log1p(absX) = absY / log(base)
    val <- expm1(absY / log(base))
  }
  return(s * val)
}

# -----------------------------------------------------------------------------
# 1. Simulation parameters
# -----------------------------------------------------------------------------

n <- 400          # Total number of observations
n1 <- 200         # Number of observations in class 1
nn1 <- n1 %/% 2   # Number of observations in each class-1 quadrant/subgroup

jitter_amount <- 0.2  # Uniform jitter applied to some datasets

m1 <- 3       # Mean of the lower cluster
m2 <- m1 + 7  # Mean of the higher cluster
S <- 1        # Common standard deviation

# -----------------------------------------------------------------------------
# 2. Dataset: original XOR problem
#
# Class 1 occupies the upper-left and lower-right regions.
# Class 2 occupies the upper-right and lower-left regions.
# -----------------------------------------------------------------------------

set.seed(42)

X1 <- c(rnorm(nn1, mean = m1, sd = S), rnorm(nn1, mean = m2, sd = S))
Y1 <- c(rnorm(nn1, mean = m1, sd = S), rnorm(nn1, mean = m2, sd = S))

X2 <- c(rnorm(nn1, mean = m2, sd = S), rnorm(nn1, mean = m1, sd = S))
Y2 <- c(rnorm(nn1, mean = m1, sd = S), rnorm(nn1, mean = m2, sd = S))

XOR_original_problem <- data.frame(
  Cls = as.factor(c(rep(1, n1), rep(2, n - n1))),
  A = c(X1, X2),
  B = c(Y1, Y2)
)

# -----------------------------------------------------------------------------
# 3. Dataset: original XOR with class 1 always high
#
# Class 1 is concentrated in the high-A, high-B region.
# Class 2 has one high-A/high-B subgroup and one low-A/high-B subgroup.
# -----------------------------------------------------------------------------

set.seed(42)

X1 <- c(rnorm(nn1, mean = m2, sd = S), rnorm(nn1, mean = m2, sd = S))
Y1 <- c(rnorm(nn1, mean = m2, sd = S), rnorm(nn1, mean = m2, sd = S))

X2 <- c(rnorm(nn1, mean = m2, sd = S), rnorm(nn1, mean = m1, sd = S))
Y2 <- c(rnorm(nn1, mean = m1, sd = S), rnorm(nn1, mean = m2, sd = S))

XOR_class1_high <- data.frame(
  Cls = as.factor(c(rep(1, n1), rep(2, n - n1))),
  A = c(X1, X2),
  B = c(Y1, Y2)
)

# -----------------------------------------------------------------------------
# 4. Dataset: linear XOR with jitter
#
# Two diagonal line segments form an XOR-like pattern.
# -----------------------------------------------------------------------------

set.seed(42)

A1 <- seq(10, 0, length.out = nn1)
B1 <- seq(0, 10, length.out = nn1)

A2 <- seq(0, 10, length.out = nn1)
B2 <- seq(10, 0, length.out = nn1)

A <- c(A2, A1, A1, A2) + runif(4 * nn1, -jitter_amount, jitter_amount)
B <- c(B1, B2, B1, B2) + runif(4 * nn1, -jitter_amount, jitter_amount)

XOR_linear <- data.frame(
  Cls = as.factor(c(rep(1, n1), rep(2, n - n1))),
  A = A,
  B = B
)

# -----------------------------------------------------------------------------
# 5. Dataset: linear XOR with jitter and middle gap
#
# Two diagonal line segments form an XOR-like pattern.
# -----------------------------------------------------------------------------

set.seed(42)

A1 <- seq(10, 7.5, length.out = nn1)
B1 <- seq(0, 2.5, length.out = nn1)

A2 <- seq(0, 2.5, length.out = nn1)
B2 <- seq(10, 7.5, length.out = nn1)

A <- c(A2, A1, A1, A2) + runif(4 * nn1, -jitter_amount, jitter_amount)
B <- c(B1, B2, B1, B2) + runif(4 * nn1, -jitter_amount, jitter_amount)

XOR_linear_gap <- data.frame(
  Cls = as.factor(c(rep(1, n1), rep(2, n - n1))),
  A = A,
  B = B
)

# Quick check plot
plot(
  XOR_linear_gap$B ~ XOR_linear_gap$A,
  col = XOR_linear_gap$Cls,
  xlab = "A",
  ylab = "B",
  main = "Linear XOR with gap"
)

# -----------------------------------------------------------------------------
# 5. Dataset: linear XOR with jitter and class 1 neg corr
#
# Two diagonal line segments form an XOR-like pattern.
# -----------------------------------------------------------------------------

set.seed(42)

A1 <- seq(10, 7.5, length.out = nn1)
B1 <- seq(0, 2.5, length.out = nn1)

A2 <- seq(0, 2.5, length.out = nn1)
B21 <- seq(10, 7.5, length.out = nn1)
B22 <- seq(7.5, 10, length.out = nn1)

A <- c(A2, A1, A1, A2) + runif(4 * nn1, -jitter_amount, jitter_amount)
B <- c(B1, B22, B1, B21) + runif(4 * nn1, -jitter_amount, jitter_amount)

XOR_linear_gap_neg_corr <- data.frame(
  Cls = as.factor(c(rep(1, n1), rep(2, n - n1))),
  A = A,
  B = B
)

# Quick check plot
plot(
  XOR_linear_gap_neg_corr$B ~ XOR_linear_gap_neg_corr$A,
  col = XOR_linear_gap_neg_corr$Cls,
  xlab = "A",
  ylab = "B",
  main = "Linear XOR with gap and class 1 neg corr"
)



# -----------------------------------------------------------------------------
# 6. Dataset: class-1 negative correlation with jitter
#
# Both class-1 line segments have a negative A-B relationship.
# -----------------------------------------------------------------------------

set.seed(42)

A <- c(
  seq(5, 0, length.out = nn1),
  seq(10, 5, length.out = nn1),
  seq(10, 5, length.out = nn1),
  seq(5, 0, length.out = nn1)
) + runif(4 * nn1, -jitter_amount, jitter_amount)

B <- c(
  seq(0, 5, length.out = nn1),
  seq(5, 10, length.out = nn1),
  seq(0, 5, length.out = nn1),
  seq(5, 10, length.out = nn1)
) + runif(4 * nn1, -jitter_amount, jitter_amount)

XOR_class1_neg_corr <- data.frame(
  Cls = as.factor(c(rep(1, n1), rep(2, n - n1))),
  A = A,
  B = B
)

# -----------------------------------------------------------------------------
# 7. Dataset: class-1 negative and positive correlation
#
# The upper half of class 1 is rotated, producing one negative and one
# positive within-class relationship.
# -----------------------------------------------------------------------------

Cls <- c(rep(1, n1), rep(2, n - n1))

# Class 2: original upper and lower segments
A2_upper <- seq(10, 5, length.out = nn1)
B2_upper <- seq(0, 5, length.out = nn1)

A2_lower <- seq(5, 0, length.out = nn1)
B2_lower <- seq(5, 10, length.out = nn1)

# Class 1: transformed upper and lower segments
A1_upper_transformed <- seq(5, 0, length.out = nn1)
B1_upper_transformed <- seq(0, 5, length.out = nn1)

A1_lower_transformed <- seq(5, 10, length.out = nn1)
B1_lower_transformed <- seq(5, 10, length.out = nn1)

A <- c(
  A1_upper_transformed,
  A1_lower_transformed,
  A2_upper,
  A2_lower
) + runif(4 * nn1, -jitter_amount, jitter_amount)

B <- c(
  B2_upper,
  B2_lower,
  B1_upper_transformed,
  B1_lower_transformed
) + runif(4 * nn1, -jitter_amount, jitter_amount)

XOR_class1_neg_pos_corr <- data.frame(
  Cls = as.factor(Cls),
  A = A,
  B = B
)

# -----------------------------------------------------------------------------
# 8. Dataset: no correlation with jitter
#
# Class-specific line segments are arranged so that neither class shows a
# consistent linear A-B relationship.
# -----------------------------------------------------------------------------

set.seed(42)

A <- c(
  seq(5, 0, length.out = nn1),
  seq(10, 5, length.out = nn1),
  seq(5, 10, length.out = nn1),
  seq(0, 5, length.out = nn1)
) + runif(4 * nn1, -jitter_amount, jitter_amount)

B <- c(
  seq(0, 5, length.out = nn1),
  seq(5, 10, length.out = nn1),
  seq(0, 5, length.out = nn1),
  seq(5, 10, length.out = nn1)
) + runif(4 * nn1, -jitter_amount, jitter_amount)

XOR_no_corr <- data.frame(
  Cls = as.factor(c(rep(1, n1), rep(2, n - n1))),
  A = A,
  B = B
)

# -----------------------------------------------------------------------------
# 9. Dataset: negative-positive correlation with jitter
#
# Class 1 contains both negative and positive line segments.
# Class 2 also contains both negative and positive line segments.
# -----------------------------------------------------------------------------

set.seed(42)

A <- c(
  seq(0, 5, length.out = nn1),
  seq(10, 5, length.out = nn1),
  seq(5, 10, length.out = nn1),
  seq(0, 5, length.out = nn1)
) + runif(4 * nn1, -jitter_amount, jitter_amount)

B <- c(
  seq(0, 5, length.out = nn1),
  seq(5, 10, length.out = nn1),
  seq(5, 0, length.out = nn1),
  seq(5, 10, length.out = nn1)
) + runif(4 * nn1, -jitter_amount, jitter_amount)

XOR_neg_pos_corr <- data.frame(
  Cls = as.factor(c(rep(1, n1), rep(2, n - n1))),
  A = A,
  B = B
)

# -----------------------------------------------------------------------------
# 10. Dataset: filled XOR
#
# Class 1 fills the high-high and low-low quadrants.
# Class 2 fills the high-low and low-high quadrants.
# -----------------------------------------------------------------------------

set.seed(42)
F_L1 <- runif(min = 0, max = 5, n = nn1)
F_H1 <- runif(min = 5, max = 10, n = nn1)

set.seed(41)
F_L2 <- runif(min = 0, max = 5, n = nn1)
F_H2 <- runif(min = 5, max = 10, n = nn1)

XOR_filled <- rbind.data.frame(
  cbind.data.frame(Cls = as.factor(2), A = F_L1, B = F_H2),
  cbind.data.frame(Cls = as.factor(2), A = F_H1, B = F_L2),
  cbind.data.frame(Cls = as.factor(1), A = F_H1, B = F_H2),
  cbind.data.frame(Cls = as.factor(1), A = F_L1, B = F_L2)
)

# Quick check plot
plot(
  XOR_filled$B ~ XOR_filled$A,
  col = XOR_filled$Cls,
  xlab = "A",
  ylab = "B",
  main = "Filled XOR"
)

# -----------------------------------------------------------------------------
# 10b. Dataset: unimodal XOR
#
# Both variables are normally distributed around 5 (one cloud), and the class
# follows the XOR rule of the two variables at their centre, i.e., the signs of
# the deviations from 5: class 1 has deviations of equal sign, class 2 of
# opposite sign. The class arrangement is XOR, but there are no separated
# clusters.
# -----------------------------------------------------------------------------

set.seed(43)
U_s1 <- sample(c(-1, 1), n1, replace = TRUE)
U_s2 <- sample(c(-1, 1), n - n1, replace = TRUE)

XOR_unimodal <- data.frame(
  Cls = as.factor(c(rep(1, n1), rep(2, n - n1))),
  A = 5 + 1.5 * c(U_s1 * abs(rnorm(n1)), U_s2 * abs(rnorm(n - n1))),
  B = 5 + 1.5 * c(U_s1 * abs(rnorm(n1)), -U_s2 * abs(rnorm(n - n1)))
)

# -----------------------------------------------------------------------------
# 11. Dataset: non-XOR filled control
#
# The class labels are rearranged so that the filled quadrants no longer
# form an XOR pattern.
# -----------------------------------------------------------------------------

no_XOR_filled <- rbind.data.frame(
  cbind.data.frame(Cls = as.factor(2), A = F_L1, B = F_H2),
  cbind.data.frame(Cls = as.factor(2), A = F_H1, B = F_H2),
  cbind.data.frame(Cls = as.factor(1), A = F_L1, B = F_L2),
  cbind.data.frame(Cls = as.factor(1), A = F_H1, B = F_L2)
)

# Quick check plot
plot(
  no_XOR_filled$B ~ no_XOR_filled$A,
  col = no_XOR_filled$Cls,
  xlab = "A",
  ylab = "B",
  main = "No XOR: filled control"
)

# -----------------------------------------------------------------------------
# 12. Dataset: uniform filled XOR
#
# Each quadrant is split into four smaller regions to create a more uniform
# filling of the XOR pattern.
# -----------------------------------------------------------------------------

set.seed(42)

# 4 x 4 grid boundaries for both A (x) and B (y)
breaks <- c(0, 2.5, 5, 7.5, 10)

# Class labels, entered TOP ROW to BOTTOM ROW:
# 
#        A: 0-2.5   2.5-5   5-7.5   7.5-10
# B 7.5-10:    1       1       2        2     <- top row
# B   5-7.5:   1       2       1        2
# B 2.5-5:     2       1       2        1
# B   0-2.5:   2       2       2        1     <- bottom row
#
# Field numbering, top-left to bottom-right:
#  1  2  3  4
#  5  6  7  8
#  9 10 11 12
# 13 14 15 16

field_classes <- 3-matrix(
  c(
    1, 1, 2, 2,   # top row:    fields 1-4
    1, 2, 1, 2,   # second row: fields 5-8
    2, 1, 2, 1,   # third row:  fields 9-12
    2, 2, 1, 1    # bottom row: fields 13-16
  ),
  nrow = 4,
  byrow = TRUE
)

# Number of observations in EACH field.
# This gives nn1 observations in total across all 16 fields.
n_per_field <- n / 16

# Create the 16 fields
no_XOR_filled_u <- do.call(
  rbind,
  lapply(seq_len(16), function(field) {
    
    # Field number to matrix row/column.
    # Matrix rows are top-to-bottom, but the y-axis increases upward,
    # so convert matrix row 1 (top) to y interval 7.5-10.
    mat_row <- ceiling(field / 4)
    mat_col <- ((field - 1) %% 4) + 1
    
    y_row <- 5 - mat_row  # top matrix row -> highest y interval
    
    x_min <- breaks[mat_col]
    x_max <- breaks[mat_col + 1]
    
    y_min <- breaks[y_row]
    y_max <- breaks[y_row + 1]
    
    cls <- field_classes[mat_row, mat_col]
    
    data.frame(
      Cls = factor(cls, levels = c(1, 2)),
      A = runif(n_per_field, min = x_min, max = x_max),
      B = runif(n_per_field, min = y_min, max = y_max)
    )
  })
)

no_XOR_filled_u <- no_XOR_filled_u[order(no_XOR_filled_u$Cls), ]

# Quick check plot
plot(
  no_XOR_filled_u$B ~ no_XOR_filled_u$A,
  col = no_XOR_filled_u$Cls,
  xlim = c(0, 10),
  ylim = c(0, 10),
  xlab = "A",
  ylab = "B",
  main = "Uniform filled XOR: 4 x 4 fields",
  pch =19
)

# -----------------------------------------------------------------------------
# 13. Select datasets for the main analysis and plots
#
# Commented datasets can be restored by removing the leading "#" and adding
# the corresponding mutate(Dataset = "...") line.
# -----------------------------------------------------------------------------

selected_datasets <- list(
  XOR_linear = XOR_linear,
  # XOR_linear_gap = XOR_linear_gap,
  XOR_linear_gap_neg_corr = XOR_linear_gap_neg_corr,
  # XOR_no_corr = XOR_no_corr,
  XOR_class1_neg_corr = XOR_class1_neg_corr,
  # XOR_class1_neg_pos_corr = XOR_class1_neg_pos_corr,
  # XOR_neg_pos_corr = XOR_neg_pos_corr,
  XOR_filled = XOR_filled,
  XOR_unimodal = XOR_unimodal
  # no_XOR_filled = no_XOR_filled
  # XOR_filled_u = XOR_filled_u
  # no_XOR_filled_u = no_XOR_filled_u
)

if (LOG_Transform) {
  # Iterate over the list of data frames
  selected_datasets <- lapply(selected_datasets, function(df) {
    # Transform only columns A and B
    df[, c("A", "B")] <- slog(df[, c("A", "B")]) 
    return(df)
  })
}

# Combine selected datasets in long format
all_data <- bind_rows(
  lapply(names(selected_datasets), function(dataset_name) {
    selected_datasets[[dataset_name]] %>%
      mutate(Dataset = dataset_name)
  })
)

all_data$Dataset <- factor(all_data$Dataset, levels = names(selected_datasets))

# -----------------------------------------------------------------------------
# 14. Faceted scatterplot of selected datasets
# -----------------------------------------------------------------------------

xor_datasets_dotplot_all <- ggplot(
  all_data,
  aes(x = A, y = B, color = Cls)
) +
  geom_point(alpha = 0.7) +
  scale_color_manual(values = ggthemes::colorblind_pal()(8)) +
  facet_wrap(~Dataset, scales = "free", nrow = 1) +
  labs(
    x = "A",
    y = "B",
    color = "Class",
    title = "XOR-like datasets: dotplots"
  ) +
  theme_light() +
  theme(
    strip.text = element_text(color = "black"),
    strip.background = element_rect(fill = "cornsilk", color = "black"),
    legend.position = "bottom"
  )

print(xor_datasets_dotplot_all)

# -----------------------------------------------------------------------------
# 15. Create wide dataset for XOR detection
#
# Each selected dataset contributes two columns:
#   <dataset>_var1 and <dataset>_var2.
#
# The class label is taken from XOR_original_problem, which has the same
# observation order and sample size as the other generated datasets.
# -----------------------------------------------------------------------------

all_data_wide <-  bind_cols(
  lapply(names(selected_datasets), function(dataset_name) {
    selected_datasets[[dataset_name]] %>%
      mutate(Dataset = dataset_name)
  })
)

# Remove duplicated class and dataset-label columns, then attach Cls
all_data_wide <- cbind.data.frame(
  Cls = XOR_original_problem$Cls,
  all_data_wide[, -grep("Cls|Dataset", names(all_data_wide))]
)

# Create informative column names
names(all_data_wide) <- c(
  "Cls",
  paste0(
    rep(names(selected_datasets), each = 2),
    c("_var1", "_var2")
  )
)

# -----------------------------------------------------------------------------
# 16. Run XOR detection
# -----------------------------------------------------------------------------

# Three settings: default (tau criterion enabled, occupancy criterion
# disabled), occupancy criterion additionally enabled, and occupancy enabled
# with the tau criterion disabled
run_fig4 <- function(...) {
  set.seed(42)
  suppressMessages(detectXOR::detect_xor(data = all_data_wide, class_col = "Cls", n_perm = N_PERM,
                                         split_method = SPLIT_METHOD, split_quantiles = SPLIT_QUANTILES,
                                         winsor_limits = WINSOR_LIMITS, ...))$results_df
}
xor_results_default <- run_fig4()
xor_results_occ <- run_fig4(check_occupancy = TRUE)
xor_results <- run_fig4(check_occupancy = TRUE, check_tau = FALSE)
write.csv(xor_results_default, file.path(RESULTS_DIR, "detection_xor_like_datasets.csv"), row.names = FALSE)
write.csv(xor_results_occ, file.path(RESULTS_DIR, "detection_xor_like_datasets_occupancy.csv"), row.names = FALSE)
write.csv(xor_results, file.path(RESULTS_DIR, "detection_xor_like_datasets_occupancy_no_tau.csv"), row.names = FALSE)

# Same-dataset pairs (A vs. B of each data set)
same_dataset <- sub("_var[12]$", "", xor_results$var1) == sub("_var[12]$", "", xor_results$var2)
print(cbind(
  xor_results[same_dataset, c("var1", "xor_purity", "purity_lower", "coverage_ok",
                              "occupancy_share", "occupancy_expected", "occupancy_p_value")],
  detected_default = xor_results_default$xor_shape_detected[same_dataset],
  detected_occupancy = xor_results_occ$xor_shape_detected[same_dataset],
  detected_occupancy_no_tau = xor_results$xor_shape_detected[same_dataset],
  tau_class1 = xor_results_occ$tau_class1[same_dataset],
  tau_class2 = xor_results_occ$tau_class2[same_dataset]
))

# Extract variable pairs flagged as XOR-like
true_pairs <- xor_results[
  xor_results$xor_shape_detected,
  c("var1", "var2")
]

# -----------------------------------------------------------------------------
# 17. Helper: order-independent pair key
#
# Ensures that A-B and B-A are treated as the same variable pair.
# -----------------------------------------------------------------------------

pair_key <- function(a, b) {
  paste(sort(c(a, b)), collapse = "\r")
}

true_keys <- apply(
  true_pairs,
  1,
  function(z) pair_key(z[1], z[2])
)

# -----------------------------------------------------------------------------
# 18. Helper: highlight GGally panels corresponding to detected XOR pairs
# -----------------------------------------------------------------------------

mark_panel <- function(panel_fun) {
  function(data, mapping, ...) {
    
    # Extract mapped variable names
    x <- rlang::as_name(rlang::get_expr(mapping$x))
    y <- rlang::as_name(rlang::get_expr(mapping$y))
    
    # Create the original panel
    p <- panel_fun(data, mapping, ...)
    
    # Add a red border if this pair was detected as XOR-like
    if (pair_key(x, y) %in% true_keys) {
      p <- p +
        ggplot2::theme(
          panel.border = ggplot2::element_rect(
            colour = "red",
            fill = NA,
            linewidth = 1.2
          )
        )
    }
    
    p
  }
}

# Lower panels: scatterplots
lower_panel <- mark_panel(GGally::ggally_points)

# Upper panels: Kendall correlation coefficients
upper_panel <- mark_panel(function(data, mapping, ...) {
  GGally::ggally_cor(
    data,
    mapping,
    method = "kendall",
    size = 4,
    ...
  )
})


# -----------------------------------------------------------------------------
# 19. GGally pairs plot with detected XOR pairs highlighted
# -----------------------------------------------------------------------------

p <- GGally::ggpairs(
  data = as.data.frame(within(all_data_wide, rm(Cls))),
  aes(color = factor(all_data_wide$Cls)),
  upper = list(continuous = upper_panel),
  lower = list(continuous = lower_panel),
  diag = list(continuous = GGally::wrap("densityDiag", alpha = 0.3)),
  progress = FALSE
) +
  ggthemes::scale_color_colorblind() +
  ggthemes::scale_fill_colorblind()

print(p)

# -----------------------------------------------------------------------------
# 20. Add blue frames around each 2 x 2 dataset block
#
# Each dataset occupies two adjacent variables and therefore a 2 x 2 block
# of panels in the pairs matrix.
# -----------------------------------------------------------------------------

plot_data <- as.data.frame(within(all_data_wide, rm(Cls)))
n_vars <- ncol(plot_data)

# Convert the ggpairs object to a gtable
gt <- GGally::ggmatrix_gtable(p)

# Identify individual panels in the gtable
panel_layout <- gt$layout[
  grepl("^panel-[0-9]+-[0-9]+$", gt$layout$name),
]

panel_layout$row_index <- as.integer(
  sub("^panel-([0-9]+)-([0-9]+)$", "\\1", panel_layout$name)
)

panel_layout$col_index <- as.integer(
  sub("^panel-([0-9]+)-([0-9]+)$", "\\2", panel_layout$name)
)

# Draw a blue rectangle around each adjacent two-variable block
for (i in seq(1, n_vars - 1, by = 2)) {
  
  indexes <- c(i, i + 1)
  
  block <- panel_layout[
    panel_layout$row_index %in% indexes &
      panel_layout$col_index %in% indexes,
  ]
  
  if (nrow(block) == 4) {
    gt <- gtable::gtable_add_grob(
      gt,
      grobs = grid::rectGrob(
        gp = grid::gpar(
          fill = NA,
          col = "blue",
          lwd = 2
        )
      ),
      t = min(block$t),
      b = max(block$b),
      l = min(block$l),
      r = max(block$r),
      z = Inf,
      clip = "off",
      name = paste0("dataset-pair-frame-", i)
    )
  }
}

# Display the framed pairs plot
grid::grid.newpage()
grid::grid.draw(gt)

# -----------------------------------------------------------------------------
# 21. Save the framed pairs plot as SVG
#
# ggsave() recognises the ".svg" extension and uses an SVG graphics device;
# svglite is commonly used for this purpose. [3][2]
# -----------------------------------------------------------------------------

ggsave(
  filename = pairs_svg_file,
  plot = gt,
  device = svglite::svglite,
  width = 16,
  height = 16,
  units = "in"
)

# -----------------------------------------------------------------------------
# 22. Select datasets for the final dotplot / spaghetti-plot figure
# -----------------------------------------------------------------------------

selected_datasets_names <- names(selected_datasets)

selected_data <- all_data[
  all_data$Dataset %in% selected_datasets_names,
]

# Preserve the intended facet order
selected_data$Dataset <- factor(
  selected_data$Dataset,
  levels = selected_datasets_names
)

# -----------------------------------------------------------------------------
# 23. Dotplots for selected datasets
# -----------------------------------------------------------------------------

XOR_datasets_dotplot <- ggplot(
  selected_data,
  aes(x = A, y = B, color = Cls)
) +
  geom_point(alpha = 1) +  # EPS-safe: no transparency
  scale_color_manual(values = ggthemes::colorblind_pal()(8)) +
  facet_wrap(~Dataset, scales = "free", ncol = 1) +
  labs(
    x = "A",
    y = "B",
    color = "Class",
    title = "XOR-like datasets: dotplots"
  ) +
  theme_light() +
  theme(
    strip.text = element_text(color = "black"),
    strip.background = element_rect(fill = "cornsilk", color = "black"),
    legend.position = "bottom"
  )

# -----------------------------------------------------------------------------
# 24. Spaghetti plots for selected datasets
#
# Each observation is represented by a line connecting its A and B values.
# -----------------------------------------------------------------------------

data_long <- reshape2::melt(
  cbind.data.frame(
    ID = rep(seq_len(n), length(selected_datasets_names)),
    selected_data
  ),
  id.vars = c("ID", "Cls", "Dataset")
)

XOR_datasets_spaghettiplot <- ggplot(
  data_long,
  aes(
    x = variable,
    y = value,
    color = Cls,
    group = ID
  )
) +
  geom_point() +
  geom_line(linewidth = 0.04) +
  scale_x_discrete(expand = expansion(mult = c(0.01, 0.01))) +
  scale_color_manual(values = ggthemes::colorblind_pal()(8)) +
  facet_wrap(~Dataset, scales = "free", ncol = 1) +
  labs(
    x = "Variable",
    y = "Value",
    color = "Class",
    title = "XOR-like datasets: spaghetti plots"
  ) +
  theme_light() +
  theme(
    strip.text = element_text(color = "black"),
    strip.background = element_rect(fill = "cornsilk", color = "black"),
    legend.position = "bottom"
  )

# -----------------------------------------------------------------------------
# 25. Combine dotplots and spaghetti plots
# -----------------------------------------------------------------------------

XOR_datasets_combined_plot <-
  (XOR_datasets_dotplot | XOR_datasets_spaghettiplot) +
  plot_annotation(
    tag_levels = LETTERS,
    theme = theme(
      plot.tag = element_text(face = "bold", size = 16)
    )
  ) &
  theme(plot.margin = ggplot2::margin(5, 5, 5, 5))

print(XOR_datasets_combined_plot)

# -----------------------------------------------------------------------------
# 26. Save the combined dotplot / spaghetti-plot figure as SVG
# -----------------------------------------------------------------------------

ggsave(
  filename = combined_svg_file,
  plot = XOR_datasets_combined_plot,
  device = svglite::svglite,
  width = 6,
  height = 15,
  units = "in"
)

# Save EPS
ggsave(
  filename = combined_eps_file,
  plot = XOR_datasets_combined_plot,
  device = grDevices::postscript,
  width = 6,
  height = 15,
  units = "in",
  onefile = FALSE,
  horizontal = FALSE,
  paper = "special"
)
