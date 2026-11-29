\name{generate_xy_plot_from_results}
\alias{generate_xy_plot_from_results}
\title{Generate XOR Scatter Plots}
\description{
Creates scatterplots with decision boundaries for variable pairs showing XOR patterns.
}
\usage{
generate_xy_plot_from_results(
  results,
  data,
  class_col,
  scale_data = TRUE,
  quantile_lines = c(1/3, 2/3),
  line_method = "range",
  winsor_limits = c(0.05, 0.95)
)
}
\arguments{
\item{results}{Either a data frame from \code{detect_xor()$results_df} or the full list object returned by \code{detect_xor()}}
\item{data}{Original dataset containing variables and classes}
\item{class_col}{Character string specifying the name of the class column}
\item{scale_data}{Logical indicating whether to scale variables before plotting (default: TRUE)}
\item{quantile_lines}{Numeric vector of length 2 specifying the positions of the reference lines: quantiles for \code{line_method = "quantile"}, fractions of the winsorized range for \code{line_method = "range"} (default: c(1/3, 2/3))}
\item{line_method}{Character string specifying the boundary calculation method, either "quantile" or "range" (default: "range")}
\item{winsor_limits}{Numeric vector of length 2 with the winsorization quantiles applied before computing the lines, as in \code{detect_xor()} (default: c(0.05, 0.95)). If \code{results} is the full output of \code{detect_xor()}, \code{line_method}, \code{quantile_lines} and \code{winsor_limits} are taken from its settings unless specified explicitly.}
}
\value{
Returns a ggplot object. No files are saved automatically.
}
\details{
This function creates scatter plots for variable pairs that have been flagged as showing XOR patterns by \code{detect_xor()}. The plots include dashed reference lines that help visualize the decision boundaries used in XOR pattern detection.

The function automatically handles both original and rotated XOR patterns, applying the appropriate coordinate transformation when necessary. Variable pairs are separated using "||" as the delimiter in plot labels.

The \code{line_method} parameter controls how reference lines are calculated:
\itemize{
  \item "quantile": Lines are placed at the specified quantiles of the data distribution
  \item "range": Lines are placed at the specified fractions of the winsorized range (equal-width thirds by default)
}
The lines are computed with the same function as the tile boundaries of \code{detect_xor()}. Pairs detected as rotated patterns are shown in re-rotated coordinates, in which the tile grid used for detection is not axis-parallel; no lines are drawn for them.

If no XOR patterns are detected, an empty plot with an appropriate message is returned.

To save the plot, use \code{ggplot2::ggsave()} or other standard R plotting save methods.
}
\examples{
\donttest{
# Using full results object (recommended)
data(XOR_data)
results <- detect_xor(data = XOR_data, class_col = "class")
xy_plot <- generate_xy_plot_from_results(
  results = results,
  data = XOR_data,
  class_col = "class"
)

# Display the plot
print(xy_plot)

# Using different boundary method
xy_plot_tertiles <- generate_xy_plot_from_results(
  results = results,
  data = XOR_data,
  class_col = "class",
  line_method = "quantile"
)

# Save the plot if needed
# ggplot2::ggsave("my_xy_plot.png", xy_plot)

# Using extracted results_df (also works)
xy_plot_df <- generate_xy_plot_from_results(
  results = results$results_df,
  data = XOR_data,
  class_col = "class"
)
}
}
\seealso{
\code{\link{detect_xor}} for XOR pattern detection, \code{\link{generate_spaghetti_plot_from_results}} for spaghetti plots
}
\keyword{XOR}
\keyword{visualization}
\keyword{scatter}