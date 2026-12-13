  ## Comparing the correlation matrix of the estimates (Fisher information matrix) -----------

#' Compare the Fisher correlation matrices of two models
#'
#' Aligns the correlation matrices of the estimates (the "Correlation Matrix" of the Fisher
#' information matrix in `summary.txt`) of two models by parameter name, and computes the
#' difference `second - first`. A parameter that exists in one model only (e.g. a covariate effect
#' that was added) has no correlation in the other: its cells are `NA`, they are shown in grey by
#' [plot_fisher_comparison()] and are not part of the differences.
#'
#' The correlations are used rather than the covariance matrix because they do not depend on the
#' scale of the parameters, which makes two models comparable; the covariance of an estimate is its
#' standard error squared times the correlation, and the standard errors are compared in
#' [compare_two_models()] (`values = "se_sa"` or `"rse_pct"`).
#'
#' @param first,second The two models: the output of `read_summary(file, full = TRUE)`, a
#'   summary.txt path, or a model folder. Both need a Fisher matrix (standard errors estimated by
#'   stochastic approximation).
#' @param labels Names of the two models.
#'
#' @return A list with `data` (one row per pair of parameters of the lower triangle, diagonal
#'   excluded: `param_row`, `param_col`, `corr_1`, `corr_2` and `delta`), `eigen` (the smallest
#'   and the largest eigen value of each matrix and their ratio, the usual condition indicator),
#'   `params` (all the parameters, in the order of the first model then those of the second only)
#'   and `labels`.
#' @examples
#' \dontrun{
#' fc <- compare_fisher_matrices("warfarin_example", "warfarin_final", labels = c("Base", "Final"))
#' fc$eigen
#' head(fc$data[order(-abs(fc$data$delta)), ])   # largest changes of correlation
#' plot_fisher_comparison(fc)
#' }
#' @export
compare_fisher_matrices <- function(first, second, labels = c("Model 1", "Model 2")) {
  if (length(labels) != 2) stop("`labels` must hold two names, one per model.", call. = FALSE)
  first  <- .as_summary(first)
  second <- .as_summary(second)
  m1 <- first$fisher_matrix
  m2 <- second$fisher_matrix
  missing_m <- c(is.null(m1), is.null(m2))
  if (any(missing_m)) {
    stop("No Fisher matrix for ", paste(labels[missing_m], collapse = " and "),
         " (standard errors not estimated by stochastic approximation, or summary read with full = FALSE).",
         call. = FALSE)
  }

  params <- union(rownames(m1), rownames(m2))
  expand <- function(m) {
    out <- matrix(NA_real_, length(params), length(params), dimnames = list(params, params))
    out[rownames(m), colnames(m)] <- as.matrix(m)
    out
  }
  a <- expand(m1); b <- expand(m2)

  pairs <- which(lower.tri(a), arr.ind = TRUE)
  data <- tibble::tibble(
    param_row = params[pairs[, 1]],
    param_col = params[pairs[, 2]],
    corr_1    = a[pairs],
    corr_2    = b[pairs]
  )
  data$delta <- round(data$corr_2 - data$corr_1, 4)

  eigen <- tibble::tibble(
    model     = labels,
    eigen_min = c(first$eigen_values$eigen_min  %||% NA_real_, second$eigen_values$eigen_min  %||% NA_real_),
    eigen_max = c(first$eigen_values$eigen_max  %||% NA_real_, second$eigen_values$eigen_max  %||% NA_real_),
    ratio     = c(first$eigen_values$ratio      %||% NA_real_, second$eigen_values$ratio      %||% NA_real_)
  )
  list(data = data, eigen = eigen, params = params, labels = labels)
}


#' Heatmaps of the Fisher correlation matrices of two models and of their difference
#'
#' Three panels: the correlation matrix of each model (lower triangle, like
#' [plot_fisher_matrix()]) and the difference `second - first`, on a scale of its own so that small
#' changes stay visible. Crosses mark the correlations above `threshold` in the two models and the
#' changes above `delta_threshold` in the third panel; grey cells are parameters that only one of the
#' models has. The subtitles give the eigen value ratio of each model, in red above `ratio_warn`.
#'
#' @param x The output of [compare_fisher_matrices()].
#' @param threshold Absolute correlation flagged as high in the two models (default 0.5).
#' @param delta_threshold Absolute change of correlation flagged in the difference (default 0.2).
#' @param ratio_warn Eigen value ratio above which a warning is shown (default 20).
#'
#' @return A patchwork object.
#' @export
plot_fisher_comparison <- function(x, threshold = 0.5, delta_threshold = 0.2, ratio_warn = 20) {
  if (!all(c("data", "eigen", "params", "labels") %in% names(x))) {
    stop("`x` must be the output of compare_fisher_matrices().", call. = FALSE)
  }
  params <- x$params
  long <- x$data
  # Lower triangle without the diagonal: no row for the first parameter, no column for the last one
  long$param_row <- factor(long$param_row, levels = rev(params[-1]))   # first parameters at the top
  long$param_col <- factor(long$param_col, levels = params[-length(params)])

  panel <- function(value, title, subtitle = "", subtitle_color = "grey40", limits = c(-1, 1),
                    flag_at = threshold, legend_name = "Correlation") {
    d <- long
    d$value <- d[[value]]
    d$flag  <- !is.na(d$value) & abs(d$value) >= flag_at
    ggplot2::ggplot(d, ggplot2::aes(x = .data$param_col, y = .data$param_row, fill = .data$value)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.3) +
      ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#D6604D", midpoint = 0,
                                    limits = limits, na.value = "grey88", name = legend_name) +
      ggplot2::geom_point(data = d[d$flag, ], shape = 4, size = 2, stroke = 1.2, colour = "black",
                          inherit.aes = TRUE, show.legend = FALSE) +
      ggplot2::scale_x_discrete(drop = FALSE) +
      ggplot2::scale_y_discrete(drop = FALSE) +
      ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(
        axis.text.x   = ggplot2::element_text(angle = 45, hjust = 1),
        panel.grid    = ggplot2::element_blank(),
        plot.title    = ggplot2::element_text(face = "bold"),
        plot.subtitle = ggplot2::element_text(color = subtitle_color)
      )
  }

  eig_text <- function(i) {
    r <- x$eigen$ratio[i]
    if (is.na(r)) return(list(text = "", color = "grey40"))
    warn <- r > ratio_warn
    list(text = sprintf("Eigen values ratio: %s%s", r, if (warn) " \u26a0 high" else " \u2713"),
         color = if (warn) "firebrick" else "grey40")
  }
  e1 <- eig_text(1); e2 <- eig_text(2)

  max_delta <- max(abs(long$delta), na.rm = TRUE)
  lim_delta <- if (is.finite(max_delta)) max(0.2, ceiling(max_delta * 10) / 10) else 0.2

  p1 <- panel("corr_1", paste("Correlation matrix \u2014", x$labels[1]), e1$text, e1$color)
  p2 <- panel("corr_2", paste("Correlation matrix \u2014", x$labels[2]), e2$text, e2$color)
  p3 <- panel("delta", sprintf("Change of correlation (%s \u2212 %s)", x$labels[2], x$labels[1]),
              "Grey: parameter in one model only", limits = c(-lim_delta, lim_delta),
              flag_at = delta_threshold, legend_name = "Change")

  patchwork::wrap_plots(p1, p2, p3, patchwork::plot_spacer(), ncol = 2)
}
