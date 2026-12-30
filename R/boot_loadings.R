#' Bootstrap PCA Loadings
#'
#' @param data Numeric matrix or data.frame.
#' @param n_boot Bootstrap samples. Default 100.
#' @param n_components Components to keep. Default all.
#' @param rotate `NULL`/`"none"`, `"varimax"` or `"promax"`.
#' @param na_action `"error"`, `"omit"`, `"mean"`, `"median"` or `"knn"`
#'   (via \pkg{mice} / \pkg{VIM}).
#' @param k_nn Neighbours for knn. Default 5.
#' @param seed Optional integer seed.
#' @param return_boot Logical; return bootstrap loading array. Default `FALSE`.
#' @return List of class `"boot_loadings"`.
#'
#' @importFrom stats prcomp sd quantile na.omit varimax promax median
#' @export
boot_loadings <- function(data, n_boot = 100, n_components = NULL,
                          rotate = NULL, na_action = "error",
                          k_nn = 5, seed = NULL,
                          return_boot = FALSE) {
  if (!is.null(seed)) set.seed(seed)
  if (!is.null(rotate) && !rotate %in% c("none", "varimax", "promax"))
    stop("rotate: 'none', 'varimax' or 'promax'")

  # drop non-numeric cols silently, pca needs a matrix anyway
  if (is.data.frame(data))
    data <- data[, vapply(data, is.numeric, logical(1)), drop = FALSE]
  data <- as.matrix(data)
  if (!is.numeric(data)) stop("data must be numeric.")

  data <- .impute_na(data, na_action, k_nn)

  n_obs  <- nrow(data); n_vars <- ncol(data)
  if (n_obs < 3 || n_vars < 2) stop("Need >=3 rows and >=2 columns.")

  pca_reference <- prcomp(data, center = TRUE, scale. = TRUE)
  if (is.null(n_components)) n_components <- ncol(pca_reference$rotation)
  n_components <- min(n_components, ncol(pca_reference$rotation))
  reference_loadings <- pca_reference$rotation[, seq_len(n_components),
                                               drop = FALSE]

  boot_array <- array(NA_real_, c(n_vars, n_components, n_boot))
  n_successful <- 0
  for (boot_index in seq_len(n_boot)) {
    pca_boot <- tryCatch(
      prcomp(data[sample(n_obs, replace = TRUE), , drop = FALSE],
             center = TRUE, scale. = TRUE),
      error = function(e) NULL
    )
    if (is.null(pca_boot)) next
    if (ncol(pca_boot$rotation) < n_components) next
    loadings <- pca_boot$rotation[, seq_len(n_components), drop = FALSE]
    signs <- sign(colSums(loadings * reference_loadings, na.rm = TRUE))
    signs[signs == 0] <- 1
    loadings <- sweep(loadings, 2, signs, "*")
    if (!is.null(rotate) && rotate != "none" && n_components >= 2)
      loadings <- .rotate_loadings(loadings, rotate)
    n_successful <- n_successful + 1
    boot_array[, , n_successful] <- loadings
  }
  if (n_successful == 0) stop("All bootstrap resamples failed.")
  boot_array <- boot_array[, , seq_len(n_successful), drop = FALSE]
  n_failed <- n_boot - n_successful

  mean_loadings <- apply(boot_array, c(1, 2), mean, na.rm = TRUE)
  sd_loadings   <- apply(boot_array, c(1, 2), sd,   na.rm = TRUE)
  ci_lower      <- apply(boot_array, c(1, 2), quantile, 0.025, na.rm = TRUE)
  ci_upper      <- apply(boot_array, c(1, 2), quantile, 0.975, na.rm = TRUE)
  sign_consistency <- apply(boot_array, c(1, 2), function(values) {
    values <- values[!is.na(values)]
    if (length(values) == 0) return(NA_real_)
    mean(sign(values) == sign(mean(values)))
  })

  variable_names <- colnames(data)
  if (is.null(variable_names)) variable_names <- paste0("V", seq_len(n_vars))
  component_names <- paste0("PC", seq_len(n_components))
  dim_names <- list(variable_names, component_names)

  dimnames(mean_loadings)    <- dim_names
  dimnames(sd_loadings)      <- dim_names
  dimnames(ci_lower)         <- dim_names
  dimnames(ci_upper)         <- dim_names
  dimnames(sign_consistency) <- dim_names

  result <- list(
    mean_loadings    = mean_loadings,
    sd_loadings      = sd_loadings,
    ci_lower         = ci_lower,
    ci_upper         = ci_upper,
    sign_consistency = sign_consistency,
    n_boot           = n_boot,
    n_ok             = n_successful,
    n_failed         = n_failed,
    pca_reference    = pca_reference,
    rotate           = rotate,
    na_action        = na_action
  )
  if (isTRUE(return_boot)) result$boot_loadings <- boot_array
  structure(result, class = "boot_loadings")
}

# --- NA via mice / VIM ---
.impute_na <- function(data, method, k_neighbors = 5) {
  method <- match.arg(method, c("error", "omit", "mean", "median", "knn"))
  if (!anyNA(data)) return(data)
  if (method == "error") stop("data has NA.")
  if (method == "omit")  return(na.omit(data))
  if (method == "knn") {
    if (!requireNamespace("VIM", quietly = TRUE))
      stop("Package 'VIM' is required for na_action = 'knn'.")
    return(as.matrix(VIM::kNN(data, k = k_neighbors, imp_var = FALSE)))
  }
  if (!requireNamespace("mice", quietly = TRUE))
    stop("Package 'mice' is required for na_action = 'mean'/'median'.")
  imputed <- mice::mice(data, method = method, m = 1, maxit = 1,
                        printFlag = FALSE)
  as.matrix(mice::complete(imputed, 1))
}

.rotate_loadings <- function(loadings_matrix, rotate) {
  if (ncol(loadings_matrix) < 2) return(loadings_matrix)
  switch(rotate,
         varimax = unclass(stats::varimax(loadings_matrix)$loadings),
         promax  = unclass(stats::promax(loadings_matrix)$loadings))
}

# --- shared helpers ---
.print_header <- function(x, title = "Bootstrap PCA Loadings",
                          details = TRUE) {
  cat("\n", title, "\n", strrep("=", nchar(title)), "\n", sep = "")
  cat("Bootstrap runs :", x$n_ok, "of", x$n_boot, "\n")
  if (!is.null(x$n_failed) && x$n_failed > 0)
    cat("Failed runs    :", x$n_failed, "\n")
  cat("Variables      :", nrow(x$mean_loadings), "\n")
  cat("Components     :", ncol(x$mean_loadings), "\n")
  if (isTRUE(details)) {
    if (!is.null(x$rotate) && x$rotate != "none")
      cat("Rotation       :", x$rotate, "\n")
    cat("NA handling    :", x$na_action, "\n")
  }
  cat("\n")
}

.empty_df <- function(...) {
  nms <- c(...)
  df <- setNames(lapply(nms, function(n)
    if (n %in% c("component", "variable")) character(0) else numeric(0)), nms)
  as.data.frame(df, stringsAsFactors = FALSE)
}

.require_ggplot <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is required for plotting.")
}

.matrix_to_long <- function(M, value_name = "value") {
  plot_data <- as.data.frame(as.table(M))
  names(plot_data) <- c("variable", "component", value_name)
  plot_data$variable  <- factor(plot_data$variable,  levels = rev(rownames(M)))
  plot_data$component <- factor(plot_data$component, levels = colnames(M))
  plot_data
}

.mask_na_false <- function(mask) {
  mask[is.na(mask)] <- FALSE
  mask
}

.significant_mask <- function(x) {
  .mask_na_false((x$ci_lower > 0) | (x$ci_upper < 0))
}

.unstable_mask <- function(x, sign_threshold = 0.8, sd_threshold = NULL) {
  mask <- x$sign_consistency < sign_threshold
  if (!is.null(sd_threshold))
    mask <- mask | (x$sd_loadings > sd_threshold)
  .mask_na_false(mask)
}

.top_indices <- function(values, n = 3, threshold = NULL) {
  ordering <- order(abs(values), decreasing = TRUE)
  indices <- ordering[seq_len(min(n, length(ordering)))]
  if (!is.null(threshold))
    indices <- indices[abs(values[indices]) >= threshold]
  indices
}

.cell_df <- function(x, cells, extra = list()) {
  df <- data.frame(
    component = colnames(x$mean_loadings)[cells[, 2]],
    variable  = rownames(x$mean_loadings)[cells[, 1]],
    mean      = round(x$mean_loadings[cells], 3),
    stringsAsFactors = FALSE
  )
  for (nm in names(extra))
    df[[nm]] <- round(extra[[nm]][cells], 3)
  df
}

.tile_heatmap <- function(M, title, limits = NULL,
                          overlay_mask = NULL, text = TRUE) {
  .require_ggplot()
  plot_data <- .matrix_to_long(M)
  p <- ggplot2::ggplot(plot_data,
                       ggplot2::aes(component, variable, fill = value)) +
    ggplot2::geom_tile()
  if (isTRUE(text))
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.2f", value)), size = 3)
  p <- if (is.null(limits)) {
    max_abs <- max(abs(M), na.rm = TRUE)
    p + ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white",
                                      high = "#B2182B", midpoint = 0, limits = c(-max_abs, max_abs))
  } else {
    p + ggplot2::scale_fill_gradient(low = "#F7F7F7", high = "#2166AC",
                                     limits = limits)
  }
  if (!is.null(overlay_mask)) {
    overlay <- plot_data[as.vector(overlay_mask), , drop = FALSE]
    p <- p + ggplot2::geom_point(data = overlay,
                                 ggplot2::aes(component, variable),
                                 shape = 4, size = 2.5, color = "black")
  }
  p + ggplot2::labs(title = title, x = "Component", y = "") +
    ggplot2::theme_minimal()
}

# --- print ---
#' @export
print.boot_loadings <- function(x, ..., plot = FALSE, plot_type = "all") {
  .print_header(x)
  print(round(x$mean_loadings, 3))
  if (isTRUE(plot)) plot(x, type = plot_type)
  invisible(x)
}

# --- summary (yorum özellikleri + opsiyonel bölüm grafikleri) ---
#' @export
summary.boot_loadings <- function(object, ...,
                                  which = c("mean", "sd", "ci", "sign"),
                                  top = NULL, component = FALSE,
                                  significant = FALSE, unstable = FALSE,
                                  interpret = FALSE, full = FALSE,
                                  threshold = 0.3, sign_threshold = 0.8,
                                  sd_threshold = NULL,
                                  plot = FALSE, plot_type = "all") {
  which <- match.arg(which, several.ok = TRUE)
  if (isTRUE(full)) {
    top <- if (is.null(top)) 3L else top
    component <- significant <- unstable <- interpret <- TRUE
  }

  # plot spec: FALSE/NULL → none; TRUE → plot_type; character vector → explicit
  if (isFALSE(plot) || is.null(plot)) plot_spec <- character(0)
  else if (isTRUE(plot)) plot_spec <- plot_type
  else plot_spec <- as.character(plot)

  plot_main   <- intersect(plot_spec, c("all", "scree", "loadings",
                                        "ci", "sign", "biplot"))
  plot_top_f  <- "top"         %in% plot_spec
  plot_comp_f <- "component"   %in% plot_spec
  plot_sig_f  <- "significant" %in% plot_spec
  plot_uns_f  <- "unstable"    %in% plot_spec

  .print_header(object, title = "Summary: Bootstrap PCA Loadings",
                details = FALSE)

  section_map <- list(
    mean = "mean_loadings", sd = "sd_loadings",
    ci   = c("ci_lower", "ci_upper"), sign = "sign_consistency"
  )
  for (field in unlist(section_map[which], use.names = FALSE)) {
    cat(field, ":\n"); print(round(object[[field]], 3)); cat("\n")
  }

  if (!is.null(top)) {
    top_table <- .top_loadings_df(object, n = top, threshold = threshold)
    cat("Top loadings (n =", top, ", threshold =", threshold, "):\n")
    if (is.null(top_table) || nrow(top_table) == 0)
      cat("  (esigi gecen yuk yok)\n") else print(top_table)
    cat("\n")
    if (plot_top_f)
      print(.plot_top_loadings(object, n = top, threshold = threshold))
  }

  if (isTRUE(component)) {
    cat("Component summary:\n"); print(.component_summary_df(object)); cat("\n")
    if (plot_comp_f) print(.plot_component_summary(object))
  }

  if (isTRUE(significant)) {
    significant_table <- .significant_df(object)
    cat("Significant loadings (CI excludes 0):",
        nrow(significant_table), "cells\n")
    if (nrow(significant_table) > 0) print(significant_table)
    cat("\n")
    if (plot_sig_f) print(.plot_significant(object))
  }

  if (isTRUE(unstable)) {
    unstable_table <- .unstable_df(object,
                                   sign_threshold = sign_threshold,
                                   sd_threshold = sd_threshold)
    message_text <- paste0(
      "Unstable loadings (sign_cons < ", sign_threshold,
      if (!is.null(sd_threshold))
        paste0(", sd > ", sd_threshold) else "", ")"
    )
    cat(message_text, ":", nrow(unstable_table), "cells\n")
    if (nrow(unstable_table) > 0) print(unstable_table)
    cat("\n")
    if (plot_uns_f)
      print(.plot_unstable(object, sign_threshold, sd_threshold))
  }

  if (isTRUE(interpret))
    .interpret_lines(object, top = if (is.null(top)) 3L else top,
                     threshold = threshold)

  if (length(plot_main) > 0)
    for (single_type in plot_main) plot(object, type = single_type)

  invisible(object)
}

# --- summary/interpret helpers ---
.top_loadings_df <- function(x, n = 3, threshold = NULL) {
  loadings_matrix <- x$mean_loadings
  rows <- lapply(seq_len(ncol(loadings_matrix)), function(component_index) {
    values <- loadings_matrix[, component_index]
    indices <- .top_indices(values, n, threshold)
    if (length(indices) == 0) return(NULL)
    data.frame(
      component = colnames(loadings_matrix)[component_index],
      variable  = rownames(loadings_matrix)[indices],
      loading   = round(values[indices], 3),
      ci_lo     = round(x$ci_lower[indices, component_index], 3),
      ci_hi     = round(x$ci_upper[indices, component_index], 3),
      sign_cons = round(x$sign_consistency[indices, component_index], 3),
      stringsAsFactors = FALSE
    )
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0)
    return(.empty_df("component", "variable", "loading",
                     "ci_lo", "ci_hi", "sign_cons"))
  do.call(rbind, rows)
}

.component_summary_df <- function(x) {
  std_dev    <- x$pca_reference$sdev
  variance   <- std_dev^2
  proportion <- variance / sum(variance)
  loadings_matrix <- x$mean_loadings
  n_components <- ncol(loadings_matrix)
  data.frame(
    component  = colnames(loadings_matrix),
    eigenvalue = round(variance[seq_len(n_components)], 3),
    prop_var   = round(proportion[seq_len(n_components)], 3),
    cum_var    = round(cumsum(proportion[seq_len(n_components)]), 3),
    n_strong   = colSums(abs(loadings_matrix) > 0.3, na.rm = TRUE),
    mean_sd    = round(colMeans(x$sd_loadings, na.rm = TRUE), 3),
    mean_sign  = round(colMeans(x$sign_consistency, na.rm = TRUE), 3),
    stringsAsFactors = FALSE
  )
}

.significant_df <- function(x) {
  cells <- which(.significant_mask(x), arr.ind = TRUE)
  if (nrow(cells) == 0)
    return(.empty_df("component", "variable", "mean",
                     "ci_lo", "ci_hi", "sign_cons"))
  .cell_df(x, cells, list(
    ci_lo = x$ci_lower, ci_hi = x$ci_upper, sign_cons = x$sign_consistency
  ))
}

.unstable_df <- function(x, sign_threshold = 0.8, sd_threshold = NULL) {
  cells <- which(.unstable_mask(x, sign_threshold, sd_threshold), arr.ind = TRUE)
  if (nrow(cells) == 0)
    return(.empty_df("component", "variable", "mean", "sd", "sign_cons"))
  .cell_df(x, cells, list(
    sd = x$sd_loadings, sign_cons = x$sign_consistency
  ))
}

.interpret_lines <- function(x, top = 3, threshold = 0.3) {
  loadings_matrix <- x$mean_loadings
  for (component_index in seq_len(ncol(loadings_matrix))) {
    values <- loadings_matrix[, component_index]
    indices <- .top_indices(values, top, threshold)
    cat(sprintf("\n%s (yuk esigi %.2f):\n",
                colnames(loadings_matrix)[component_index], threshold))
    if (length(indices) == 0) { cat("  guclu yuk yok\n"); next }
    for (variable_index in indices) {
      direction <- if (values[variable_index] > 0) "+" else "-"
      cat(sprintf("  %s %s (%.2f, CI [%.2f, %.2f], sign %.2f)\n",
                  direction,
                  rownames(loadings_matrix)[variable_index],
                  values[variable_index],
                  x$ci_lower[variable_index, component_index],
                  x$ci_upper[variable_index, component_index],
                  x$sign_consistency[variable_index, component_index]))
    }
  }
  invisible(x)
}

# --- section plot helpers (surface 2) ---
.plot_top_loadings <- function(x, n = 3, threshold = NULL) {
  .require_ggplot()
  top_table <- .top_loadings_df(x, n = n, threshold = threshold)
  if (is.null(top_table) || nrow(top_table) == 0) {
    message("No top loadings to plot.")
    return(invisible(NULL))
  }
  top_table$variable <- factor(top_table$variable,
                               levels = rev(unique(top_table$variable)))
  top_table$sign <- ifelse(top_table$loading >= 0, "+", "-")
  ggplot2::ggplot(top_table,
                  ggplot2::aes(x = loading, y = variable, fill = sign)) +
    ggplot2::geom_col() +
    ggplot2::geom_vline(xintercept = 0, linetype = 2) +
    ggplot2::scale_fill_manual(values = c("+" = "#B2182B", "-" = "#2166AC"),
                               guide = "none") +
    ggplot2::facet_wrap(~ component, scales = "free_x") +
    ggplot2::labs(title = "Top Loadings", x = "Loading", y = "") +
    ggplot2::theme_minimal()
}

.plot_component_summary <- function(x) {
  .require_ggplot()
  component_table <- .component_summary_df(x)
  ggplot2::ggplot(component_table, ggplot2::aes(x = component)) +
    ggplot2::geom_col(ggplot2::aes(y = prop_var), fill = "#2166AC") +
    ggplot2::geom_line(ggplot2::aes(y = cum_var, group = 1),
                       color = "#B2182B") +
    ggplot2::geom_point(ggplot2::aes(y = cum_var),
                        color = "#B2182B", size = 2) +
    ggplot2::labs(title = "Variance Explained",
                  x = "Component", y = "Proportion") +
    ggplot2::theme_minimal()
}

.plot_significant <- function(x) {
  .tile_heatmap(x$mean_loadings,
                "Significant Loadings (CI excludes 0)",
                overlay_mask = .significant_mask(x), text = FALSE)
}

.plot_unstable <- function(x, sign_threshold = 0.8, sd_threshold = NULL) {
  .tile_heatmap(x$sign_consistency, "Unstable Loadings",
                limits = c(0, 1),
                overlay_mask = .unstable_mask(x, sign_threshold, sd_threshold),
                text = FALSE)
}

# --- surface 1: PCA plots (plot.boot_loadings) ---
#' @export
plot.boot_loadings <- function(x,
                               type = c("all", "scree", "loadings",
                                        "ci", "sign", "biplot"),
                               components = NULL) {
  type <- match.arg(type)
  .require_ggplot()

  pick <- function(matrix_data) {
    if (is.null(components)) matrix_data
    else matrix_data[, components, drop = FALSE]
  }

  plot_scree <- function() {
    variance <- x$pca_reference$sdev^2
    ggplot2::ggplot(data.frame(index = seq_along(variance),
                               variance = variance),
                    ggplot2::aes(index, variance)) +
      ggplot2::geom_line() + ggplot2::geom_point(size = 2) +
      ggplot2::labs(title = "Scree", x = "Component", y = "Variance") +
      ggplot2::theme_minimal()
  }

  plot_loadings <- function()
    .tile_heatmap(pick(x$mean_loadings), "Mean Loadings")

  plot_sign <- function()
    .tile_heatmap(pick(x$sign_consistency), "Sign Consistency", c(0, 1))

  plot_ci <- function() {
    mean_matrix      <- pick(x$mean_loadings)
    ci_lower_matrix  <- pick(x$ci_lower)
    ci_upper_matrix  <- pick(x$ci_upper)
    plot_data <- data.frame(
      variable  = rep(rownames(mean_matrix), times = ncol(mean_matrix)),
      component = rep(colnames(mean_matrix), each  = nrow(mean_matrix)),
      mean = as.vector(mean_matrix),
      lo   = as.vector(ci_lower_matrix),
      hi   = as.vector(ci_upper_matrix)
    )
    plot_data$variable  <- factor(plot_data$variable,
                                  levels = rev(rownames(mean_matrix)))
    plot_data$component <- factor(plot_data$component,
                                  levels = colnames(mean_matrix))
    plot_object <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(x = mean, y = variable, color = mean >= 0)
    ) +
      ggplot2::geom_vline(xintercept = 0, linetype = 2) +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi),
                             orientation = "y", width = 0.2) +
      ggplot2::geom_point(size = 2) +
      ggplot2::scale_color_manual(values = c("#B2182B", "#2166AC"),
                                  guide = "none") +
      ggplot2::labs(x = "Loading (95% CI)", y = "") +
      ggplot2::theme_minimal()
    if (ncol(mean_matrix) > 1)
      plot_object + ggplot2::facet_wrap(~ component, scales = "free_x")
    else
      plot_object + ggplot2::labs(title = colnames(mean_matrix)[1])
  }

  plot_biplot <- function() {
    pca <- x$pca_reference
    if (ncol(pca$x) < 2) stop("biplot requires at least 2 components.")
    observations <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2])
    scale_factor <- min(
      max(abs(observations$PC1)) / max(abs(pca$rotation[, 1])),
      max(abs(observations$PC2)) / max(abs(pca$rotation[, 2]))
    )
    variable_vectors <- data.frame(
      variable = rownames(pca$rotation),
      PC1 = pca$rotation[, 1] * scale_factor,
      PC2 = pca$rotation[, 2] * scale_factor
    )
    ggplot2::ggplot() +
      ggplot2::geom_point(data = observations,
                          ggplot2::aes(PC1, PC2), alpha = 0.4) +
      ggplot2::geom_segment(
        data = variable_vectors,
        ggplot2::aes(0, 0, xend = PC1, yend = PC2),
        arrow = grid::arrow(length = grid::unit(0.2, "cm")),
        color = "#B2182B"
      ) +
      ggplot2::geom_text(data = variable_vectors,
                         ggplot2::aes(PC1, PC2, label = variable),
                         color = "#B2182B", size = 3, vjust = -0.5) +
      ggplot2::labs(title = "PCA Biplot", x = "PC1", y = "PC2") +
      ggplot2::theme_minimal()
  }

  plot_object <- switch(type,
                        scree    = plot_scree(),
                        loadings = plot_loadings(),
                        ci       = plot_ci(),
                        sign     = plot_sign(),
                        biplot   = plot_biplot(),
                        all      = {
                          plot_list <- list(plot_scree(), plot_loadings(),
                                            plot_ci(), plot_sign())
                          if (requireNamespace("patchwork", quietly = TRUE)) {
                            patchwork::wrap_plots(plot_list, ncol = 2)
                          } else {
                            for (single_plot in plot_list) print(single_plot)
                            return(invisible(x))
                          }
                        })

  print(plot_object)
  invisible(plot_object)
}

# --- report ---
#' @export
report.boot_loadings <- function(x, ..., table = TRUE, plot = TRUE,
                                 plot_type = "all", full = FALSE) {
  if (isTRUE(table)) {
    if (isTRUE(full)) summary(x, full = TRUE, plot = FALSE)
    else summary(x, plot = FALSE)
  }
  if (!isFALSE(plot)) {
    if (isTRUE(plot)) plot(x, type = plot_type)
    else plot(x, type = plot)
  }
  invisible(x)
}
