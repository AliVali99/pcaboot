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

  if (is.data.frame(data))
    data <- data[, vapply(data, is.numeric, logical(1)), drop = FALSE]
  data <- as.matrix(data)
  if (!is.numeric(data)) stop("data must be numeric.")

  data <- .impute_na(data, na_action, k_nn)

  n_obs  <- nrow(data)
  n_vars <- ncol(data)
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
  if (is.null(variable_names))
    variable_names <- paste0("V", seq_len(n_vars))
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

# --- print ---
#' @export
print.boot_loadings <- function(x, ..., plot = FALSE, plot_type = "all") {
  cat("\nBootstrap PCA Loadings\n======================\n")
  cat("Bootstrap runs :", x$n_ok, "of", x$n_boot, "\n")
  if (!is.null(x$n_failed) && x$n_failed > 0)
    cat("Failed runs    :", x$n_failed, "\n")
  cat("Variables      :", nrow(x$mean_loadings), "\n")
  cat("Components     :", ncol(x$mean_loadings), "\n")
  if (!is.null(x$rotate) && x$rotate != "none")
    cat("Rotation       :", x$rotate, "\n")
  cat("NA handling    :", x$na_action, "\n\n")
  print(round(x$mean_loadings, 3))
  if (isTRUE(plot)) plot(x, type = plot_type)
  invisible(x)
}

# --- summary (yorum özellikleri + opsiyonel bölüm grafikleri) ---
#' @export
summary.boot_loadings <- function(object, ...,
                                  which = c("mean", "sd", "ci", "sign"),
                                  top = NULL,
                                  component = FALSE,
                                  significant = FALSE,
                                  unstable = FALSE,
                                  interpret = FALSE,
                                  full = FALSE,
                                  threshold = 0.3,
                                  sign_threshold = 0.8,
                                  sd_threshold = NULL,
                                  plot = FALSE,
                                  plot_type = "all",
                                  plots = FALSE,
                                  plot_top = FALSE,
                                  plot_component = FALSE,
                                  plot_significant = FALSE,
                                  plot_unstable = FALSE) {
  which <- match.arg(which, several.ok = TRUE)
  if (isTRUE(full)) {
    top <- if (is.null(top)) 3L else top
    component <- significant <- unstable <- interpret <- TRUE
  }
  if (isTRUE(plots)) {
    plot_top <- plot_component <- plot_significant <- plot_unstable <- TRUE
  }

  cat("\nSummary: Bootstrap PCA Loadings\n")
  cat("===============================\n")
  cat("Bootstrap runs :", object$n_ok, "of", object$n_boot, "\n")
  if (!is.null(object$n_failed) && object$n_failed > 0)
    cat("Failed runs    :", object$n_failed, "\n")
  cat("Variables      :", nrow(object$mean_loadings), "\n")
  cat("Components     :", ncol(object$mean_loadings), "\n\n")

  section_map <- list(
    mean = "mean_loadings",
    sd   = "sd_loadings",
    ci   = c("ci_lower", "ci_upper"),
    sign = "sign_consistency"
  )
  for (section in which) {
    for (field in section_map[[section]]) {
      cat(field, ":\n")
      print(round(object[[field]], 3))
      cat("\n")
    }
  }

  if (!is.null(top)) {
    top_table <- .top_loadings_df(object, n = top, threshold = threshold)
    cat("Top loadings (n =", top, ", threshold =", threshold, "):\n")
    if (is.null(top_table) || nrow(top_table) == 0)
      cat("  (esigi gecen yuk yok)\n")
    else
      print(top_table)
    cat("\n")
    if (isTRUE(plot_top))
      print(.plot_top_loadings(object, n = top, threshold = threshold))
  }

  if (isTRUE(component)) {
    cat("Component summary:\n")
    print(.component_summary_df(object))
    cat("\n")
    if (isTRUE(plot_component))
      print(.plot_component_summary(object))
  }

  if (isTRUE(significant)) {
    significant_table <- .significant_df(object)
    cat("Significant loadings (CI excludes 0):",
        nrow(significant_table), "cells\n")
    if (nrow(significant_table) > 0) print(significant_table)
    cat("\n")
    if (isTRUE(plot_significant))
      print(.plot_significant(object))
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
    if (isTRUE(plot_unstable))
      print(.plot_unstable(object, sign_threshold, sd_threshold))
  }

  if (isTRUE(interpret)) {
    .interpret_lines(object,
                     top = if (is.null(top)) 3L else top,
                     threshold = threshold)
  }

  if (isTRUE(plot)) plot(object, type = plot_type)
  invisible(object)
}

# --- summary/interpret iç yardımcıları ---
.top_loadings_df <- function(x, n = 3, threshold = NULL) {
  loadings_matrix <- x$mean_loadings
  rows <- lapply(seq_len(ncol(loadings_matrix)), function(component_index) {
    values <- loadings_matrix[, component_index]
    ordering <- order(abs(values), decreasing = TRUE)
    indices <- ordering[seq_len(min(n, length(ordering)))]
    if (!is.null(threshold))
      indices <- indices[abs(values[indices]) >= threshold]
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
    return(data.frame(component = character(0), variable = character(0),
                      loading = numeric(0), ci_lo = numeric(0),
                      ci_hi = numeric(0), sign_cons = numeric(0),
                      stringsAsFactors = FALSE))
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
  lower <- x$ci_lower
  upper <- x$ci_upper
  significant_mask <- (lower > 0) | (upper < 0)
  significant_mask[is.na(significant_mask)] <- FALSE
  cells <- which(significant_mask, arr.ind = TRUE)
  if (nrow(cells) == 0)
    return(data.frame(component = character(0), variable = character(0),
                      mean = numeric(0), ci_lo = numeric(0),
                      ci_hi = numeric(0), sign_cons = numeric(0),
                      stringsAsFactors = FALSE))
  data.frame(
    component = colnames(lower)[cells[, 2]],
    variable  = rownames(lower)[cells[, 1]],
    mean      = round(x$mean_loadings[cells], 3),
    ci_lo     = round(lower[cells], 3),
    ci_hi     = round(upper[cells], 3),
    sign_cons = round(x$sign_consistency[cells], 3),
    stringsAsFactors = FALSE
  )
}

.unstable_df <- function(x, sign_threshold = 0.8, sd_threshold = NULL) {
  sign_matrix <- x$sign_consistency
  sd_matrix   <- x$sd_loadings
  flag_mask <- sign_matrix < sign_threshold
  if (!is.null(sd_threshold))
    flag_mask <- flag_mask | (sd_matrix > sd_threshold)
  flag_mask[is.na(flag_mask)] <- FALSE
  cells <- which(flag_mask, arr.ind = TRUE)
  if (nrow(cells) == 0)
    return(data.frame(component = character(0), variable = character(0),
                      mean = numeric(0), sd = numeric(0),
                      sign_cons = numeric(0), stringsAsFactors = FALSE))
  data.frame(
    component = colnames(sign_matrix)[cells[, 2]],
    variable  = rownames(sign_matrix)[cells[, 1]],
    mean      = round(x$mean_loadings[cells], 3),
    sd        = round(sd_matrix[cells], 3),
    sign_cons = round(sign_matrix[cells], 3),
    stringsAsFactors = FALSE
  )
}

.interpret_lines <- function(x, top = 3, threshold = 0.3) {
  loadings_matrix <- x$mean_loadings
  for (component_index in seq_len(ncol(loadings_matrix))) {
    values <- loadings_matrix[, component_index]
    ordering <- order(abs(values), decreasing = TRUE)
    indices <- ordering[seq_len(min(top, length(ordering)))]
    indices <- indices[abs(values[indices]) >= threshold]
    cat(sprintf("\n%s (yuk esigi %.2f):\n",
                colnames(loadings_matrix)[component_index], threshold))
    if (length(indices) == 0) {
      cat("  guclu yuk yok\n")
      next
    }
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

# --- section plot helpers (ggplot2) ---
.plot_top_loadings <- function(x, n = 3, threshold = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is required for plotting.")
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
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is required for plotting.")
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
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is required for plotting.")
  loadings_matrix <- x$mean_loadings
  lower <- x$ci_lower
  upper <- x$ci_upper
  significant_mask <- (lower > 0) | (upper < 0)
  significant_mask[is.na(significant_mask)] <- FALSE
  plot_data <- as.data.frame(as.table(loadings_matrix))
  names(plot_data) <- c("variable", "component", "value")
  plot_data$significant <- as.vector(significant_mask)
  plot_data$variable <- factor(plot_data$variable,
                               levels = rev(rownames(loadings_matrix)))
  plot_data$component <- factor(plot_data$component,
                                levels = colnames(loadings_matrix))
  ggplot2::ggplot(plot_data,
                  ggplot2::aes(component, variable)) +
    ggplot2::geom_tile(ggplot2::aes(fill = value)) +
    ggplot2::geom_point(data = plot_data[plot_data$significant, ,
                                         drop = FALSE],
                        ggplot2::aes(component, variable),
                        shape = 4, size = 2.5, color = "black") +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white",
                                  high = "#B2182B", midpoint = 0) +
    ggplot2::labs(title = "Significant Loadings (CI excludes 0)",
                  x = "Component", y = "") +
    ggplot2::theme_minimal()
}

.plot_unstable <- function(x, sign_threshold = 0.8, sd_threshold = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is required for plotting.")
  sign_matrix <- x$sign_consistency
  sd_matrix   <- x$sd_loadings
  flag_mask <- sign_matrix < sign_threshold
  if (!is.null(sd_threshold))
    flag_mask <- flag_mask | (sd_matrix > sd_threshold)
  flag_mask[is.na(flag_mask)] <- FALSE
  plot_data <- as.data.frame(as.table(sign_matrix))
  names(plot_data) <- c("variable", "component", "sign_cons")
  plot_data$unstable <- as.vector(flag_mask)
  plot_data$variable <- factor(plot_data$variable,
                               levels = rev(rownames(sign_matrix)))
  plot_data$component <- factor(plot_data$component,
                                levels = colnames(sign_matrix))
  ggplot2::ggplot(plot_data,
                  ggplot2::aes(component, variable, fill = sign_cons)) +
    ggplot2::geom_tile() +
    ggplot2::geom_point(data = plot_data[plot_data$unstable, ,
                                         drop = FALSE],
                        ggplot2::aes(component, variable),
                        shape = 4, size = 2.5, color = "black") +
    ggplot2::scale_fill_gradient(low = "#F7F7F7", high = "#2166AC",
                                 limits = c(0, 1)) +
    ggplot2::labs(title = "Unstable Loadings",
                  x = "Component", y = "") +
    ggplot2::theme_minimal()
}

# --- plots (ggplot2) ---
#' @export
plot.boot_loadings <- function(x,
                               type = c("all", "scree", "loadings",
                                        "ci", "sign", "biplot"),
                               components = NULL) {
  type <- match.arg(type)
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is required for plotting.")

  pick <- function(matrix_data) {
    if (is.null(components)) matrix_data
    else matrix_data[, components, drop = FALSE]
  }
  to_long_df <- function(matrix_data) {
    plot_data <- as.data.frame(as.table(matrix_data))
    names(plot_data) <- c("variable", "component", "value")
    plot_data$variable  <- factor(plot_data$variable,
                                  levels = rev(rownames(matrix_data)))
    plot_data$component <- factor(plot_data$component,
                                  levels = colnames(matrix_data))
    plot_data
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

  plot_loadings <- function() {
    matrix_data <- pick(x$mean_loadings)
    plot_data   <- to_long_df(matrix_data)
    max_abs     <- max(abs(matrix_data))
    ggplot2::ggplot(plot_data,
                    ggplot2::aes(component, variable, fill = value)) +
      ggplot2::geom_tile() +
      ggplot2::geom_text(
        ggplot2::aes(label = sprintf("%.2f", value)), size = 3
      ) +
      ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white",
                                    high = "#B2182B", midpoint = 0,
                                    limits = c(-max_abs, max_abs)) +
      ggplot2::labs(title = "Mean Loadings", x = "Component", y = "") +
      ggplot2::theme_minimal()
  }

  plot_sign <- function() {
    plot_data <- to_long_df(pick(x$sign_consistency))
    ggplot2::ggplot(plot_data,
                    ggplot2::aes(component, variable, fill = value)) +
      ggplot2::geom_tile() +
      ggplot2::geom_text(
        ggplot2::aes(label = sprintf("%.2f", value)), size = 3
      ) +
      ggplot2::scale_fill_gradient(low = "#F7F7F7", high = "#2166AC",
                                   limits = c(0, 1)) +
      ggplot2::labs(title = "Sign Consistency", x = "Component", y = "") +
      ggplot2::theme_minimal()
  }

  plot_ci <- function() {
    mean_matrix      <- pick(x$mean_loadings)
    ci_lower_matrix  <- pick(x$ci_lower)
    ci_upper_matrix  <- pick(x$ci_upper)
    plot_data <- do.call(rbind, lapply(seq_len(ncol(mean_matrix)),
                                       function(component_index) data.frame(
                                         variable  = rownames(mean_matrix),
                                         component = colnames(mean_matrix)[component_index],
                                         mean      = mean_matrix[, component_index],
                                         lo        = ci_lower_matrix[, component_index],
                                         hi        = ci_upper_matrix[, component_index]
                                       )))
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
      PC1      = pca$rotation[, 1] * scale_factor,
      PC2      = pca$rotation[, 2] * scale_factor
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
                        }
  )

  print(plot_object)
  invisible(plot_object)
}

# --- report kısayolu ---
#' @export
report.boot_loadings <- function(x, ..., table = TRUE, plot = TRUE,
                                 plot_type = "all",
                                 full = FALSE,
                                 plots = FALSE) {
  if (isTRUE(table)) {
    if (isTRUE(full)) summary(x, full = TRUE, plots = plots)
    else summary(x, plots = plots)
  }
  if (isTRUE(plot)) plot(x, type = plot_type)
  invisible(x)
}
