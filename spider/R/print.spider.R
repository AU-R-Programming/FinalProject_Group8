#' Print a Summary Header and Dimension Counts for a Spider Object
#'
#' Displays metadata (completed depth, stopping reason, warnings, and
#' reproducibility settings) along with the number of evaluated and retained
#' models for each populated dimension of a `"spider"` object.
#'
#' @param x An object of class `"spider"` returned by [spider()].
#' @param ... Additional arguments passed to or from other print methods
#'   (currently unused).
#'
#' @return Invisibly returns `x`.
#'
#' @examples
#' set.seed(42)
#' X <- matrix(rnorm(60 * 4), nrow = 60, ncol = 4)
#' y <- 2 * X[, 1] - X[, 2] + rnorm(60)
#' fit <- spider(y = y, X = X, p_max = 2, q = 0.5)
#' print(fit)
#'
#' @export
print.spider <- function(x, ...) 
  
  cat("\n")
  cat("SPIDER Object\n")
  cat("-------------\n")
  cat("\n")
  cat("Metadata\n")
  cat("\n")
  cat("Completed depth:", x$meta$completed_depth, "\n")
  cat("Stopping reason:", x$meta$stopping_reason, "\n")
  if (length(x$meta$warnings) == 0) {
    cat("Warnings: None\n")
  } else {
    cat("Warnings:\n")
    for (w in x$meta$warnings) {
      cat("  -", w, "\n")
    }
    
  }
  cat("Reproducibility\n")
  cat("  Seed:", x$meta$reproducibility$seed, "\n")
  cat("  Quantile type:", x$meta$reproducibility$quantile_type, "\n")
  cat("\n")
  cat("-------------\n")
  cat("\n")
  cat("Dimensions\n")
  cat("\n")
  
  for (d in seq_along(x$group)) {
    
    if (is.null(x$group[[d]])) {
      next
    }
    
    d_models <- nrow(x$group[[d]])
    
    d_retained <- length(x$selected_group[[d]])
    
    cat(
      "Dimension", d, ":",
      d_models, "model(s),",
      d_retained, "retained\n"
    )
    
  }
  
  invisible(x)
  
}

