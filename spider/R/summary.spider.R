#' Summarize a Spider Object Across Dimensions
#'
#' Prints metadata (reproducibility settings, completed depth, stopping reason,
#' and warnings) along with a dimension-by-dimension summary showing evaluated
#' and retained model counts, retention thresholds, and the best-scoring model
#' and criterion value in each populated dimension.
#'
#' @param object An object of class `"spider"` returned by [spider()].
#' @param ... Additional arguments passed to or from other summary methods
#'   (currently unused).
#'
#' @return Invisibly returns `object`.
#'
#' @examples
#' set.seed(42)
#' X <- matrix(rnorm(60 * 4), nrow = 60, ncol = 4)
#' y <- 2 * X[, 1] - X[, 2] + rnorm(60)
#' fit <- spider(y = y, X = X, p_max = 2, q = 0.5)
#' summary(fit)
#'
#' @export
summary.spider <- function(object, ...) {
  
  cat("\n")
  cat("SPIDER Summary\n")
  cat("==============\n\n")
  
  # metadata section
  
  
  cat("Reproducibility\n")
  cat("  Seed:", object$meta$reproducibility$seed, "\n")
  cat("  Quantile type:", object$meta$reproducibility$quantile_type, "\n")
  cat("Completed depth:", object$meta$completed_depth, "\n")
  cat("Stopping reason:", object$meta$stopping_reason, "\n")
  if (length(object$meta$warnings) == 0) {
    cat("Warnings: None\n")
  } else {
    cat("Warnings:\n")
    for (w in object$meta$warnings) {
      cat("  -", w, "\n")
    }
    
  }
  
  cat("\n")
  
  # dimension-by-dimension summary
  
  for (d in seq_along(object$group)) {
    
    if (is.null(object$group[[d]])) {
      next
    }
    
    d_models <- nrow(object$group[[d]])
    d_retained <- length(object$selected_group[[d]])
    best_criterion <- min(object$criteria[[d]])
    best_model_row <- which.min(object$criteria[[d]])
    best_model <- object$group[[d]][best_model_row, ]
    
    cat(
      "Dimension ", d, "\n",
      "\n",
      "  Evaluated model(s): ", d_models, "\n",
      "  Retained model(s): ", d_retained, "\n",
      "  Threshold: ", round(object$thresholds[d], 1), "\n\n",
      "  Best model: ", paste0("{", paste(paste0("X", best_model), collapse = ", "),"}"), "\n",
      "  Best criterion: ", round(best_criterion, digits = 2), "\n",
      sep = ""
      
    )
    cat("\n")
    
  }
  
  
  invisible(object)
  
}


