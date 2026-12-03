print.spider <- function(x, ...) {
  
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

