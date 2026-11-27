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


