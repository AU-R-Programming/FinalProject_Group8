plot.spider <- function(x, ...) {
  
  n_dimensions <- length(x$group)
  
  dimensions <- numeric(n_dimensions)
  evaluated <- numeric(n_dimensions)
  retained <- numeric(n_dimensions)
  
  for(d in seq_along(x$group)){
    
    if(is.null(x$group[[d]])){
      next
    }
    
    dimensions[d] <- d
    evaluated[d] <- nrow(x$group[[d]])
    retained[d] <- length(x$selected_group[[d]])
    
  }
  
  plot(
    x = dimensions,
    y = evaluated,
    type = "b",
    pch = 20,
    col = "cornflowerblue",
    lwd = 2,
    ylim = c(0, max(c(evaluated, retained), na.rm = TRUE) * 1.1),
    xlab = "Model Dimension",
    ylab = "Number of Models",
    main = "Evaluated vs. Retained Models by Dimension",
    ...
  )
  
  lines(
    x = dimensions,
    y = retained,
    type = "b",
    col = "deeppink1",
    lwd = 2,
    lty = 1
  )
  

  points(
    x = dimensions,
    y = retained,
    pch = 1,
    col = "deeppink1",
    cex = 1
  )
  
  legend(
    x = "topright",
    legend = c("Evaluated", "Retained"),
    col = c("cornflowerblue", "deeppink1"),
    lty = c(1, 1),
    pch = c(20, 1),
    lwd = 2,
    bty = "n"
  )
  invisible(x)
  
}


