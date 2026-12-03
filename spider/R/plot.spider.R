#' Plot Evaluated and Retained Models Across Dimensions
#'
#' Plots the number of evaluated and retained candidate models across model
#' dimensions for a `"spider"` object, connecting both series with solid lines
#' and adding a legend.
#'
#' @param x An object of class `"spider"` returned by [spider()].
#' @param ... Additional graphical parameters passed to [graphics::plot()].
#'
#' @return Invisibly returns `x`.
#'
#' @examples
#' set.seed(42)
#' X <- matrix(rnorm(60 * 4), nrow = 60, ncol = 4)
#' y <- 2 * X[, 1] - X[, 2] + rnorm(60)
#' fit <- spider(y = y, X = X, p_max = 2, q = 0.5)
#' plot(fit)
#'
#' @importFrom graphics legend lines plot points
#' @export
plot.spider <- function(x, ...) {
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


