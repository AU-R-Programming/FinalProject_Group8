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
  
  # create plot
  
  plot(
    ...,
    ...
  )
  
  # add retained information
  
  lines(
    ...,
    ...
  )
  
  points(
    ...,
    ...
  )
  
  legend(
    ...
  )
  
  invisible(x)
  
}