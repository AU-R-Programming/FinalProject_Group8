spider <- function(
   y,
   X,
   p_max,
   q,
   m = NULL,
   family = "gaussian", 
   eval_func = AIC, 
   seed = 123, 
   quantile_type = 1
){
  #Validate inputs
  
  if(!is.numeric(y)){
    stop("y is not numeric")
  }
  if(!is.matrix(X)){
    stop("X is not a matrix")
  }
  if (length(y) != nrow(X)) {
    stop("length(y) must equal nrow(X)")
  }
  if (!is.numeric(p_max) || length(p_max) != 1) {
    stop("p_max must be a single numeric value")
  }
  if (p_max < 1) {
    stop("p_max must be at least 1")
  }
  if(ncol(X) > p_max){
    stop("p_max is not set to the largest value")
  }
  if(q <= 0 || q >= 1){
    stop("q does not fall between 0 and 1")
  }
  if (!is.null(m) && m < 0){
    stop("m is a negative number")
  }
  if (family != "gaussian"){
    stop("family must be gaussian")
  }
  
  # preallocating group, criteria, and selected_group [@so_preallocate_list]
  
  group <- vector("list", length = p_max)
  criteria <- vector("list", length = p_max)
  selected_group <- vector("list", length = p_max)
  
  
  
}



