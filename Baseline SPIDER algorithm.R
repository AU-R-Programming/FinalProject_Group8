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
  if(p_max > ncol(X)){
    stop("p_max is larger than the amount of predictors")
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
  threshold <- numeric(length = p_max)
  
  # Dimension 1 
  
  p <- ncol(X)
  group[[1]] <- matrix(1:p, ncol = 1)
  criteria[[1]] <- numeric(p)
  
  for (j in 1:p) {
    
    model <- lm(y ~ X[, j])
    
    criteria[[1]][j] <- eval_func(model)
    
  }
  
  threshold[1] <- quantile(criteria[[1]],probs = q,type = quantile_type) #quantile type 7 is the default, our function sets the default to 1
  selected_group[[1]] <- which(criteria[[1]] <= threshold[1])
  id_screening <- group[[1]][selected_group[[1]], 1]
 
  # Dimensions 2 - p_max
  
  for(d in 2:p_max){
    
    parents <- group[[d - 1]][selected_group[[d - 1]], ,drop=FALSE]
    children <- list()
    
  for(i in 1:nrow(parents)){
    
    parent <- parents[i, ]
    addable <- setdiff(id_screening,parent) #[@gfg_vector_difference]
    
  for(j in addable){
    
    child <- c(parent, j)
    
  }  
    
  }
  
  
}




