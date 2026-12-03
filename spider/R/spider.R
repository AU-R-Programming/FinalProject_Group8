#' Fit a Screened Subset Search Across Model Dimensions
#'
#' Evaluates candidate linear regression models across dimensions `1` through
#' `p_max` using a screening set of predictors selected at dimension 1,
#' retaining top-scoring models at each depth according to a quantile threshold.
#'
#' @param y A numeric response vector of length `nrow(X)`.
#' @param X A numeric predictor matrix with rows matching `length(y)`.
#' @param p_max A single integer/numeric value giving the maximum model
#'   dimension (number of predictors) to evaluate; must be between `1` and
#'   `ncol(X)`.
#' @param q A numeric quantile probability strictly between `0` and `1` used to
#'   set the retention threshold at each dimension (`criteria <= threshold`).
#' @param m Optional positive integer/numeric cap on the number of candidate
#'   models evaluated at dimensions `>= 2`. If more candidates are generated,
#'   a random sample of size `m` is drawn using `seed`. `NULL` (default) imposes
#'   no cap.
#' @param family Character string specifying the model family. Currently only
#'   `"gaussian"` is supported.
#' @param eval_func A function applied to each fitted `lm` model to compute its
#'   selection score (lower values are treated as better). Defaults to
#'   [stats::AIC()].
#' @param seed Integer seed passed to [base::set.seed()] when subsampling
#'   candidate models to size `m`.
#' @param quantile_type Integer passed to the `type` argument of
#'   [stats::quantile()] when computing dimension retention thresholds. Defaults
#'   to `1`.
#'
#' @return An object of S3 class `"spider"`, which is a list containing:
#' \describe{
#'   \item{group}{A list of length `p_max` where element `d` is a matrix of
#'     predictor column indices for candidate models at dimension `d`.}
#'   \item{criteria}{A list of length `p_max` containing numeric criterion
#'     scores for each candidate model in `group[[d]]`.}
#'   \item{selected_group}{A list of length `p_max` containing row indices of
#'     `group[[d]]` retained at or below `threshold[d]`.}
#'   \item{id_screening}{Integer vector of predictor column indices retained at
#'     dimension 1 used to expand candidate subsets in higher dimensions.}
#'   \item{thresholds}{Numeric vector of length `p_max` giving the quantile
#'     cutoff at each dimension.}
#'   \item{meta}{A list recording `settings`, `completed_depth`,
#'     `stopping_reason`, `warnings`, and `reproducibility` (`seed` and
#'     `quantile_type`).}
#' }
#'
#' @examples
#' set.seed(42)
#' X <- matrix(rnorm(60 * 5), nrow = 60, ncol = 5)
#' y <- 2 * X[, 1] - 1.5 * X[, 2] + rnorm(60)
#' fit <- spider(y = y, X = X, p_max = 3, q = 0.5)
#' print(fit)
#'
#' @importFrom stats AIC lm quantile
#' @export
spider <- function(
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
 
  #preallocating messages for the returned results
  stopping_reason <- "reached_p_max"
  completed_depth <- 1
  warnings <- character(0)
  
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
  
  if(p_max >=2){  
  for(d in 2:p_max){
    
      parents <- group[[d - 1]][selected_group[[d - 1]], ,drop=FALSE]
      if (nrow(parents) == 0) {
        
        stopping_reason <- "no retained parents"
        break
        
      }
      children <- list()
      
    for(i in 1:nrow(parents)){
      
      parent <- parents[i, ]
      addable <- setdiff(id_screening,parent) #[@gfg_vector_difference]
      
      for(j in addable){
      
      child <- c(parent, j)
      child <- child[order(child)]
      children[[length(children) + 1]] <- child
    }  
      
    }
      
      if (length(children) == 0) {
        stopping_reason <- "No child rows exist"
        break
      }
      
    children <- do.call(rbind, children) #[@gfg_list_to_matrix]
    children <- unique(children) #[@datanovia_remove_duplicates_r]
 
   
 
  if (!is.null(m) && nrow(children) > m){
    warnings <- c(
      warnings,
      "Number of candidate models exceeded m and was randomly reduced."
    )
    set.seed(seed)
    sampled_rows <- sample(1:nrow(children), size = m, replace = FALSE)
    children <- children[sampled_rows, , drop = FALSE]
  }
  
  group[[d]] <- children
  
  criteria[[d]] <- numeric(nrow(group[[d]]))
  
  for (r in seq_len(nrow(group[[d]]))) {
  
    predictors <- group[[d]][r, ]
    model <- lm(y ~ X[, predictors])
    criteria[[d]][r] <- eval_func(model)
  }
  
  finite_scores <- criteria[[d]][is.finite(criteria[[d]])] #[@r_is_finite]
  
  if (length(finite_scores) == 0) {
    stopping_reason <- "No finite scores."
    break
  }
    
  threshold[d] <- quantile(finite_scores,probs = q,type = quantile_type)
  selected_group[[d]] <- which(criteria[[d]] <= threshold[d])
  
  if (length(selected_group[[d]]) == 0) {
    stopping_reason <- "No models were retained."
    break
  }
  completed_depth <- d
  }
}
  # 4.2 Return Components 
  settings = list(
    p_max = p_max,
    q = q,
    m = m,
    family = family
  )
  
  reproducibility  <- list(seed = seed,
                          quantile_type = quantile_type)
  
  meta = list(settings = settings,
              completed_depth = completed_depth,
              stopping_reason = stopping_reason, 
              warnings = warnings, 
              reproducibility  = reproducibility 
              )

  results <- list(
    group = group, 
    criteria = criteria, 
    selected_group = selected_group, 
    id_screening = id_screening, 
    thresholds = threshold, 
    meta = meta
  )
  
  class(results) <- "spider"
  return(results)
}



