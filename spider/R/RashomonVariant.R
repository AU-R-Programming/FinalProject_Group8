#' Fit a Screened Subset Search with Tolerance Cutoffs (Rashomon Variant)
#'
#' Evaluates candidate linear regression models across dimensions `1` through
#' `p_max` using a quantile-screened predictor pool from dimension 1, while
#' retaining candidate models within a dimension-specific tolerance cutoff
#' (`tol_cutoff`) in addition to recording quantile thresholds.
#'
#' @param y A numeric response vector of length `nrow(X)`.
#' @param X A numeric predictor matrix with rows matching `length(y)`.
#' @param p_max A single integer/numeric value giving the maximum model
#'   dimension (number of predictors) to evaluate; must be between `1` and
#'   `ncol(X)`.
#' @param q A numeric quantile probability strictly between `0` and `1` used to
#'   screen predictors at dimension 1 (`criteria[[1]] <= threshold[1]`) and
#'   record dimension quantile thresholds.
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
#' @param delta Numeric vector of length `p_max` specifying non-negative
#'   tolerance offsets by dimension. Defaults to `rep(2, p_max)`.
#' @param quantile_type Integer passed to the `type` argument of
#'   [stats::quantile()] when computing dimension thresholds. Defaults to `1`.
#'
#' @return An object of S3 class `c("spider", "spider_rashomon")`, which is a
#'   list containing:
#' \describe{
#'   \item{group}{A list of length `p_max` where element `d` is a matrix of
#'     predictor column indices for candidate models at dimension `d`.}
#'   \item{criteria}{A list of length `p_max` containing numeric criterion
#'     scores for each candidate model in `group[[d]]`.}
#'   \item{selected_group}{A list of length `p_max` containing row indices of
#'     `group[[d]]` retained under the dimension tolerance cutoff.}
#'   \item{id_screening}{Integer vector of predictor column indices selected at
#'     dimension 1 used to expand candidate subsets in higher dimensions.}
#'   \item{thresholds}{Numeric vector of quantile cutoffs across completed
#'     dimensions.}
#'   \item{tol_cutoff}{Numeric vector of tolerance cutoffs across completed
#'     dimensions.}
#'   \item{meta}{A list recording `settings`, `completed_depth`,
#'     `stopping_reason`, `warnings`, and `reproducibility` (`seed` and
#'     `quantile_type`).}
#' }
#'
#' @examples
#' set.seed(42)
#' X <- matrix(rnorm(60 * 5), nrow = 60, ncol = 5)
#' y <- 2 * X[, 1] - 1.5 * X[, 2] + rnorm(60)
#' fit_r <- spider_rashomon(y = y, X = X, p_max = 3, q = 0.5)
#' print(fit_r)
#'
#' @importFrom stats AIC lm quantile
#' @export
spider_rashomon <- function(
    y,
    X,
    p_max,
    q,
    m = NULL,
    family = "gaussian",
    eval_func = AIC,
    seed = 123,
    delta = rep(2,p_max),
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
  if (length(delta) != p_max){
    stop("delta must be a vector with length equal to p_max")
  }
  if (any(delta < 0)){
    stop("delta must be a vector of non-negative values")
  }

  # preallocating group, criteria, and selected_group [@so_preallocate_list]

  group <- vector("list", length = p_max)
  criteria <- vector("list", length = p_max)
  selected_group <- vector("list", length = p_max)
  threshold <- numeric(length = p_max)
  tol_cutoff <- numeric(length = p_max)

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
    finite_scores_1 <- criteria[[1]][is.finite(criteria[[1]])] # ensures use of finite variables in dimension 1 to match dimension 2

  }

  threshold[1] <- quantile(criteria[[1]],probs = q,type = quantile_type) #quantile type 7 is the default, our function sets the default to 1
  id_screening <- group[[1]][which(criteria[[1]] <= threshold[1]), 1]

  delta_1 <- delta[1]
  cmin_1 <- min(criteria[[1]], na.rm = TRUE)

  tol_cutoff[1] <- (cmin_1 + delta_1) # Establishes the tolerance cutoff for the first dimension (Removed <= bc it returns a logical (TRUE/FALSE) instead of the numeric cutoff  )
  selected_group[[1]] <- which(criteria[[1]] <= tol_cutoff)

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
      tol_cutoff[d] <- min(finite_scores) + delta[d] # Includes the tolerance cutoff for d and uses minimum values instead of finite for function.
      selected_group[[d]] <- which(criteria[[d]] <= tol_cutoff[d])

      if (length(selected_group[[d]]) == 0) {
        stopping_reason <- "No models were retained."
        break
      }
      completed_depth <- d
    }
  }
  # 4.2 Return Components
  thresholds <- threshold[seq_len(completed_depth)]
  tol_cutoff <- tol_cutoff[seq_len(completed_depth)]

  settings = list(
    p_max = p_max,
    q = q,
    m = m,
    family = family,
    delta = delta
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
    thresholds = thresholds,
    tol_cutoff = tol_cutoff,
    meta = meta
  )

  class(results) <- c("spider","spider_rashomon")
  return(results)
}

# Validating the inputs and creating the function to filter global final AIC

#' Filter Retained Models into a Global Rashomon Set
#'
#' Pools retained models across completed dimensions of a `"spider"` object and
#' returns those with finite criterion scores within `delta` of the global
#' minimum criterion value.
#'
#' @param object An object inheriting from class `"spider"` (such as output from
#'   [spider()] or [spider_rashomon()]).
#' @param delta A single non-negative finite numeric tolerance value defining the
#'   maximum allowed criterion gap above the global minimum.
#'
#' @return A `data.frame` sorted by ascending `criterion` with columns:
#' \describe{
#'   \item{dimension}{Integer model dimension.}
#'   \item{predictors}{Character string of predictor indices for the retained
#'     model.}
#'   \item{criterion}{Numeric criterion score.}
#'   \item{gap}{Numeric difference between `criterion` and the global minimum
#'     criterion score across pooled retained models.}
#' }
#'
#' @examples
#' set.seed(42)
#' X <- matrix(rnorm(60 * 5), nrow = 60, ncol = 5)
#' y <- 2 * X[, 1] - 1.5 * X[, 2] + rnorm(60)
#' fit_r <- spider_rashomon(y = y, X = X, p_max = 3, q = 0.5)
#' rashomon_set(fit_r, delta = 2)
#'
#' @export
rashomon_set <- function(object, delta){
  if (!inherits(object, "spider")) {
    stop("Input results must be of class 'spider'")
  }
  if (length(delta) != 1 || !is.finite(delta)) {
    stop("Delta must be a single numeric value")
  }
  if (delta < 0) {
    stop("Delta must be a non-negative value")
  }

  depth <- object$meta$completed_depth
  pieces <- vector("list", length = depth)
  for (d in seq_len(depth)) {
    
    idx <- object$selected_group[[d]]
    if (length(idx) == 0) {
      next
    }
    
    pieces[[d]] <- data.frame(
      dimension = d,
      predictors = apply(object$group[[d]][object$selected_group[[d]], , drop = FALSE], 1, paste, collapse = ", "),
      criterion = object$criteria[[d]][object$selected_group[[d]]],
      stringsAsFactors = FALSE
    )

  }
  combined <- do.call(rbind, pieces)

# added this if statement to help in cases where no models were retained and combined is empty.
  if (is.null(combined) || nrow(combined) == 0) {
    return(data.frame(
      dimension = integer(0),
      predictors = character(0),
      criterion = numeric(0),
      gap = numeric(0),
      stringsAsFactors = FALSE
    ))
  }
  
  pooled <- combined[is.finite(combined$criterion), , drop = FALSE]
  global_min <- min(pooled$criterion)
  pooled$gap <- pooled$criterion - global_min

  out <- pooled[pooled$gap <= delta, , drop = FALSE]
  out <- out[order(out$criterion), , drop = FALSE]
  rownames(out) <- NULL
  return(out)
}

