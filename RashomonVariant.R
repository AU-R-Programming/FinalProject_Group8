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
  if (any(delta) < 0){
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

  tol_cutoff[1] <- ((cmin_1 + delta_1) <= delta_1) # Establishes the tolerance cutoff for the first dimension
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
      selected_group[[d]] <- which(criteria[[d]] <= tol_cutoff[d])
      tol_cutoff[d] <- min(finite_scores) + delta[d] # Includes the tolerance cutoff for d and uses minimum values instead of finite for function.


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
    pieces[[d]] <- data.frame(
      dimension = d,
      predictors = apply(object$group[[d]][object$selected_group[[d]], , drop = FALSE], 1, paste, collapse = ", "),
      criterion = object$criteria[[d]][object$selected_group[[d]]],
      stringsAsFactors = FALSE
    )

  }
  combined <- do.call(rbind, pieces)
  pooled <- combined[is.finite(combined$criterion), , drop = FALSE]
  global_min <- min(pooled$criterion)
  pooled$gap <- pooled$criterion - global_min

  out <- pooled[pooled$gap <= delta, , drop = FALSE]
  out <- out[order(out$criterion), , drop = FALSE]
  rownames(out) <- NULL
  return(out)
}
