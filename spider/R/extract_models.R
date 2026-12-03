#' Extract Evaluated Models into a Tidy Data Frame
#'
#' Collects candidate models across all populated dimensions of a `"spider"`
#' object into a single tidy data frame containing model dimension, formatted
#' predictor set, criterion value, selection status, and canonical model key.
#'
#' @param x An object of class `"spider"` returned by [spider()].
#'
#' @return A `data.frame` with one row per evaluated model across non-empty
#'   dimensions and the following columns:
#' \describe{
#'   \item{dimension}{Integer model dimension (number of predictors).}
#'   \item{predictor_set}{Character string formatted as `"{X1, X2}"` showing
#'     the predictor columns in the model.}
#'   \item{criterion}{Numeric criterion score rounded to 2 decimal places.}
#'   \item{selected}{Logical indicator (`TRUE` or `FALSE`) showing whether the
#'     model was retained in `x$selected_group`.}
#'   \item{model_key}{Character key joining predictor column indices with
#'     commas (e.g., `"1,2"`).}
#' }
#'
#' @examples
#' set.seed(42)
#' X <- matrix(rnorm(60 * 4), nrow = 60, ncol = 4)
#' y <- 2 * X[, 1] - X[, 2] + rnorm(60)
#' fit <- spider(y = y, X = X, p_max = 2, q = 0.5)
#' extract_models(fit)
#'
#' @export
extract_models <- function(x) {
extract_models <- function(x){
  
  models <- list()
  
  for(d in seq_along(x$group)){
    
    if(is.null(x$group[[d]])){
      next
    }
    
    group_d <- x$group[[d]]
    criteria_d <- x$criteria[[d]]
    selected_d <- x$selected_group[[d]]
    
    for(r in seq_len(nrow(group_d))){
      
      predictors <- group_d[r, ]
      
      model_key <- paste(predictors, collapse = ",") #[@so_paste_collapse]
      
      selected <- r %in% selected_d #[@onomoto_percentin]
      
      models[[length(models) + 1]] <- data.frame(
        dimension = d,
        predictor_set = paste0("{", paste(paste0("X", predictors), collapse = ", "),"}"),
        criterion = round(criteria_d[r], digits = 2),
        selected = selected,
        model_key = model_key,
        stringsAsFactors = FALSE
      )
  
    }
    
  }
  output <- do.call(rbind, models)
  return(output)
}



