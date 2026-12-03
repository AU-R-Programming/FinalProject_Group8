#' Extract Models from a Spider Fit Object
#'
#' Extracts candidate or retained model summaries from a `"spider"` object into a
#' tidy `data.frame`.
#'
#' @param x An object of class `"spider"` or `"spider_rashomon"`.
#'
#' @return A `data.frame` describing the extracted models, including:
#' \describe{
#'   \item{dimension}{Integer model dimension (number of predictors).}
#'   \item{predictor_set}{Character string formatted as \code{"X1, X2"} showing
#'     the predictor variables included in the model.}
#'   \item{criterion}{Numeric model selection criterion score.}
#' }
#'
#' @export
extract_models <- function(x) {
  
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



