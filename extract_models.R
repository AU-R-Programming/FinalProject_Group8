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
        predictor_set = paste0("{", paste(predictors, collapse = ","), "}"),
        criterion = criteria_d[r],
        selected = selected,
        model_key = model_key,
        stringsAsFactors = FALSE
      )
  
    }
    
  }
  output <- do.call(rbind, models)
  return(output)
}

extract_models(result)

