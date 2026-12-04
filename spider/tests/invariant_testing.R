#Checking:

# group[[d]] has exactly d columns;

  for(d in seq_along(result$group)){
    
    if(is.null(result$group[[d]])){
      next
    }
    
    if (ncol(result$group[[d]]) != d){
      stop("Number of columns don't match correctly.")
    } else {
      print("PASS")
    }
    
  }

# criteria[[d]] has one value per row of group[[d]];

  for(d in seq_along(result$group)){
    
    if(is.null(result$group[[d]])){
      next
    }
    
    if (nrow(result$group[[d]]) != length(result$criteria[[d]])){
      stop(
        paste(
          "Dimension", d,
          "has", nrow(result$group[[d]]), "rows but",
          length(result$criteria[[d]]), "criterion values."
        )
      )
    } else {
      print("PASS")
    }
    
  }

# every stored predictor row is strictly increasing;

  for(d in seq_along(result$group)) {
    
    if(is.null(result$group[[d]])) {
      next
    }
    for(i in seq_len(nrow(result$group[[d]]))) {
      row <- result$group[[d]][i, ]
      if(any(diff(row) <= 0)) {
        stop("The predictor row is not increasing.")
      }
    }
  } 
  print("Pass")

# no duplicate model rows occur within a dimension;

  for(d in seq_along(result$group)){
    
    if(is.null(result$group[[d]])){
      next
    }
    
    if (any(duplicated(result$group[[d]]))) {
      stop("There are duplicate model rows")
    }
  }
  print("Pass")

# selected_group[[d]] contains valid row indices;

  for(d in seq_along(result$group)){
    
    if(is.null(result$group[[d]])){
      next
    }
    
    if (max(result$selected_group[[d]]) > nrow(result$group[[d]]) || min(result$selected_group[[d]]) < 1) {
      stop("There are invalid row indices in selected_group")
    }
  }
  print("Pass")

# selected scores satisfy the recorded threshold;

  for(d in seq_along(result$group)){
    
    if(is.null(result$group[[d]])){
      next
    }
    
    if (any(result$criteria[[d]][result$selected_group[[d]]] > result$thresholds[[d]])) {
      stop("The selected scores do not satisfy the recorded threshold.")
    } 
  }
  print("Pass")

# every dimension-(d) model has a retained dimension-(d-1) parent;

  for(d in 2:length(result$group)) {
    
    parent_models <- result$group[[d - 1]][result$selected_group[[d - 1]], ,drop=FALSE]
    child_models <- result$group[[d]]
    
    for(i in seq_len(nrow(child_models))) {
      child <- child_models[i, ]
      parent_found <- FALSE
      
      for(j in seq_along(child)) {
        
        parent_keys <- apply(parent_models, 1, function(x) paste(x, collapse = ","))
        possible_parent <- child[-j]
        possible_parent_key <- paste(possible_parent, collapse = ",")
        
        if(possible_parent_key %in% parent_keys) {
          parent_found <- TRUE
          break
        }
      }
      
      if(!parent_found) {
        stop(
          "Dimension-d model does not have a retained parent."
        )
      }
    }
  }
  print("Pass")


# identical seeds reproduce the same evaluated subsets; [@R-identical]

result1 <- spider(
  y = y,
  X = X,
  p_max = 3,
  q = 0.5,
  seed = 123
)

result2 <- spider(
  y = y,
  X = X,
  p_max = 3,
  q = 0.5,
  seed = 123
)

if (!identical(result1,result2)){
  stop("Identical seeds do not reproduce")
} else {
    print("PASS")
  }

# different seeds affect only steps at which random sampling is required;

result3 <- spider(
  y = y,
  X = X,
  p_max = 3,
  q = 0.5,
  seed = 123,
  m = NULL
)

result4 <- spider(
  y = y,
  X = X,
  p_max = 3,
  q = 0.5,
  seed = 456,
  m = NULL
)
result5 <- spider(
  y = y,
  X = X,
  p_max = 3,
  q = 0.8,
  m = 1,
  seed = 123
)

result6 <- spider(
  y = y,
  X = X,
  p_max = 3,
  q = 0.8,
  m = 1,
  seed = 456
)

    #checking that different seeds still produce the same model when no random sampling occurs
if (!identical(result3$group, result4$group) || 
    !identical(result3$criteria, result4$criteria) || 
    !identical(result3$selected_group, result4$selected_group)) {
  stop("Changing the seed changed results when no random sampling occurred.")
} else{
  print ("Pass")
}


    #checking that random sampling with different seeds can affect the search 
if (identical(result5$group, result6$group) &&
    identical(result5$criteria, result6$criteria) &&
    identical(result5$selected_group, result6$selected_group)) {
  stop("Different seeds did not affect the random sampling step.")
} else{
  print ("Pass")
}


# the function handles a single candidate row without dropping matrix dimensions [@geeksforgeeks_matrix]

single_row_result <- spider(
  y = y,
  X = X,
  p_max = 3,
  q = 0.5,
  seed = 123,
  m = NULL
)


for(d in seq_along(single_row_result$group)) {
  
  if(is.null(single_row_result$group[[d]])) {
    next
  }
  if(nrow(single_row_result$group[[d]]) == 1 && !is.matrix(single_row_result$group[[d]])) {
    stop("The matrix dimension was dropped.")
  } 
}
print("Pass")


# invalid p_max, q, m, or incompatible X and y produce informative errors;

  #invalid p_max
  try(spider(
    y = y,
    X = X,
    p_max = -1,
    q = 0.5,
    seed = 123,
    m = NULL
  ))
  try(spider(
    y = y,
    X = X,
    p_max = 100000,
    q = 0.5,
    seed = 123,
    m = NULL
  ))

  #invalid q
  try(spider(
    y = y,
    X = X,
    p_max = 1,
    q = 3,
    seed = 123,
    m = NULL
  ))
  
  #invalid m
  try(spider(
    y = y,
    X = X,
    p_max = 1,
    q = 0.5,
    seed = 123,
    m = -1
  ))

  #incompatible X and Ys

  bad_X1 <- matrix(rnorm(50), nrow = 10, ncol = 5)
  bad_X2 <- data.frame(x1 = rnorm(10), x2 = rnorm(10))
  
  bad_y1 <- rnorm(8)
  bad_y2 <- letters[1:10]

  try(spider(
    y = y,
    X = bad_X1,
    p_max = 1,
    q = 0.5,
    seed = 123,
    m = NULL
  ))

  try(spider(
    y = bad_y1,
    X = X,
    p_max = 1,
    q = 0.5,
    seed = 123,
    m = NULL
  ))
  try(spider(
    y = y,
    X = bad_X2,
    p_max = 1,
    q = 0.5,
    seed = 123,
    m = NULL
  ))
  
  try(spider(
    y = bad_y2,
    X = X,
    p_max = 1,
    q = 0.5,
    seed = 123,
    m = NULL
  ))
  
  # testing family default 
  try(spider(
    y = y,
    X = X,
    p_max = 1,
    q = 0.5,
    seed = 123,
    m = NULL, 
    family = "binomial"
  ))



# tied criterion values follow the documented retention rule; 

  tied_result <- spider(
    y = y,
    X = cbind(X[,1], X[,1], X[,2]),
    p_max = 1,
    q = 0.5,
    seed = 123,
    m = NULL
  )
  
  tied_result$criteria
  tied_result$thresholds
  tied_result$selected_group
  
  for(d in seq_along(tied_result$criteria)) {
    
    if(is.null(tied_result$criteria[[d]])) {
      next
    }
    
    tied_rows <- which(tied_result$criteria[[d]] == tied_result$thresholds[[d]])
    retained_rows <- tied_result$selected_group[[d]]
    
    if(!all(tied_rows %in% retained_rows)) {
      stop("Tied criterion values did not follow the retention rule.")
    }
  }
  print("Pass")
  
# a failed or non-finite candidate fit follows a documented policy without corrupting alignment.

  # Testing showed that lm() and AIC() did not naturally produce
  # non-finite criterion values during SPIDER execution.
  nonfinite_found <- FALSE
  for(d in seq_along(result$criteria)) {
    if(any(!is.finite(result$criteria[[d]]))) {
      nonfinite_found <- TRUE
      if(nrow(result$group[[d]]) != length(result$criteria[[d]])) {
        stop("Non-finite handling corrupted alignment.")
      }
    }
  }
  
  if(!nonfinite_found) {
    print("No non-finite criterion values were produced.")
  }
  
  # Instead testing if the finite_scores <- criteria[[d]][is.finite(criteria[[d]])] 
  #and the following check loop would work
  
  fake_criteria <- c(100, Inf, 120)
  finite_scores <- fake_criteria[is.finite(fake_criteria)]
  
  if (length(finite_scores) != 2) {
    stop("Non-finite values were not removed correctly.")
  }
  
  if (!all(finite_scores == c(100, 120))) {
    stop("Finite score alignment was corrupted.")
  }
  
  print("Pass")
