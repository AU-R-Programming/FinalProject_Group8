install.packages("testthat")
library(testthat)

#Checking:

# group[[d]] has exactly d columns;

for(d in seq_along(result$group)){
  
  if(is.null(result$group[[d]])){
    next
  }
  
  if (ncol(result$group[[d]]) != d){
    stop("Number of columns don't match correctly.")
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
  }
  
}

# every stored predictor row is strictly increasing;


for(d in seq_along(result$group)){
  
  if(is.null(result$group[[d]])){
    next
  }
  
  for(i in seq_len(nrow(result$group[[d]]))) {
    
    row <- result$group[[d]][i, ]
    if (any(diff(row) <= 0)){
      stop("The predictor row is not increasing.")
    }
  }
}


# no duplicate model rows occur within a dimension;

for(d in seq_along(result$group)){
  
  if(is.null(result$group[[d]])){
    next
  }
  
  if (any(duplicated(result$group[[d]]))) {
    stop("There are dublipcate model rows")
  }
  
}

# selected_group[[d]] contains valid row indices;
For each dimension: largest selected index should be ≤ nrow(group[[d]]) and smallest should be ≥ 1.

for(d in seq_along(result$group)){
  
  if(is.null(result$group[[d]])){
    next
  }
  
  if (max(result$selected_group[[d]]) > nrow(result$group[[d]]) || min(result$selected_group[[d]]) < 1) {
    stop("There are invalid row indices in selected_group")
  }
  
}


# selected scores satisfy the recorded threshold;
For each dimension:
  
  Plain Text
criteria[selected_group]

should all be

Plain Text
<= threshold

# every dimension-(d) model has a retained dimension-(d-1) parent;


# identical seeds reproduce the same evaluated subsets;


# different seeds affect only steps at which random sampling is required;


# the function handles a single candidate row without dropping matrix dimensions;


# invalid p_max, q, m, or incompatible X and y produce informative errors;


# tied criterion values follow the documented retention rule; 


# a failed or nonfinite candidate fit follows a documented policy without corrupting alignment.

