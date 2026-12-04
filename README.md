# Group 8: Final Project - SPIDER Algorithm 

The `spider()` function allows the user to look at models dimension by dimension looking for the best-performing 
predictor subset. In each dimension, it evaluates and picks the best single predictors and uses those to create larger candidate
models by adding predictors from the previous dimension. The function continues doing this until it reaches the maximum 
dimension (unless stopping conditions are met before - *see `DESIGN.md` for stopping conditions*) that the 
user provides. 

## Installation 


You can install the development version of `spider` from GitHub with:

```r
# install.packages("remotes")
remotes::install_github("AU-R-Programming/FinalProject_Group8")
```

## 

