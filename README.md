# Group 8: Final Project - SPIDER Algorithm 

The `spider()` function allows the user to look at models dimension by dimension looking for the best-performing 
predictor subset. In each dimension, it evaluates and picks the best single predictors and uses those to create larger candidate
models by adding predictors from the previous dimension. The function continues doing this until it reaches the maximum 
dimension (unless stopping conditions are met before - *see `DESIGN.md` for stopping conditions*) that the 
user provides. 

## Installation 

Repository link can be found here: [Repo Link](https://github.com/AU-R-Programming/FinalProject_Group8.git)  

You can install the development version of `spider` from GitHub with:

```r
# install.packages("remotes")
remotes::install_github("AU-R-Programming/FinalProject_Group8", subdir = "spider")
```

## Example Usage 

```r
library(spider)

X <- as.matrix(mtcars[, setdiff(names(mtcars), "mpg")])
y <- mtcars$mpg

fit <- spider(X = X, y = y, p_max = 3, q = 0.5)
fit
summary(fit)
```
*Example provided by Google Gemini*

## Other Functions in Package

`print.spider()` 
Shows the user the metadata and reproducibility settings plus how many models were evaluated and kept for each dimension. 

`plot.spider()` 
Plots the criterion distributions by the model dimension.  

`summary.spider()`
Also prints all metadata and reproducibility settings and shows the user dimension-by-dimension summary.  

`extract.models()` 
Creates a data.frame that stores candidate or retained model summaries from objects with class "spider".  

`spider_rashomon()`
This is a variant to the original algorithm that incorporates a criterion tolerance in the creation of a Rashomon set instead of solely using quantile retention.

`rashomon_set()`
Creates a data frame that stores models in the Rashomon set using objects with the class "spider". Must be used in conjunction with `spider_rashomon()`.


## Package Documentation & Design

- For an in-depth algorithm walk through that includes data structures, invariants, and stopping behavior, refer to `DESIGN.Rmd`.  

- Documentation for the functions is available through the help pages in the package. For example:   
  - `?spider()`
  - `print.spider()`      
  
- AI tools were used during the development of this package. A full write up of AI usage can be found in `AI_USAGE.Rmd`. 

## Authors 

- **Bria Smith** [@briacodesinR](https://github.com/briacodesinR)
- **Kenneth Lopez** [@KennethSLopezAbraldes](https://github.com/KennethSLopezAbraldes)
- **Mackenzie Benton** [@mzb0235](https://github.com/mzb0235)

### Division of Labor
Labor was divided evenly for this project, with each member completing two sections and splitting additional work. All members completed their portion of the assignment while also aiding in checking the parts of others.
