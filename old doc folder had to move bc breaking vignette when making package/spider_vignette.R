## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)

knitr::opts_chunk$set(
  fig.width = 8,
  fig.height = 5,
  out.width = "100%",
  fig.align = "center"
)

## -----------------------------------------------------------------------------
library(ggplot2)
# 1. Reproducible Gaussian block simulation
set.seed(42)

n_samples <- 300
sigma_x   <- 0.30
sigma_y   <- 1.00

Z <- matrix(rnorm(n_samples * 3), nrow = n_samples, ncol = 3)
z1 <- Z[, 1]
z2 <- Z[, 2]
z3 <- Z[, 3]

block_1    <- matrix(rep(z1, each = 4), nrow = n_samples, byrow = TRUE) +
              matrix(rnorm(n_samples * 4, sd = sigma_x), nrow = n_samples, ncol = 4)
block_2    <- matrix(rep(z2, each = 4), nrow = n_samples, byrow = TRUE) +
              matrix(rnorm(n_samples * 4, sd = sigma_x), nrow = n_samples, ncol = 4)
block_3    <- matrix(rep(z3, each = 4), nrow = n_samples, byrow = TRUE) +
              matrix(rnorm(n_samples * 4, sd = sigma_x), nrow = n_samples, ncol = 4)
noise_vars <- matrix(rnorm(n_samples * 3), nrow = n_samples, ncol = 3)

X <- cbind(block_1, block_2, block_3, noise_vars)
colnames(X) <- c(
  paste0("B1_X", 1:4),
  paste0("B2_X", 1:4),
  paste0("B3_X", 1:4),
  paste0("Noise_X", 1:3)
)

y <- 3.0 * z1 - 2.0 * z2 + 2.5 * z3 + rnorm(n_samples, sd = sigma_y)
df <- as.data.frame(X)
df$Y <- y

# 2. Correlation matrix heatmap
corr_mat   <- cor(df)
var_levels <- colnames(df)

corr_df <- expand.grid(
  Var1 = factor(var_levels, levels = var_levels),
  Var2 = factor(var_levels, levels = rev(var_levels)),
  KEEP.OUT.ATTRS = FALSE
)
corr_df$r <- as.vector(corr_mat[, rev(seq_len(ncol(corr_mat)))])

p_corr <- ggplot(corr_df, aes(x = Var1, y = Var2, fill = r)) +
  geom_tile() +
  geom_hline(yintercept = c(1.5, 4.5, 8.5, 12.5), color = "black", linewidth = 0.5, alpha = 0.6) +
  geom_vline(xintercept = c(4.5, 8.5, 12.5, 15.5), color = "black", linewidth = 0.5, alpha = 0.6) +
  scale_fill_gradient2(
    low = "#3b82f6", mid = "#f8fafc", high = "#dc2626",
    midpoint = 0, limits = c(-1, 1), name = "Pearson r"
  ) +
  labs(
    title = "Correlation Matrix (3 Blocks + Noise + Y)",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8.5),
    axis.text.y = element_text(size = 8.5),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold")
  )

# 3. Model fit comparison across subsets
subsets <- list(
  "Oracle (Z1,Z2,Z3)" = data.frame(Z1 = z1, Z2 = z2, Z3 = z3),
  "Subset A (X1s)"    = df[, c("B1_X1", "B2_X1", "B3_X1")],
  "Subset B (X2s)"    = df[, c("B1_X2", "B2_X2", "B3_X2")],
  "Subset C (X3s)"    = df[, c("B1_X3", "B2_X3", "B3_X3")],
  "All 15 Predictors" = df[, colnames(X)]
)

fit_df <- do.call(rbind, lapply(names(subsets), function(nm) {
  fit <- lm(y ~ ., data = subsets[[nm]])
  sm  <- summary(fit)
  data.frame(
    Model  = nm,
    R2     = sm$r.squared,
    Adj_R2 = sm$adj.r.squared,
    AIC    = AIC(fit),
    stringsAsFactors = FALSE
  )
}))

model_order <- rev(fit_df$Model)
fit_long <- rbind(
  data.frame(Model = fit_df$Model, Metric = "R2",     Value = fit_df$R2),
  data.frame(Model = fit_df$Model, Metric = "Adj_R2", Value = fit_df$Adj_R2)
)
fit_long$Model  <- factor(fit_long$Model, levels = model_order)
fit_long$Metric <- factor(fit_long$Metric, levels = c("R2", "Adj_R2"), labels = c("R²", "Adjusted R²"))

p_fit <- ggplot(fit_long, aes(x = Value, y = Model, fill = Metric)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(
    data = subset(fit_long, Metric == "R²"),
    aes(label = sprintf("%.3f", Value)),
    position = position_dodge(width = 0.7),
    hjust = -0.15, size = 3
  ) +
  scale_fill_manual(values = c("R²" = "#2b6cb0", "Adjusted R²" = "#63b3ed"), name = NULL) +
  coord_cartesian(xlim = c(0.75, 1.0)) +
  labs(
    title = "Fit Equivalence Across Predictor Subsets",
    x = "Variance Explained", y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold")
  )

# 4. Combine panels side-by-side and print fit summary
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  print(p_corr + p_fit + plot_layout(widths = c(1.25, 1)))
} else {
  library(grid)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 2, widths = unit.c(unit(1.25, "null"), unit(1, "null")))))
  print(p_corr, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p_fit,  vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
}

print(fit_df, row.names = FALSE)

## ----three-blocks-summary-----------------------------------------------------
three_blocks_tbl <- data.frame(
  Block = c("Block 1", "Block 2", "Block 3"),
  Latent_Factor = c("z1", "z2", "z3"),
  Predictors = c(
    paste(paste0("B1_X", 1:4), collapse = ", "),
    paste(paste0("B2_X", 1:4), collapse = ", "),
    paste(paste0("B3_X", 1:4), collapse = ", ")
  ),
  True_Weight = c(3.0, -2.0, 2.5),
  Theoretical_Rho = rep(round(1 / (1 + sigma_x^2), 4), 3),
  Realized_Mean_r = c(
    round(mean(cor(block_1)[lower.tri(cor(block_1))]), 4),
    round(mean(cor(block_2)[lower.tri(cor(block_2))]), 4),
    round(mean(cor(block_3)[lower.tri(cor(block_3))]), 4)
  ),
  stringsAsFactors = FALSE
)

knitr::kable(
  three_blocks_tbl,
  col.names = c(
    "Block",
    "Latent Factor",
    "Predictors",
    "True Weight",
    "Theoretical ρ",
    "Realized Mean r"
  ),
  row.names = FALSE
)

## -----------------------------------------------------------------------------
library(spider)

## -----------------------------------------------------------------------------
library(ISLR2)
library(dplyr)
library(ggplot2)
library(tidyr)

rm(list = intersect(ls(), c(
  "eval_subset", "run_spider", "spider_res",
  "plot_df", "eval_df", "freq_table", "jaccard_dist",
  "p_aic", "p_inc", "p_rmse"
)))

# 1. Reproducible 70/30 split & missing-value check
data("College", package = "ISLR2")
stopifnot(sum(is.na(College)) == 0)

set.seed(2026)
n <- nrow(College)
train_idx <- sample(seq_len(n), size = floor(0.70 * n), replace = FALSE)
train_df  <- College[train_idx, , drop = FALSE]
test_df   <- College[-train_idx, , drop = FALSE]

# 2. Numeric design matrices (Private -> PrivateYes; explicit factor levels; no intercept)
train_df$Private <- factor(train_df$Private)
test_df$Private  <- factor(test_df$Private, levels = levels(train_df$Private))

mm_train <- model.matrix(Outstate ~ ., data = train_df)
X_train  <- mm_train[, -1, drop = FALSE]
y_train  <- train_df$Outstate

mm_test  <- model.matrix(Outstate ~ ., data = test_df)
X_test   <- mm_test[, colnames(X_train), drop = FALSE]
y_test   <- test_df$Outstate

# Shared AIC helper (Gaussian OLS with intercept + k slopes + sigma^2)
calc_aic_from_rss <- function(rss, n_obs, k_vars) {
  k_params <- k_vars + 2
  n_obs * log(rss / n_obs) + 2 * k_params
}

eval_subset <- function(vars, X, y) {
  fit <- lm.fit(x = cbind(1, X[, vars, drop = FALSE]), y = y)
  rss <- sum(fit$residuals^2)
  list(
    vars = sort(vars),
    dim  = length(vars),
    rss  = rss,
    aic  = calc_aic_from_rss(rss, length(y), length(vars))
  )
}

# 3 & 4. SPIDER beam search strictly on training data
run_spider <- function(X, y, max_dim = 10, beam_width = 10) {
  pred_names <- colnames(X)
  frontier <- list(character(0))
  history_rows <- list()
  all_retained <- list()

  for (k in seq_len(max_dim)) {
    candidates <- list()
    seen_keys <- new.env(hash = TRUE, parent = emptyenv())

    for (parent in frontier) {
      for (v in setdiff(pred_names, parent)) {
        cand <- sort(c(parent, v))
        key  <- paste(cand, collapse = "|")
        if (!exists(key, envir = seen_keys)) {
          assign(key, TRUE, envir = seen_keys)
          candidates[[length(candidates) + 1]] <- eval_subset(cand, X, y)
        }
      }
    }

    aics <- vapply(candidates, `[[`, numeric(1), "aic")
    candidates <- candidates[order(aics)]

    n_eval <- length(candidates)
    n_keep <- min(beam_width, n_eval)
    retained <- candidates[seq_len(n_keep)]

    frontier <- lapply(retained, `[[`, "vars")
    all_retained <- c(all_retained, retained)

    history_rows[[k]] <- data.frame(
      Dimension        = k,
      Evaluated        = n_eval,
      Retained         = n_keep,
      Min_AIC          = min(aics),
      Max_Retained_AIC = retained[[n_keep]]$aic,
      stringsAsFactors = FALSE
    )
  }

  list(summary = bind_rows(history_rows), models = all_retained)
}

stopifnot(exists("run_spider", mode = "function"))
spider_res <- run_spider(X_train, y_train, max_dim = 10, beam_width = 10)
print(spider_res$summary)

# 5. AIC-based Rashomon subset (Delta AIC <= 2.0), ordered best AIC first
all_aics <- vapply(spider_res$models, `[[`, numeric(1), "aic")
best_aic <- min(all_aics)
epsilon  <- 2.0

rashomon_models <- spider_res$models[all_aics - best_aic <= epsilon]
rashomon_models <- rashomon_models[order(vapply(rashomon_models, `[[`, numeric(1), "aic"))]

# 6 & 7. Refit on full training design matrix & compute holdout test RMSE
eval_df <- lapply(seq_along(rashomon_models), function(idx) {
  m    <- rashomon_models[[idx]]
  cols <- m$vars

  train_sub <- data.frame(Outstate = y_train, X_train[, cols, drop = FALSE], check.names = FALSE)
  test_sub  <- data.frame(X_test[, cols, drop = FALSE], check.names = FALSE)

  rhs <- paste(sprintf("`%s`", cols), collapse = " + ")
  fml <- as.formula(paste("`Outstate` ~", rhs))

  fit   <- lm(fml, data = train_sub)
  preds <- as.numeric(predict(fit, newdata = test_sub))
  rmse  <- sqrt(mean((y_test - preds)^2))

  data.frame(
    Model_ID   = paste0("M", idx),
    Dimension  = m$dim,
    Train_AIC  = round(m$aic, 2),
    Delta_AIC  = round(m$aic - best_aic, 2),
    Test_RMSE  = round(rmse, 2),
    Predictors = paste(cols, collapse = ", "),
    stringsAsFactors = FALSE
  )
}) |> dplyr::bind_rows()

print(eval_df)

# 8. Predictor-frequency table and pairwise Jaccard distance matrix
M_count <- length(rashomon_models)
inc_mat <- sapply(rashomon_models, function(m) as.integer(colnames(X_train) %in% m$vars))
rownames(inc_mat) <- colnames(X_train)
colnames(inc_mat) <- paste0("M", seq_len(M_count))

freq_table <- data.frame(
  Predictor = rownames(inc_mat),
  Count     = rowSums(inc_mat),
  Frequency = round(rowMeans(inc_mat), 3),
  stringsAsFactors = FALSE
) |> dplyr::arrange(dplyr::desc(Frequency), Predictor)

jaccard_dist <- matrix(0, nrow = M_count, ncol = M_count,
                       dimnames = list(colnames(inc_mat), colnames(inc_mat)))
for (i in seq_len(M_count)) {
  for (j in seq_len(M_count)) {
    inter <- sum(inc_mat[, i] & inc_mat[, j])
    union <- sum(inc_mat[, i] | inc_mat[, j])
    jaccard_dist[i, j] <- 1 - (inter / union)
  }
}

print(freq_table)
print(round(jaccard_dist, 3))

# --- Artifact 1: Model Dimension vs. Training AIC ---
plot_df <- lapply(spider_res$models, function(m) {
  data.frame(
    Dimension   = m$dim,
    AIC         = m$aic,
    In_Rashomon = (m$aic - best_aic) <= epsilon
  )
}) |> dplyr::bind_rows()

p_aic <- ggplot(plot_df, aes(x = factor(Dimension), y = AIC)) +
  geom_jitter(aes(color = In_Rashomon), width = 0.15, size = 2.4, alpha = 0.85) +
  geom_hline(yintercept = best_aic + epsilon, linetype = "dashed", color = "#B22222") +
  scale_color_manual(
    values = c("FALSE" = "#7F8C8D", "TRUE" = "#1F618D"),
    labels = c("Outside Rashomon Set", "Rashomon Set (\u0394AIC \u2264 2)")
  ) +
  labs(
    title    = "1. Model Dimension vs. Training AIC",
    subtitle = "Dashed line marks AIC* + 2 threshold",
    x        = "Model Dimension (k)",
    y        = "Training AIC",
    color    = NULL
  ) +
  theme_minimal(base_size = 12)

print(p_aic)

# --- Artifact 2: Predictor Inclusion Frequency in Rashomon Set ---
p_inc <- ggplot(freq_table, aes(x = reorder(Predictor, Frequency), y = Frequency)) +
  geom_col(fill = "#1F618D", width = 0.7) +
  geom_text(aes(label = sprintf("%d/%d", Count, M_count)), hjust = -0.15, size = 3.5) +
  coord_flip(ylim = c(0, 1.15)) +
  labs(
    title    = "2. Predictor Inclusion Across Rashomon Models",
    subtitle = sprintf("Proportion of %d models with \u0394AIC \u2264 %.1f", M_count, epsilon),
    x        = NULL,
    y        = "Inclusion Frequency"
  ) +
  theme_minimal(base_size = 12)

print(p_inc)

# --- Artifact 3: Final-Model Held-Out Test RMSE ---
p_rmse <- ggplot(eval_df, aes(x = reorder(Model_ID, Test_RMSE), y = Test_RMSE, fill = factor(Dimension))) +
  geom_col(width = 0.65) +
  geom_text(aes(label = sprintf("$%.0f", Test_RMSE)), vjust = -0.4, size = 3.5) +
  labs(
    title    = "3. Final-Model Test RMSE by Rashomon Specification",
    subtitle = "Refit on full training set; evaluated on held-out test set",
    x        = "Rashomon Model (ordered by Test RMSE)",
    y        = "Test RMSE (Outstate, $)",
    fill     = "Dimension (k)"
  ) +
  theme_minimal(base_size = 12)

print(p_rmse)

## -----------------------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(scales)

# 1. Build comparative model set (Delta AIC <= 6.0 + best model per dimension k)
all_aics <- vapply(spider_res$models, `[[`, numeric(1), "aic")
best_aic <- min(all_aics)
dims_vec <- vapply(spider_res$models, `[[`, integer(1), "dim")

best_per_dim_idx <- unlist(lapply(sort(unique(dims_vec)), function(d) {
  idx_d <- which(dims_vec == d)
  idx_d[which.min(all_aics[idx_d])]
}))

comp_idx    <- sort(unique(c(which(all_aics - best_aic <= 6.0), best_per_dim_idx)))
comp_models <- spider_res$models[comp_idx]
comp_models <- comp_models[order(vapply(comp_models, `[[`, numeric(1), "aic"))]

comp_df <- lapply(seq_along(comp_models), function(i) {
  m    <- comp_models[[i]]
  cols <- m$vars

  train_sub <- data.frame(Outstate = y_train, X_train[, cols, drop = FALSE], check.names = FALSE)
  test_sub  <- data.frame(X_test[, cols, drop = FALSE], check.names = FALSE)

  rhs   <- paste(sprintf("`%s`", cols), collapse = " + ")
  fit   <- lm(as.formula(paste("`Outstate` ~", rhs)), data = train_sub)
  preds <- as.numeric(predict(fit, newdata = test_sub))
  rmse  <- sqrt(mean((y_test - preds)^2))

  delta_aic <- m$aic - best_aic
  tier <- if (delta_aic <= 2.0) {
    "Rashomon (dAIC <= 2)"
  } else if (delta_aic <= 6.0) {
    "Near-Optimal (2 < dAIC <= 6)"
  } else {
    "Best at Dimension k"
  }

  data.frame(
    Dimension = m$dim,
    Train_AIC = m$aic,
    Delta_AIC = delta_aic,
    Test_RMSE = rmse,
    Tier      = tier,
    stringsAsFactors = FALSE
  )
}) |>
  dplyr::bind_rows() |>
  dplyr::arrange(Test_RMSE, Train_AIC) |>
  dplyr::mutate(
    Bar_Order  = factor(seq_len(dplyr::n())),
    Short_Tag  = sprintf("M%d (k=%d)", dplyr::row_number(), Dimension),
    RMSE_Label = scales::dollar(Test_RMSE, accuracy = 1)
  )

# 2. Plot with clean single-line dollar labels and top headroom
rmse_span <- range(comp_df$Test_RMSE, na.rm = TRUE)
pad       <- max(80, 0.18 * diff(rmse_span))
y_low     <- max(0, floor((rmse_span[1] - pad) / 50) * 50)
y_high    <- ceiling((rmse_span[2] + 2.4 * pad) / 50) * 50

p_test_rmse <- ggplot(comp_df, aes(x = Bar_Order, y = Test_RMSE, fill = Tier)) +
  geom_col(width = 0.62) +
  geom_text(
    aes(label = RMSE_Label),
    vjust = -0.45,
    size = 3.4,
    fontface = "bold",
    color = "#1C2833"
  ) +
  scale_x_discrete(labels = setNames(comp_df$Short_Tag, comp_df$Bar_Order)) +
  scale_y_continuous(
    labels = scales::dollar_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(ylim = c(y_low, y_high)) +
  scale_fill_manual(
    values = c(
      "Rashomon (dAIC <= 2)"          = "#1F618D",
      "Near-Optimal (2 < dAIC <= 6)" = "#5DADE2",
      "Best at Dimension k"          = "#BDC3C7"
    )
  ) +
  labs(
    title    = "Final-Model Holdout Test RMSE Comparison",
    subtitle = "Ordered from lowest to highest test RMSE; values show refit Outstate RMSE",
    caption  = "Refit on full training split; evaluated on held-out test set.",
    x        = "Candidate / Rashomon Model",
    y        = "Test RMSE ($)",
    fill     = "Model Tier"
  ) +
  theme_minimal(base_size = 11.5) +
  theme(
    panel.grid.major.x  = element_blank(),
    axis.text.x         = element_text(angle = 25, hjust = 1, vjust = 1),
    legend.position     = "top",
    plot.title.position = "plot"
  )

print(p_test_rmse)

