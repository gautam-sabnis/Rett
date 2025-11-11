libs <- c('dplyr', 'ggplot2', 'glmnet', 'future')
sapply(libs, require, character.only = TRUE)

setwd("/Users/sabnig/Documents/WIP/Misc/Rett")
source("Scripts/rett_functions.R")
source("Scripts/rett_utils.R")
source("Scripts/cv.glmmLasso/R/cv.glmmLasso.R")
source("Scripts/cv.glmmLasso/R/calc.lossFunction.R")
source("Scripts/cv.glmmLasso/R/computeLambda.R")
source("Scripts/cv.glmmLasso/R/glmmLasso_MultLambdas.R")

data <- readr::read_csv("Data/final_nextflow_dataset_withtheta_bird.csv") |> dplyr::select(!MouseID) #inconsitent column names
qc <- readr::read_csv("Data/qc_all.csv")
data <- data |> rename(MouseID = mID) |> mutate(mID = as.factor(MouseID)) |> rename(Asymptote = theta1, Slope = theta2, Displacement = theta3) |> mutate(Tx = case_when(mID %in% 'RE51304' ~ 'WT', TRUE ~ Tx))
mIDs <- unique(data$MouseID)
Txs <- unique(data$Tx)

gait <- colnames(data)[12:95]
engineered <- colnames(data)[96:112]
jabs <- colnames(data)[113:208]
fboli <- colnames(data)[209:211]
bird <- colnames(data)[215:220]
features <- c(gait, engineered, jabs, fboli) 

na_features <- which(apply(data, 2, function(x) sum(is.na(x))) > 0) |> names()
zero_var_features <- which(apply(data[, features], 2, function(x) sd(x)) < 1e-16) |> names()
remove_features <- c(na_features, zero_var_features)
features <- setdiff(features, remove_features)
data <- data |> dplyr::select(!all_of(remove_features))
data <- data |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())

ff <- function(wk, fset, N){

    dataTP <- data |> filter(Timepoint == wk) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
    mID0 <- dataTP |> filter(TxN == 0) |> dplyr::select(mID) |> unique() |> pull(mID)
    mID1 <- dataTP |> filter(TxN == 1) |> dplyr::select(mID) |> unique() |> pull(mID)

    mIDsamples <- c(sample(mID0, N/2, replace = FALSE), sample(mID1, N/2, replace = FALSE))
    datat <- dataTP |> filter(mID %in% mIDsamples)

    fit <- cv.glmnet(x = as.matrix(datat |> dplyr::select(all_of(fset)) |> select_if(function(x) {!all(is.na(x))})), y = datat$TxN, family = "binomial", type.measure = "class", relax = TRUE, nfolds = nrow(datat))

    err <- fit$cvm[which(fit$lambda == fit$lambda.min)] |> as.numeric()
    return(err)

}

ff2 <- function(wk, fset, N){

    dataTP <- data |> filter(Timepoint == wk) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
    mID0 <- dataTP |> filter(TxN == 0) |> dplyr::select(mID) |> unique() |> pull(mID)
    mID1 <- dataTP |> filter(TxN == 1) |> dplyr::select(mID) |> unique() |> pull(mID)

    mIDsamples <- c(sample(mID0, N/2, replace = FALSE), sample(mID1, N/2, replace = FALSE))

    #Permute the data
    #random_order <- sample(nrow(dataTP))
    #dataTP_permuted <- dataTP[random_order, ]

    datat <- dataTP |> filter(mID %in% mIDsamples)

    #Permute the data
    random_order <- sample(nrow(datat))
    datat <- datat[random_order, ]

    fit <- cv.glmnet(x = as.matrix(datat |> dplyr::select(all_of(fset)) |> select_if(function(x) {!all(is.na(x))})), y = datat$TxN, family = "binomial", type.measure = "class", relax = TRUE, nfolds = nrow(datat))

    err <- fit$cvm[which(fit$lambda == fit$lambda.min)] |> as.numeric()
    return(err)


}

Nseq <- seq(8, 44, by = 4)
ev <- list()
eb <- list()
evp <- list()
ebp <- list()
nsim <- 100
#wk >= 7
#Nseq <- seq(8, 40, by = 4)
#wk >= 9
#Nseq <- seq(8, 20, by = 4)
for (n in 1:length(Nseq)){
    cat("Processing N:", Nseq[n], "\n")

    ev[[n]] <- furrr::future_map(1:nsim, ~ ff(wk = 3, fset = features, N = Nseq[n]), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE)) |> unlist()
    eb[[n]] <- furrr::future_map(1:nsim, ~ ff(wk = 3, fset = bird, N = Nseq[n]), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE)) |> unlist()

    evp[[n]] <- furrr::future_map(1:nsim, ~ ff2(wk = 3, fset = features, N = Nseq[n]), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE)) |> unlist()
    ebp[[n]] <- furrr::future_map(1:nsim, ~ ff2(wk = 3, fset = bird, N = Nseq[n]), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE)) |> unlist()

}

dfres <- data.frame(N = Nseq, vmean = sapply(ev, mean) |> unlist(), vse = sapply(ev, function(x) sd(x) / sqrt(length(x))) |> unlist(), bmean = sapply(eb, mean) |> unlist(), bse = sapply(eb, function(x) sd(x) / sqrt(length(x))) |> unlist())
dfres_long <- dfres |> tidyr::pivot_longer(cols = -N, names_to = c("FeatureSet", "Stat"), names_sep = 1, values_to = "Value") |> pivot_wider(names_from = Stat, values_from = Value)
dfres_long$FeatureSet <- factor(dfres_long$FeatureSet, levels = c("v", "b"), labels = c("Video", "Bird"))

dfresp <- data.frame(N = Nseq, vmean = sapply(evp, mean) |> unlist(), vse = sapply(evp, function(x) sd(x) / sqrt(length(x))) |> unlist(), bmean = sapply(ebp, mean) |> unlist(), bse = sapply(ebp, function(x) sd(x) / sqrt(length(x))) |> unlist())
dfresp_long <- dfresp |> tidyr::pivot_longer(cols = -N, names_to = c("FeatureSet", "Stat"), names_sep = 1, values_to = "Value") |> pivot_wider(names_from = Stat, values_from = Value)
dfresp_long$FeatureSet <- factor(dfresp_long$FeatureSet, levels = c("v", "b"), labels = c("Video", "Bird"))

dfres_combined <- bind_rows(dfres_long |> mutate(Type = "Actual"), dfresp_long |> mutate(Type = "Permuted")) 

p4 <- dfres_combined |> ggplot(aes(x = N, y = mean, color = FeatureSet, linetype = Type)) + geom_line() + geom_point() + geom_ribbon(aes(ymin = mean - se, ymax = mean + se, fill = FeatureSet), alpha = 0.2, color = NA) + labs(y = "Cross-validated error", x = "Sample Size") + theme_minimal(base_size = 14) + scale_color_manual(values = c("#1B9E77", "#D95F02")) + scale_fill_manual(values = c("#1B9E77", "#D95F02")) + theme(legend.position = "top")


p2 <- dfres_long |> ggplot(aes(x = N, y = mean, color = FeatureSet)) + geom_line() + geom_point() + geom_ribbon(aes(ymin = mean - se, ymax = mean + se, fill = FeatureSet), alpha = 0.2, color = NA) + labs(y = "Cross-validated error", x = "Sample Size") + theme_minimal(base_size = 14) + scale_color_manual(values = c("#1B9E77", "#D95F02")) + scale_fill_manual(values = c("#1B9E77", "#D95F02")) + theme(legend.position = "top")

(p1 + theme_minimal(base_size = 15) + theme(plot.title = element_text(size = 13)) + labs(title = "Week = 3", y = "LOOCV error") + coord_cartesian(ylim = c(0, 0.2)) + geom_hline(linetype ='dashed', color = 'blue', yintercept = 0.05) + scale_color_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + scale_fill_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + theme(legend.position = "none") | p2 + theme_minimal(base_size = 15) + theme(plot.title = element_text(size = 13)) + labs(y = NULL, title = "Week = 4") + coord_cartesian(ylim = c(0, 0.2)) + geom_hline(linetype ='dashed', color = 'blue', yintercept = 0.05) + scale_color_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + scale_fill_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + theme(legend.position = "none") | p3 + theme_minimal(base_size = 15) + theme(plot.title = element_text(size = 13)) + labs(y = NULL, title = "Week = 5") + coord_cartesian(ylim = c(0, 0.2)) + geom_hline(linetype ='dashed', color = 'blue', yintercept = 0.05) + scale_color_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + scale_fill_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + theme(legend.position = "none") | p4 + theme_minimal(base_size = 15) + theme(plot.title = element_text(size = 13)) + labs(y = NULL, title = "Week = 6") + coord_cartesian(ylim = c(0, 0.2)) + geom_hline(linetype ='dashed', color = 'blue', yintercept = 0.05) + scale_color_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + scale_fill_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + theme(legend.position = "none") | p5 + theme_minimal(base_size = 15) + theme(plot.title = element_text(size = 13)) + labs(y = NULL, title = "Week = 7") + coord_cartesian(ylim = c(0, 0.2)) + geom_hline(linetype ='dashed', color = 'blue', yintercept = 0.05) + scale_color_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + scale_fill_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + theme(legend.position = "none") | p6 + theme_minimal(base_size = 15) + labs(y = NULL, title = "Week = 8") + theme(plot.title = element_text(size = 13)) + coord_cartesian(ylim = c(0, 0.2)) + geom_hline(linetype ='dashed', color = 'blue', yintercept = 0.05) + scale_color_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + scale_fill_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + theme(legend.position = "none")) + plot_layout(guides = "collect") & theme(legend.position = "bottom") 

dev.print(pdf, "Results/finalizedDataset/LOOCV_error_Nsample_size_v2.pdf", width = 15, height = 3.5)


# Generate synthetic data
# For H0: classes are not well-separated, for H1: classes are separated by desired effect size

nsim <- 100

simulate_data <- function(wk, fset, n){

  p <- length(fset)
  dataTP <- data |> dplyr::filter(Timepoint == wk) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
  #dataTP <- dataTP |> mutate(across(all_of(fset), ~scale(.x, center = TRUE, scale = TRUE)))
  mod <- cv.glmnet(x = as.matrix(dataTP |> dplyr::select(all_of(fset)) |> dplyr::select_if(function(x) {!all(is.na(x))})), y = dataTP$TxN, family = "binomial", type.measure = "class", relax = TRUE, nfolds = nrow(dataTP))
  theta <- as.numeric(coef(mod, s = "lambda.min"))[-1]
  Sigma <- cov((dataTP |> dplyr::select(all_of(fset)) |> select_if(function(x) {!all(is.na(x))})))

  #Simulate X
  #set.seed(seed)
  X <- MASS::mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
  prob <- 1/(1 + exp(-(X %*% theta)))
  y <- rbinom(n, 1, prob)
  #y <- rep(0, n)
  #ranked <- order(prob)
  #y[ranked[(n/2 + 1):n]] <- 1

  return(list(X = X, y = y, theta = theta, Sigma = Sigma))

}

#Using misclassification error as metric
ff_loocv <- function(X, y, id){

  train <- setdiff(1:nrow(X), id)
  test <- id

  cv_model <- cv.glmnet(X[train, ], y[train], family = "binomial", type.measure = "class")
  pred <- predict(cv_model, X[test, ], type = "class") |> as.numeric()
  err <- (pred != y[test]) |> as.numeric()
  return(err)

}

ff_one_run <- function(wk, fset, n){

  #cat("Processing N:", n, "\n")
  sim_data <- simulate_data(wk = wk, fset = fset, n = n, seed = n)
  X <- sim_data$X
  y <- sim_data$y
  furrr::future_map(1:nrow(X), ~ ff_loocv(X, y, id = .x), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE)) |> unlist() |> mean()
}

#Using AUC as metric
ff_loocv_prob <- function(X, y, id){
  train <- setdiff(1:nrow(X), id)
  test <- id

  cv_model <- cv.glmnet(X[train, ], y[train], family = "binomial", type.measure = "class")
  # Predict probability (type = "response") for the test sample
  pred_prob <- predict(cv_model, X[test, ], type = "response", s = "lambda.min") 
  return(list(true = y[test], prob = as.numeric(pred_prob)))
}

ff_one_run_auc <- function(wk, fset, n){
  
  sim_data <- simulate_data(wk = wk, fset = fset, n = n)
  X <- sim_data$X
  y <- sim_data$y
  results <- furrr::future_map(1:nrow(X), function(i) ff_loocv_prob(X, y, id = i), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))

  true_labels <- sapply(results, function(x) x$true)
  pred_probs <- sapply(results, function(x) x$prob)

  # Compute AUC using pROC
  tmp <- pROC::auc(pROC::roc(true_labels, pred_probs)) |> as.numeric()
  return(tmp) 

}

ff_master <- function(wk, fset, n){

  #res <- furrr::future_map_dbl(1:nsim, ~ ff_one_run(wk = wk, fset = fset, n = n), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))
  #misclassification error
  res <- furrr::future_map_dbl(1:nsim, ~ ff_one_run_auc(wk = wk, fset = fset, n = n), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE)) #auc
  return(res)


}

Nseq <- seq(20, 100, by = 20)
res_features <- furrr::future_map(1:length(Nseq), ~ ff_master(wk = 3, fset = features, n = Nseq[.x]), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))

#lapply(res_features, function(x) sum(x < 0.1)) #misclassification error
lapply(res_features, function(x) sum(x > 0.9)) #auc


res_bird <- furrr::future_map(1:length(Nseq), ~ ff_master(wk = 3, fset = bird, n = Nseq[.x]), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))

#lapply(res_bird, function(x) sum(x < 0.2)) #misclassification error
lapply(res_bird, function(x) sum(x > 0.8)) #auc

auc_threshold <- 0.95

dfres <- data.frame(N = Nseq, JABS = sapply(res_features, function(x) sum(x > auc_threshold) / length(x)) |> unlist(), Bird = sapply(res_bird, function(x) sum(x > auc_threshold) / length(x)) |> unlist())

p4 <- dfres |> tidyr::pivot_longer(cols = -N, names_to = "FeatureSet", values_to = "Power") |> ggplot(aes(x = N, y = Power, color = FeatureSet)) + geom_line() + geom_point(size = 2) + labs(y = "Power", x = "Sample Size") + theme_minimal(base_size = 16) + scale_color_manual(values = c("#1B9E77", "#D95F02")) + scale_fill_manual(values = c("#1B9E77", "#D95F02")) + ggtitle(paste0("Power Analysis (AUC > ", auc_threshold, ")")) 


(p1 + theme(legend.position = "none") + coord_cartesian(ylim = c(0.20, 1)) | p2 + theme(legend.position = "none") + labs(y = NULL) + coord_cartesian(ylim = c(0.20, 1)) | p3 + theme(legend.position = "none") + labs(y = NULL) + coord_cartesian(ylim = c(0.20, 1)) | p4 + theme(legend.position = "bottom") + labs(y = NULL) + coord_cartesian(ylim = c(0.20, 1))) + plot_layout(guides = "collect") & theme(legend.position = "bottom", plot.title = element_text(size = 14))

ggsave("Results/finalizedDataset/LOOCV_error_Nsample_size_withPower_v2.pdf", width = 12.6, height = 3.9)