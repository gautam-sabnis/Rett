

simulate_data <- function(wk, fset, n){

  #n <- nrow(dataTP)
  p <- length(fset)
  dataTP <- data |> filter(Timepoint == wk) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
  #dataTP <- dataTP |> mutate(across(all_of(fset), ~scale(.x, center = TRUE, scale = TRUE)))
  mod <- cv.glmnet(x = as.matrix(dataTP |> dplyr::select(all_of(fset)) |> select_if(function(x) {!all(is.na(x))})), y = dataTP$TxN, family = "binomial", type.measure = "class", relax = TRUE, nfolds = nrow(dataTP))
  theta <- as.numeric(coef(mod, s = "lambda.min"))[-1]
  Sigma <- cov((dataTP |> dplyr::select(all_of(fset)) |> select_if(function(x) {!all(is.na(x))})))

  #Simulate X
  X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
  prob <- 1/(1 + exp(-(X %*% theta)))
  y <- rep(0, n)
  ranked <- order(prob)
  y[ranked[(n/2 + 1):n]] <- 1

  return(list(X = X, y = y, theta = theta, Sigma = Sigma))

}

fit_predict_err <- function(X, y){
  data <- data.frame(y = y, X)
  fit <- cv.glmnet(X, y, relax = TRUE, nfolds = nrow(data), type.measure = "class")
  err <- fit$cvm[which(fit$lambda == fit$lambda.min)] |> as.numeric()
  return(err) 
}


ff <- function(wk, fset, n){
    data <- simulate_data(wk = 3, fset = fset, n = n)
    err <- fit_predict_err(data$X, data$y)
    return(err)
}

#power analysis via simulation
N <- seq(10, 50, by = 5)
effect_size <- seq(0.1, 0.2, by = 0.1)
nsim <- 50

results <- data.frame()

for (n in N) {
    cat("Processing sample size:", n, "\n")
  for (scale in effect_size) {
    cat("  Processing effect size scale:", scale, "\n")
    countv <- 0
    countb <- 0
    #for (sim in 1:nsim) {
    #  datav <- simulate_data(wk = 3, fset = features, n = n)
    #  datab <- simulate_data(wk = 3, fset = bird, n = n)
      
    #  errv <- fit_predict_err(datav$X, datav$y)
    #  errb <- fit_predict_err(datab$X, datab$y)
      
      # Simplified test
    #  if (errb < 0.1) {
    #    countb <- countb + 1
    #  }
    #  if (errv < 0.1) {
    #    countv <- countv + 1
    #  }
    #}
    vres_list <- furrr::future_map(1:nsim, ~ ff(wk = 3, fset = features, n = n), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))
    bres_list <- furrr::future_map(1:nsim, ~ ff(wk = 3, fset = bird, n = n), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))

    tmpv <- vres_list |> unlist() < effect_size
    tmpb <- bres_list |> unlist() < effect_size

    powerv <- sum(tmpv) / nsim
    powerb <- sum(tmpb) / nsim

    #powerv <- countv / nsim
    #powerb <- countb / nsim

    results <- rbind(results, data.frame(SampleSize = n, EffectSize = scale, FeatureSet = "video", Power = powerv))
    results <- rbind(results, data.frame(SampleSize = n, EffectSize = scale, FeatureSet = "bird", Power = powerb))
    }
}

print(results)


ggplot(results, aes(x = SampleSize, y = Power, color = FeatureSet)) + geom_line() + geom_point() + labs(y = "Power", x = "Sample Size") + facet_wrap(~EffectSize) + theme_minimal(base_size = 14) + scale_color_manual(values = c("#1B9E77", "#D95F02")) + theme(legend.position = "top")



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


for (n in 1:length(Nseq)){
    cat("Processing N:", Nseq[n], "\n")

    mID0 <- data |> filter(TxN == 0) |> dplyr::select(mID) |> unique() |> pull(mID)
    mID1 <- data |> filter(TxN == 1) |> dplyr::select(mID) |> unique() |> pull(mID)

