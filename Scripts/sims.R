#sims

library(MASS)      # for lda()
library(mvtnorm)   # for rmvnorm()

set.seed(1)
sim_lda <- function(n, p, rho = 0.7, delta = 1, reps = 20) {
  ar_cor <- outer(1:p, 1:p, function(i, j) rho^abs(i-j)) # AR(1) correlation matrix
  err <- numeric(reps)
  
  for (r in 1:reps) {
    # Simulate class means (classes separated by delta)
    mu1 <- rep(0, p)
    mu2 <- c(rep(1, ceiling(p/5)), rep(0, p - ceiling(p/5)))

    X1 <- rmvnorm(n/2, mean=mu1, sigma=ar_cor)
    X2 <- rmvnorm(n/2, mean=mu2, sigma=ar_cor)
    X <- rbind(X1, X2)
    y <- factor(c(rep(0, n/2), rep(1, n/2)))

    # Test data with matching column names
    X1t <- rmvnorm(100, mean=mu1, sigma=ar_cor)
    X2t <- rmvnorm(100, mean=mu2, sigma=ar_cor)
    xtest <- rbind(X1t, X2t)
    ytest <- factor(c(rep(0,100), rep(1,100)))
    colnames(X) <- colnames(xtest) <- paste0("X", 1:p)
    train <- data.frame(X, y)
    test <- data.frame(xtest)

    fit <- lda(y ~ ., data = train)
    pred <- predict(fit, newdata = test)$class
    err[r] <- mean(pred != ytest)
    }
    mean(err)
    #sd(err)/sqrt(length(err))
}

# Run for different n and p values
results <- expand.grid(n = c(200), p = c(100, 200, 300))
results$error <- mapply(sim_lda, results$n, results$p)
print(results)







#repeated measures LDA 

library(MASS)
library(mvtnorm)

set.seed(1)
sim_lda_repeated <- function(n_subjects, repeats_per_subject, p, rho = 0.5, delta = 1, sigma_subject = 1, reps = 10) {
  ar_cor <- outer(1:p, 1:p, function(i, j) rho^abs(i-j))
  err <- numeric(reps)
  n <- n_subjects * repeats_per_subject
  
  for (r in 1:reps) {
    # Class means
    mu1 <- rep(0, p)
    mu2 <- c(rep(delta, ceiling(p/5)), rep(0, p - ceiling(p/5)))
    
    # Subject IDs and class assignment
    subj_id <- rep(1:n_subjects, each = repeats_per_subject)
    class_lab <- factor(rep(sample(0:1, n_subjects, replace = TRUE), each = repeats_per_subject))
    
    # Draw subject random effects (shared across all repeats for a subject)
    subj_effects <- mvtnorm::rmvnorm(n_subjects, mean = rep(0, p), sigma = diag(sigma_subject, p))
    
    # Simulate features: base on class mean + subject effect + feature AR(1) noise
    X <- matrix(NA, n, p)
    for (i in 1:n) {
      class_mu <- if (class_lab[i] == 0) mu1 else mu2
      X[i, ] <- class_mu + subj_effects[subj_id[i], ] + mvtnorm::rmvnorm(1, mean = rep(0, p), sigma = ar_cor)
    }
    
    # Prepare training data frame
    colnames(X) <- paste0("X", 1:p)
    train <- data.frame(X, y = class_lab, subj = subj_id)
    
    # Simulate a fully independent test set for evaluation
    X1t <- rmvnorm(100, mean = mu1, sigma = ar_cor)
    X2t <- rmvnorm(100, mean = mu2, sigma = ar_cor)
    xtest <- rbind(X1t, X2t)
    ytest <- factor(c(rep(0,100), rep(1,100)))
    colnames(xtest) <- paste0("X", 1:p)
    test <- data.frame(xtest)
    
    # Fit LDA ignoring subject (naive LDA)
    fit <- lda(y ~ ., data = train[, -ncol(train)])  # drop subj column for LDA
    pred <- predict(fit, newdata = test)$class
    err[r] <- mean(pred != ytest)
  }
  mean(err)
}

# Example
results <- expand.grid(n_subjects = 50, repeats_per_subject = 4, p = c(100, 200, 300))
results$error <- mapply(
  sim_lda_repeated, 
  results$n_subjects,
  results$repeats_per_subject,
  results$p
)
print(results)
