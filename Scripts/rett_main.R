libs <- c('dplyr', 'ggplot2', 'readr', 'mixOmics', 'tidymodels', 'glmmLasso', 'mboost', 'circlize', 'ComplexHeatmap')
sapply(libs, require, character.only = TRUE)

setwd("/Users/sabnig/Documents/WIP/Misc/Rett")
source("Scripts/rett_functions.R")
source("Scripts/rett_utils.R")
source("Scripts/cv.glmmLasso/R/cv.glmmLasso.R")
source("Scripts/cv.glmmLasso/R/calc.lossFunction.R")
source("Scripts/cv.glmmLasso/R/computeLambda.R")
source("Scripts/cv.glmmLasso/R/glmmLasso_MultLambdas.R")

data <- read_csv("Data/final_nextflow_dataset_withtheta_bird.csv") |> dplyr::select(!MouseID) #inconsitent column names
qc <- read_csv("Data/qc_all.csv")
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
#features <- setdiff(features, c('Body_Length', 'Speed'))
data <- data |> dplyr::select(!all_of(remove_features))

#PCA and sPLS-DA
tmp <- plot_sparse_dimRed(data = data, features = features)
tmp$p1
ggsave("Results/rett_pca.pdf", width = 23, height = 3.5)
tmp$p2
ggsave("Results/rett_lda.pdf", width = 23, height = 3.5)
tmp$p3
ggsave("Results/rett_pca_loadings.pdf", width = 22.3, height = 5.1)
tmp$p4
ggsave("Results/rett_lda_loadings.pdf", width = 15, height = 4.6)
tmp$p5
ggsave("Results/rett_lda_all.pdf", width = 6.1, height = 4.8)
tmp$ht_cluster
dev.print(pdf, "Results/feature_colors.pdf", width = 15, height = 0.31)
tmp$p6 
dev.print(pdf, "Results/feature_legend.pdf", width = 4.79, height = 0.92)

#Bird features performance in classifying genotype
dataB <- data |> dplyr::select(all_of(c()))


#GLMMLasso
lambdas <- seq(0, 2, by = 1)
ff <- function(lambda){
    fit <- glmmLasso(fix = (paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data |> mutate_at('Sum_Bird', list(~factor(., ordered = TRUE))), family = cumulative(), lambda = lambda, control = list(standardize = TRUE, center = TRUE)) #gaussian(link="identity")
    return(fit$bic[[1]])
}

require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(lambdas, ff, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))

res <- data.frame(lambda = lambdas, bic = unlist(res_list))
res |> ggplot(aes(x = lambda, y = bic)) + geom_line() + geom_point() + theme_classic(base_size = 12) + labs(x = latex2exp::TeX("$\\lambda$"), y = "BIC") + scale_x_continuous(breaks = lambdas)

lambda <- res$lambda[which.min(res$bic)]
fit <- glmmLasso(fix = (paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data |> mutate_at('Sum_Bird', list(~factor(., ordered = TRUE))), family = cumulative(), lambda = lambda, control = list(standardize = TRUE, center = TRUE))

fit$coefficients |> data.frame() |> rownames_to_column(var = 'Feature') |> rename(Coefficient = 'fit.coefficients') |> ggplot(aes(x = Feature, y = Coefficient)) + geom_bar(stat = "identity") + theme_classic(base_size = 12) + labs(x = "Feature", y = "Coefficient") + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

#brms
dataf <- data |> mutate_at('Sum_Bird', list(~factor(., ordered = TRUE))) #|> mutate(across(features, ~as.vector(scale(., center = TRUE, scale = TRUE))))
fit <- brm(bf(paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""), " + (1|mID)") |> as.formula()), data = dataf, family = "cumulative", prior = set_prior(horseshoe(1, scale_global = 5,par_ratio = 0.9)), iter = 5000, warmup = 2000, future = TRUE, control = list(adapt_delta = 0.95), backend = 'cmdstanr')

df_theta <- fixef(fit)[-c(1:7),1] |> data.frame() |> rownames_to_column(var = 'Feature') |> rename(Coefficient = 'fixef.fit...c.1.7...1.') 
df_theta |> ggplot(aes(x = Feature, y = Coefficient)) + geom_bar(stat = "identity") + theme_classic(base_size = 12) + labs(x = "Feature", y = "Coefficient") + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

tau <- fixef(fit)[c(1:7),1]
X <- data |> dplyr::select(all_of(features)) |> as.matrix()
theta_hat <- as.numeric(df_theta$Coefficient)
df_univariate <- data |> dplyr::select(Tx) |> mutate(score = as.numeric(X%*%theta_hat)) |> mutate(Tx = factor(Tx, ordered = TRUE))
df_univariate |> ggplot(aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Seizure") + labs(x = "Univariate Bird Scale", y = "Density") + scale_y_continuous(expand = c(0,0)) + geom_vline(xintercept = tau[1], linetype = "dashed") + geom_vline(xintercept = tau[2], linetype = "dashed") + geom_vline(xintercept = tau[3], linetype = "dashed") + geom_vline(xintercept = tau[4], linetype = "dashed") + geom_vline(xintercept = tau[5], linetype = "dashed") + geom_vline(xintercept = tau[6], linetype = "dashed") + geom_vline(xintercept = tau[7], linetype = "dashed") + theme_classic(base_size = 16) + guides(color=guide_legend(title="Tx"))

kfold_fits <- kfold(fit, K = 2, chains = 1, save_fits = TRUE)

tmp <- posterior_predict(fit, newdata = data |> filter(MouseID == "RE51301"))

tmpp <- posterior_epred(fit, newdata = data |> filter(MouseID == "RE51301")) #replace fit with kfold_fits$fits[[1]]
tmpp2 <- apply(tmpp, MARGIN = c(2,3), mean)
apply(tmpp2, 1, function(x) which.max(x) - 1)

tmpp <- posterior_predict(fit, newdata = data |> filter(MouseID == "RE51301")) #replace fit with kfold_fits$fits[[1]]
tmpp2 <- apply(tmpp, 1, function(x) mode(x))


#Modeling the Bird Score: Implementing LOOCV (leave one animal out cross-validation) 
data <- data.frame(data)
fit <- cv.glmmLasso(fix = (paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data, family = gaussian(link = 'identity'), kfold = 48, lambda.final = 'lambda.1se')

theta_hat <- fit$glmmLasso.final$coefficients[-1]
X <- data |> dplyr::select(all_of(features)) |> as.matrix()
df_univariate <- data |> dplyr::select(Tx) |> mutate(score = as.numeric(X%*%theta_hat)) |> mutate(Tx = factor(Tx, ordered = TRUE))
df_univariate |> ggplot(aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Tx") + labs(x = "Univariate Bird Scale", y = "Density") + theme_classic(base_size = 16) + guides(color=guide_legend(title="Tx"))

fit$glmmLasso.final$coefficients[-1] |> data.frame() |> rownames_to_column(var = 'Feature') |> rename(Coefficient = 'fit.glmmLasso.final.coefficients..1.') |> ggplot(aes(x = Feature, y = Coefficient)) + geom_bar(stat = "identity") + theme_classic(base_size = 12) + labs(x = "Feature", y = "Coefficient") + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

which.min(fit$cvm)
fit$lambdas[which.min(fit$cvm)]
min(fit$cvm)

require(overlapping)
x <- list(X1 = df_univariate |> filter(Tx == "WT") |> pull(score), X2 = df_univariate |> filter(Tx == "Hemi") |> pull(score))

overlap(x, plot = TRUE) 
boot.overlap(x, B = 1000)

lambda <- fit$lambdas[which.min(fit$cvm)]
mIDs <- unique(data$mID)

ff <- function(x){
    fit <- glmmLasso(fix = (paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data |> filter(!mID == mIDs[x]), family = gaussian(link="identity"), lambda = lambda) #control = list(standardize = TRUE, center = TRUE) 
    yhat <- predict(fit, newdata = data |> filter(mID == mIDs[x]))
    return(list(fit = fit, yhat = yhat))
}

require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(mIDs, ff, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))


dfres <- data.frame(pred = lapply(res_list, function(x) x[['yhat']]) |> unlist())
dfres <- dfres |> bind_cols(data |> dplyr::select(mID, Tx, Timepoint, Sum_Bird))


#Modeling the genotype: Implementing LOOCV (leave one animal out cross-validation) 
data <- data.frame(data) |> mutate(TxN = ifelse(Tx == 'WT', 0, 1))
fit <- cv.glmmLasso(fix = (paste(paste("TxN ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data, family = binomial(), kfold = 48, lambda.final = 'lambda.1se')

#Implementing LOOCV (leave one animal out cross-validation) 
data <- data.frame(data)
fit <- cv.glmmLasso(fix = (paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data, family = gaussian(link = 'identity'), kfold = 48, lambda.final = 'lambda.1se')

theta_hat <- fit$glmmLasso.final$coefficients[-1]
X <- data |> dplyr::select(all_of(features)) |> as.matrix()
df_univariate <- data |> dplyr::select(Tx) |> mutate(score = as.numeric(X%*%theta_hat)) |> mutate(Tx = factor(Tx, ordered = TRUE))
df_univariate |> ggplot(aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Tx") + labs(x = "Univariate Bird Scale", y = "Density") + theme_classic(base_size = 16) + guides(color=guide_legend(title="Tx"))

fit$glmmLasso.final$coefficients[-1] |> data.frame() |> rownames_to_column(var = 'Feature') |> rename(Coefficient = 'fit.glmmLasso.final.coefficients..1.') |> ggplot(aes(x = Feature, y = Coefficient)) + geom_bar(stat = "identity") + theme_classic(base_size = 12) + labs(x = "Feature", y = "Coefficient") + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

which.min(fit$cvm)
fit$lambdas[which.min(fit$cvm)]
min(fit$cvm)

require(overlapping)
x <- list(X1 = df_univariate |> filter(Tx == "WT") |> pull(score), X2 = df_univariate |> filter(Tx == "Hemi") |> pull(score))

overlap(x, plot = TRUE) 
boot.overlap(x, B = 1000)

lambda <- fit$lambdas[which.min(fit$cvm)]
mIDs <- unique(data$mID)

ff <- function(x){
    fit <- glmmLasso(fix = (paste(paste("TxN ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data |> filter(!mID == mIDs[x]), family = binomial(), lambda = lambda) #control = list(standardize = TRUE, center = TRUE) 
    yhat <- ifelse(predict(fit, newdata = data |> filter(mID == mIDs[x])) > 0.50, "Hemi", "WT")
    return(list(fit = fit, yhat = yhat))
}

require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(mIDs, ff, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))


dfres <- data.frame(pred = lapply(res_list, function(x) x[['yhat']]) |> unlist())
dfres <- dfres |> bind_cols(data |> dplyr::select(mID, Tx))
sum(dfres$pred == dfres$Tx)/nrow(dfres)


#Modeling the Bird Score by boosting different base-learners: Implementing LOOCV (leave one animal out cross-validation)
require(mboost)
data <- data.frame(data) 
#data$Sum_Bird <- factor(data$Sum_Bird, ordered = TRUE)
mod <- mboost((paste(paste("Sum_Bird ~ brandom(mID) + ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), data = data, family = Laplace(), baselearner = 'bols', control = boost_control(mstop = 5000)) #ols base learner #if Sum_Bird is ordered, use PropOdds() family, otherwise use Gaussian(link = 'identity') or Laplace()

coef <- lapply(coef(mod), function(x) x[[2]]) |> unlist() 
names(coef) <- gsub('bols|[()&]', '', names(coef))
coef <- coef[-1]
dftmp_coef <- data.frame(Feature = names(coef), Coefficient = coef) 
df_coef <- data.frame(Feature = features)
df_coef <- df_coef |> left_join(dftmp_coef, by = 'Feature')
df_coef$Coefficient[df_coef$Coefficient %in% NA] <- 0
df_coef2 <- df_coef |> filter(abs(Coefficient) > 0.05) 
df_coef2$Feature <- factor(df_coef2$Feature, levels = df_coef2$Feature)
df_coef2 <- df_coef2 |> mutate(Coefficient = round(Coefficient, 2))


ggplot(df_coef2, aes(x = Feature, y = Coefficient)) + geom_bar(stat = "identity") + theme_classic(base_size = 12) + labs(x = "Feature", y = latex2exp::TeX("Coefficient, $\\theta$")) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + ggbreak::scale_y_break(c(-7, -93), scales = 1) + ggbreak::scale_y_break(c(7, 11), scales = 1)
X <- data |> dplyr::select(all_of(features)) |> as.matrix()
ggsave("Results/Bird_score_coef2.pdf", width = 6.2, height = 4.5)

col_fun2 <- colorRamp2(c(1,2,3,4), c("#7570B3", '#ffcb69', "#D95F02", "#1B9E77"), transparency = 0)
my_features <- data.frame(Type = ifelse(features %in% gait, 1, ifelse(features %in% engineered, 2, ifelse(features %in% jabs, 3, 4))), Feature = features)
my_features <- my_features |> filter(Feature %in% df_coef$Feature) |> dplyr::select(!Feature)
colnames(my_features) <- ""
ht_cluster <- Heatmap(t(as.matrix(my_features)),cluster_rows = FALSE, cluster_columns = FALSE,col = col_fun2, show_heatmap_legend = FALSE,column_names_gp = gpar(fontsize = 10),row_names_gp = gpar(fontsize = 10),row_names_side = "left")
dev.print(pdf, "Results/composite_score_colors.pdf", width = 6.2, height = 0.31)

dftmp <- data.frame(score = X %*% df_coef$Coefficient) |> bind_cols(data |> dplyr::select(mID, Tx, Timepoint, Sum_Bird))
ggplot(dftmp, aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Tx") + labs(x = "Composite Score", y = "Density") + theme_classic(base_size = 14) + guides(color=guide_legend(title="Tx")) + expand_limits(y = 0)
ggsave("Results/composite_score_density.pdf")


p1 <- dftmp |> filter(Tx == "WT") |> ggplot(aes(x = Timepoint, y = score)) + geom_point(color = "#DF8F44FF") + geom_line(color = "#DF8F44FF") + theme_minimal(base_size = 12) + labs(x = "Timepoint (week)", y = "Composite Score") + scale_x_discrete(limits = unique(dftmp$Timepoint)) + facet_wrap(~mID) + ggtitle("WT")
p2 <- dftmp |> filter(Tx == "Hemi") |> ggplot(aes(x = Timepoint, y = score)) + geom_point(color = "#374E55FF") + geom_line(color = "#374E55FF") + theme_minimal(base_size = 12) + labs(x = "Timepoint (week)", y = NULL) + scale_x_discrete(limits = unique(dftmp$Timepoint)) + facet_wrap(~mID) + ggtitle("Hemi")

p2 + theme(legend.position = 'none') | p1
ggsave("Results/composite_score_timepoint.pdf")


dftmp2 <- dftmp |> group_by(Tx, Timepoint) |> summarize(across(c(score, Sum_Bird), list(mean = mean, sd = sd)), .groups = 'drop') 
p1 <- dftmp2 |> ggplot(aes(x = Timepoint, y = score_mean, color = Tx)) + geom_point(size = 1.5) + geom_line() + geom_errorbar(aes(ymin = score_mean - score_sd, ymax = score_mean + score_sd), width = 0.2) + theme_minimal(base_size = 14) + labs(x = "Timepoint (week)", y = "Composite Score") + ggsci::scale_color_jama(name = 'Tx') + scale_x_discrete(limits = unique(dftmp2$Timepoint)) + scale_y_continuous(breaks = seq(0,7))
p2 <- dftmp2 |> ggplot(aes(x = Timepoint, y = Sum_Bird_mean, color = Tx)) + geom_point(size = 1.5) + geom_line() + geom_errorbar(aes(ymin = Sum_Bird_mean - Sum_Bird_sd, ymax = Sum_Bird_mean + Sum_Bird_sd), width = 0.2) + theme_minimal(base_size = 14) + labs(x = "Timepoint (week)", y = "Bird Score") + ggsci::scale_color_jama(name = 'Tx') + scale_x_discrete(limits = unique(dftmp2$Timepoint)) + scale_y_discrete(limits = seq(1,6))

p2 + theme(legend.position = 'none') | p1
ggsave("Results/composite_score_bird_score_timepoint.pdf", width = 10.2, height = 4.6)
#tmp <- cvrisk(mod)

cv10f <- cv(model.weights(mod), type = "kfold") #type = "bootstrap"
tmp <- cvrisk(mod, folds = cv10f, papply = lapply)

mstop <- mstop(tmp)
mIDs <- unique(data$mID)

ff <- function(x){
    datat <- data |> filter(!mID == mIDs[x]) 
    datat$mID <- droplevels(datat$mID)
    mod <- gamboost((paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), data = datat, family = Laplace(), baselearner = 'bols', control = boost_control(mstop = mstop)) #ols base learner #if Sum_Bird is ordered, use PropOdds() family, otherwise use Gaussian(link = 'identity') or Laplace()
    yhat <- predict(mod, data |> filter(mID == mIDs[x]), type = 'response') #type = 'class'
    return(list(mod = mod, yhat = yhat))
}

require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(mIDs, ff, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))
dfres <- data.frame(pred = lapply(res_list, function(x) x[['yhat']]) |> unlist())
dfres <- dfres |> bind_cols(data |> dplyr::select(mID, Tx, Timepoint, Sum_Bird))

#Ordered Bird Score
tab <- dfres |> dplyr::select(pred, Sum_Bird) |> table() |> as_tibble()
plot_confusion_matrix(tab, target_col = "Sum_Bird", prediction_col = "pred", counts_col = 'n', add_sums = TRUE, place_x_axis_above = FALSE, palette = "Oranges", add_col_percentages = FALSE, add_row_percentages = FALSE, rotate_y_text = TRUE) + theme_minimal(base_size = 14) 

ev <- evaluate(data = dfres |> mutate_at(c('Sum_Bird', 'pred'), as.character), target_col = "Sum_Bird", prediction_cols = "pred", type = "multinomial", id_method = "mean")

ev <- dfres |> dplyr::group_by(Timepoint,Tx) |> mutate_at(c('Sum_Bird', 'pred'), as.character) |> evaluate(target_col = "Sum_Bird", prediction_cols = "pred", type = "multinomial", id_method = "mean")

ev |> ggplot(aes(x = Timepoint, y = `Overall Accuracy`, color = Tx)) + geom_point(size = 1.5) + geom_line() + theme_minimal(base_size = 13) + labs(x = "Timepoint (week)", y = "Accuracy") + ggsci::scale_color_jama(name = 'Tx') + scale_x_discrete(limits = unique(ev$Timepoint))


#Continuous Bird Score
ev <- evaluate(data = dfres, target_col = "Sum_Bird", prediction_cols = "pred", type = "gaussian", id_method = "mean")

ev$Predictions |> bind_cols(data |> dplyr::select(mID, Tx, Timepoint)) |> ggplot(aes(x = Target, y = Prediction, color = Tx)) + geom_point() + geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") + theme_minimal(base_size = 16) + labs(x = "Observed Bird Score", y = "Predicted Bird Score") + ggsci::scale_color_jama(name = 'Tx')

dfres |> group_by(Timepoint, Tx) |> evaluate(target_col = "Sum_Bird", prediction_cols = "pred", type = "gaussian", id_method = "mean") |> dplyr::select(Timepoint, Tx, MAE, RMSE) |> tidyr::pivot_longer(cols = c("MAE", "RMSE"), names_to = "Metric", values_to = "Value") |> ggplot(aes(y = Value, x = Metric, fill = Tx)) + geom_bar(stat = 'identity', position = 'dodge') + theme_minimal(base_size = 12) + labs(x = "Metric", y = "Value") + ggsci::scale_fill_jama(name = 'Tx')

ev <- dfres |> group_by(Timepoint, Tx) |> evaluate(target_col = "Sum_Bird", prediction_cols = "pred", type = "gaussian", id_method = "mean") 

ev |> ggplot(aes(y = MAE, x = Timepoint, color = Tx)) + geom_point() + geom_line() + theme_minimal(base_size = 14) + labs(x = "Timepoint", y = "MAE") + ggsci::scale_color_jama(name = 'Tx') + scale_x_discrete(limits = unique(ev$Timepoint))


dfres |> mutate(Diff = pred - Sum_Bird) |> group_by(Tx) |> summarise(MAE = mean(abs(Diff)), RMSE = sqrt(mean(Diff^2)), R2 = cor(pred, Sum_Bird)^2)

dfres |> ggplot(aes(x = pred, y = Sum_Bird)) + geom_point() + geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") + theme_classic(base_size = 16) + labs(x = "Predicted Bird Score", y = "Observed Bird Score") + facet_wrap(~Tx)


#Modeling Age by boosting different base-learners: Implementing LOOCV (leave one animal out cross-validation)
require(mboost)
data <- data.frame(data)
mod <- gamboost((paste(paste("age_wks ~ brandom(mID) + ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), data = data, family = Laplace(), baselearner = 'bols', control = boost_control(mstop = 1000)) #ols base learner

mod <- mboost((paste(paste("age_wks ~ brandom(mID) + ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), data = data, family = Laplace(), baselearner = 'btree', control = boost_control(mstop = 1000)) #tree base learner 

#tmp <- cvrisk(mod)

cv10f <- cv(model.weights(mod), type = "kfold") #type = "bootstrap"
tmp <- cvrisk(mod, folds = cv10f, papply = lapply)

mstop <- mstop(tmp)
mIDs <- unique(data$mID)

ff <- function(x){
    datat <- data |> filter(!mID == mIDs[x]) 
    datat$mID <- droplevels(datat$mID)
    mod <- gamboost((paste(paste("age_wks ~ Timepoint + ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), data = datat, family = Laplace(), baselearner = 'btree', control = boost_control(mstop = mstop)) #ols base learner
    yhat <- predict(mod, data |> filter(mID == mIDs[x]))
    return(list(mod = mod, yhat = yhat))
}

require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(mIDs, ff, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))
dfres <- data.frame(pred = lapply(res_list, function(x) x[['yhat']]) |> unlist())
dfres <- dfres |> bind_cols(data |> dplyr::select(mID, Tx, Timepoint, Sum_Bird, age_wks))

ev <- evaluate(data = dfres, target_col = "age_wks", prediction_cols = "pred", type = "gaussian", id_method = "mean")

dfres |> group_by(Tx) |> evaluate(target_col = "age_wks", prediction_cols = "pred", type = "gaussian", id_method = "mean") |> dplyr::select(Tx, MAE, RMSE) |> tidyr::pivot_longer(cols = c("MAE", "RMSE"), names_to = "Metric", values_to = "Value") |> ggplot(aes(y = Value, x = Metric, fill = Tx)) + geom_bar(stat = 'identity', position = 'dodge') + theme_minimal(base_size = 12) + labs(x = "Metric", y = "Value") + ggsci::scale_fill_jama(name = 'Tx')

dfres |> group_by(mID) |> evaluate(target_col = "age_wks", prediction_cols = "pred", type = "gaussian", id_method = "mean") |> dplyr::select(mID, MAE, RMSE) |> tidyr::pivot_longer(cols = c("MAE", "RMSE"), names_to = "Metric", values_to = "Value") |> ggplot(aes(y = Value, x = Metric)) + geom_boxplot() + theme_classic(base_size = 16) + labs(x = "Metric", y = "Value") + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))


ev$Predictions |> bind_cols(data |> dplyr::select(mID, Tx, Timepoint, age_wks)) |> ggplot(aes(x = Target, y = Prediction, color = Tx)) + geom_point() + geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") + theme_minimal(base_size = 14) + labs(x = "Age (weeks)", y = "Predicted Age") + ggsci::scale_color_jama(name = 'Tx')


dfres |> mutate(Diff = pred - age_wks) |> summarise(MAE = mean(abs(Diff)), RMSE = sqrt(mean(Diff^2)), R2 = cor(pred, age_wks)^2)

dfres |> ggplot(aes(x = pred, y = age_wks)) + geom_point() + geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") + theme_classic(base_size = 16) + labs(x = "Predicted Bird Score", y = "Observed Bird Score") + facet_wrap(~Tx)


#Modeling Genotype by boosting different base-learners: Implementing LOOCV (leave one animal out cross-validation)
slope <- function(x) {
    current_data <- pick(everything())   
    return(coef(lm(x ~ current_data$Timepoint))[2])
}
#data2 <- data |> group_by(mID) |> summarize(across(c(all_of(features), Sum_Bird), list(mean = mean, sd = sd)), across(c(Tx), first), .groups = 'drop') #|> mutate_all(~as.vector(scale(., center = TRUE, scale = TRUE)))
data2 <- data |> group_by(mID) |> summarize(across(c(all_of(features), Sum_Bird), list(mean = mean, sd = sd)), .groups = 'drop')
dfTx <- data |> group_by(mID) |> dplyr::select(mID, Tx) |> distinct()
data2 <- data2 |> left_join(dfTx, by = 'mID')
features2 <- data2 |> dplyr::select(-mID, -Tx) |> colnames() |> setdiff(c('Sum_Bird_mean', 'Sum_Bird_sd', 'Sum_Bird_slope')) #remove Sum_Bird features
features2 <- setdiff(features2, features2[grepl('Body_Length', features2)])

####Skip the block and go to line 345 directly (require(mboost))
data2 <- data |> filter(Timepoint == 3)
features2 <- features
X <- data2 |> dplyr::select(all_of(features2)) |> as.matrix()
X <- scale(X, center = TRUE, scale = TRUE) #standardize features
pca_res <- prcomp(X, center = TRUE, scale. = TRUE)
summary(pca_res)
Xpc <- pca_res$x[, 1:16]
data2 <- data.frame(cbind(data2 |> dplyr::select(mID, Tx), Xpc)) #keep mID and Tx columns
features2 <- colnames(data2)[-c(1,2)] #update features2 to match the PCA features
mIDs <- unique(data2$mID)
data2 <- data.frame(data2) |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())

require(mboost)
data2 <- data.frame(data2) |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())
mod <- mboost((paste(paste("TxN ~ ", paste(features2, collapse = " + "), sep = ""))) |> as.formula(), data = data2, family = Binomial(), baselearner = 'bols', control = boost_control(mstop = 100)) #ols base learner

#modtree <- mboost((paste(paste("TxN ~ ", paste(features2, collapse = " + "), sep = ""))) |> as.formula(), data = data2, family = Binomial(), baselearner = 'btree', control = boost_control(mstop = 100)) #tree base learner 

#tmp <- cvrisk(mod)

cv10f <- cv(model.weights(mod), type = "kfold") #type = "bootstrap"
tmp <- cvrisk(mod, folds = cv10f, papply = lapply)

mstop <- mstop(tmp)
mIDs <- unique(data2$mID)

ff <- function(x){
    cat("Processing mouse ID:", mIDs[x], "\n")
    datat <- data2 |> filter(!mID == mIDs[x]) 
    datat$mID <- droplevels(datat$mID)
    #datat$TxN <- sample(datat$TxN, length(datat$TxN))
    mod <- mboost((paste(paste("TxN ~ ", paste(features2, collapse = " + "), sep = ""))) |> as.formula(), data = datat, family = Binomial(), baselearner = 'bols', control = boost_control(mstop = mstop)) #ols base learner
    yhat <- predict(mod, data2 |> filter(mID == mIDs[x]), type = 'class')
    return(list(mod = mod, yhat = yhat))
}

require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(mIDs, ff, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))
dfres <- data.frame(pred = lapply(res_list, function(x) x[['yhat']]) |> unlist()) |> mutate(pred = ifelse(pred == "1", "Hemi", "WT"))
dfres <- dfres |> bind_cols(data2 |> dplyr::select(mID, Tx, TxN))

tab <- dfres |> dplyr::select(pred, Tx) |> table() |> as_tibble() 
plot_confusion_matrix(tab, target_col = "Tx", prediction_col = "pred", counts_col = 'n', place_x_axis_above = FALSE, palette = "Oranges") + theme_minimal(base_size = 14) + labs(x = 'True Genotype', y = 'Predicted Genotype')

ev <- evaluate(data = dfres |> mutate_at(c('Tx', 'pred'), as.character), target_col = "Tx", prediction_cols = "pred", type = "binomial", id_method = "mean")

dfres |> dplyr::group_by(Timepoint) |> evaluate(target_col = "Tx", prediction_cols = "pred", type = "multinomial", id_method = "mean") 


dfres |> mutate(Correct = pred == Tx) |> summarize(Accuracy = sum(Correct)/n(), Accuracy_WT = sum(Correct[Tx == "WT"])/sum(Tx == "WT"), Accuracy_Hemi = sum(Correct[Tx == "Hemi"])/sum(Tx == "Hemi"))

yhat <- numeric(length(mIDs))
for (m in 1:length(mIDs)) {
    cat("Mouse ID:", mIDs[m], "\n")
    datat <- data2 |> filter(!mID == mIDs[m]) 
    datat$mID <- droplevels(datat$mID)
    #datat$TxN <- sample(datat$TxN, length(datat$TxN), replace = TRUE) #shuffle TxN
    mod <- mboost((paste(paste("TxN ~ ", paste(features2, collapse = " + "), sep = ""))) |> as.formula(), data = datat, family = Binomial(), baselearner = 'bols', control = boost_control(mstop = mstop)) #ols base learner
    prob <- predict(mod, data2 |> filter(mID == mIDs[m]), type = 'response')
    yhat[m] <- ifelse(prob > 0.50, "Hemi", "WT")
}

dfres <- data2 |> dplyr::select(mID, Tx, TxN) |> mutate(pred = yhat, yhatN = ifelse(pred == "Hemi", 1, 0))

ev <- evaluate(data = dfres |> mutate_at(c('Tx', 'pred'), as.character), target_col = "Tx", prediction_cols = "pred", type = "binomial", id_method = "mean")

tab <- dfres |> dplyr::select(pred, Tx) |> table() |> as_tibble() 
plot_confusion_matrix(tab, target_col = "Tx", prediction_col = "pred", counts_col = 'n', place_x_axis_above = FALSE, palette = "Oranges") + theme_minimal(base_size = 14) + labs(x = 'True Genotype', y = 'Predicted Genotype')


##glmnet
require(glmnet)

ff <- function(x){
    cat("Processing mouse ID:", mIDs[x], "\n")
    datat <- data2 |> filter(!mID == mIDs[x]) 
    datat$mID <- droplevels(datat$mID)
    mod <- cv.glmnet(x = as.matrix(datat |> dplyr::select(all_of(features2))), y = datat$TxN, family = "binomial") 
    yhat <- predict(mod, newx = data2 |> filter(mID == mIDs[x]) |> dplyr::select(all_of(features2)), type = 'class', s = "lambda.1se")[1,1] |> as.factor()
    #names(yhat) <- NULL
    return(list(mod = mod, yhat = yhat))
}

#Code below is for testing purposes to check the validity of parallel runs using furrr (The results have been verified)
tmp <- numeric(length(mIDs))
for (x in 1:length(mIDs)) {
    #cat("Processing mouse ID:", mIDs[x], "\n")
    datat <- data2 |> filter(!mID == mIDs[x]) 
    datat$mID <- droplevels(datat$mID)
    mod <- cv.glmnet(x = as.matrix(datat |> dplyr::select(all_of(features2))), y = datat$TxN, family = "binomial") 
    tmp[x] <- predict(mod, newx = data2 |> filter(mID == mIDs[x]) |> dplyr::select(all_of(features2)), type = 'class', s = "lambda.1se")[1,] |> as.numeric()
    tmp[x] <- ifelse(tmp[x] == 1, "Hemi", "WT")

}
dfres <- data.frame(pred = tmp)
dfres <- dfres |> bind_cols(data2 |> dplyr::select(mID, Tx, TxN))
tab <- dfres |> dplyr::select(pred, Tx) |> table() |> as_tibble() 
plot_confusion_matrix(tab, target_col = "Tx", prediction_col = "pred", counts_col = 'n', place_x_axis_above = FALSE, palette = "Oranges") + theme_minimal(base_size = 14) + labs(x = 'True Genotype', y = 'Predicted Genotype')

require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(mIDs, ff, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))
dfres <- data.frame(pred = lapply(res_list, function(x) x[['yhat']]) |> unlist()) |> mutate(pred = ifelse(pred == "1", "Hemi", "WT"))
dfres <- dfres |> bind_cols(data2 |> dplyr::select(mID, Tx, TxN))

tab <- dfres |> dplyr::select(pred, Tx) |> table() |> as_tibble() 
plot_confusion_matrix(tab, target_col = "Tx", prediction_col = "pred", counts_col = 'n', place_x_axis_above = FALSE, palette = "Oranges") + theme_minimal(base_size = 14) + labs(x = 'True Genotype', y = 'Predicted Genotype')

ev <- evaluate(data = dfres |> mutate_at(c('Tx', 'pred'), as.character), target_col = "Tx", prediction_cols = "pred", type = "binomial", id_method = "mean")



########power-related
Nseq <- seq(8, 48, by = 4)

ff <- function(x){

    cat("Processing mouse ID:", mIDs[x], "\n")
    datat <- data2|> filter(!mID == mIDs[x]) 
    datat$mID <- droplevels(datat$mID)
    mod <- cv.glmnet(x = as.matrix(datat |> dplyr::select(all_of(features2))), y = datat$TxN, family = "binomial") 
    yhat <- predict(mod, newx = data2|> filter(mID == mIDs[x]) |> dplyr::select(all_of(features2)), type = 'class', s = "lambda.1se")[1,1] |> as.factor()
    names(yhat) <- NULL
    return(list(mod = mod, yhat = yhat))

}

nboot <- 10
ev <- lapply(1:length(Nseq), function(x) matrix(nrow = nboot, ncol = 15))

#For bird features
features2 <- lapply(c('mean', 'sd'), function(x) paste0(bird, "_", x)) |> unlist()

for (n in 1:length(Nseq)){
    cat("Processing N:", Nseq[n], "\n")

    mID0 <- data2 |> filter(TxN == 0) |> dplyr::select(mID) |> unique() |> pull(mID)
    mID1 <- data2 |> filter(TxN == 1) |> dplyr::select(mID) |> unique() |> pull(mID)

    for (b in 1:nboot){
        cat("Processing bootstrap iteration:", b, "\n")
        mIDsamples <- c(sample(mID0, Nseq[n]/2, replace = FALSE), sample(mID1, Nseq[n]/2, replace = FALSE))
        data2sub <- data2 |> filter(mID %in% mIDsamples)
        mIDsub <- unique(data2sub$mID)

        na_features <- which(apply(data2sub, 2, function(x) sum(is.na(x))) > 0) |> names()
        zero_var_features <- which(apply(data2sub[, features2], 2, function(x) sd(x)) < 1e-16) |> names()
        remove_features <- c(na_features, zero_var_features)
        features2_filtered <- setdiff(features2, remove_features)

        X <- data2sub |> dplyr::select(all_of(features2_filtered)) |> as.matrix()
        X <- scale(X, center = TRUE, scale = TRUE) #standardize features
        pca_res <- prcomp(X, center = TRUE, scale. = TRUE)
        npcs <- which(cumsum(pca_res$sdev^2/sum(pca_res$sdev^2)) > 0.95)[1]
        Xpc <- pca_res$x[, 1:npcs]
        data2sub <- data.frame(cbind(data2sub |> dplyr::select(mID, Tx), Xpc)) #keep mID and Tx columns
        features3 <- colnames(data2sub)[-c(1,2)] #update features2 to match the PCA features
        mIDs <- unique(data2sub$mID)
        data2sub <- data.frame(data2sub) |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())

        tmp <- numeric(length(mIDs))
        for (x in 1:length(mIDs)) {
            #cat("Processing mouse ID:", mIDs[x], "\n")
            datat <- data2sub |> filter(!mID == mIDs[x]) 
            datat$mID <- droplevels(datat$mID)
            mod <- cv.glmnet(x = as.matrix(datat |> dplyr::select(all_of(features3))), y = datat$TxN, family = "binomial") 
            tmp[x] <- predict(mod, newx = data2sub |> filter(mID == mIDs[x]) |> dplyr::select(all_of(features3)), type = 'class', s = "lambda.1se")[1,] |> as.numeric()
            tmp[x] <- ifelse(tmp[x] == 1, "Hemi", "WT")
            }
        dfres <- data.frame(pred = tmp)
        dfres <- dfres |> bind_cols(data2sub |> dplyr::select(mID, Tx, TxN))
        tab <- dfres |> dplyr::select(pred, Tx) |> table() |> as_tibble()

        ev[[n]][b,] <- evaluate(data = dfres |> mutate_at(c('Tx', 'pred'), as.character), target_col = "Tx", prediction_cols = "pred", type = "binomial", id_method = "mean")[1:15] |> unlist()


    }

    #mIDsamples <- c(sample(mID0, Nseq[n]/2, replace = FALSE), sample(mID1, Nseq[n]/2, replace = FALSE))
    #data2sub <- data2 |> filter(mID %in% mIDsamples)
    #mIDsub <- unique(data2sub$mID)

    #X <- data2sub |> dplyr::select(all_of(features2)) |> as.matrix()
    #X <- scale(X, center = TRUE, scale = TRUE) #standardize features
    #pca_res <- prcomp(X, center = TRUE, scale. = TRUE)
    #summary(pca_res)
    #npcs <- which(cumsum(pca_res$sdev^2/sum(pca_res$sdev^2)) > 0.95)[1]
    #Xpc <- pca_res$x[, 1:npcs]
    #data2sub <- data.frame(cbind(data2sub |> dplyr::select(mID, Tx), Xpc)) #keep mID and Tx columns
    #features3 <- colnames(data2sub)[-c(1,2)] #update features2 to match the PCA features
    #mIDs <- unique(data2sub$mID)
    #data2sub <- data.frame(data2sub) |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())

    #tmp <- numeric(length(mIDs))
    #for (x in 1:length(mIDs)) {
        #cat("Processing mouse ID:", mIDs[x], "\n")
    #    datat <- data2sub |> filter(!mID == mIDs[x]) 
    #    datat$mID <- droplevels(datat$mID)
    #    mod <- cv.glmnet(x = as.matrix(datat |> dplyr::select(all_of(features3))), y = datat$TxN, family = "binomial") 
    #    tmp[x] <- predict(mod, newx = data2sub |> filter(mID == mIDs[x]) |> dplyr::select(all_of(features3)), type = 'class', s = "lambda.1se")[1,] |> as.numeric()
    #    tmp[x] <- ifelse(tmp[x] == 1, "Hemi", "WT")
    #    }
    #dfres <- data.frame(pred = tmp)
    #dfres <- dfres |> bind_cols(data2sub |> dplyr::select(mID, Tx, TxN))
    #tab <- dfres |> dplyr::select(pred, Tx) |> table() |> as_tibble() 
    
    #require(future)
    #plan(multisession, workers = availableWorkers() |> length())
    #res_list <- furrr::future_map(mIDsub, ff, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))
    
    #dfres <- data.frame(pred = lapply(res_list, function(x) x[['yhat']]) |> unlist()) |> mutate(pred = ifelse(pred == "1", "Hemi", "WT"))
    #dfres <- dfres |> bind_cols(data2sub |> dplyr::select(mID, Tx, TxN))
    
    #tab <- dfres |> dplyr::select(pred, Tx) |> table() |> as_tibble() 
    #plot_confusion_matrix(tab, target_col = "Tx", prediction_col = "pred", counts_col = 'n', place_x_axis_above = FALSE, palette = "Oranges") + theme_minimal(base_size = 14) + labs(x = 'True Genotype', y = 'Predicted Genotype')
    
    #ev[[n]] <- evaluate(data = dfres |> mutate_at(c('Tx', 'pred'), as.character), target_col = "Tx", prediction_cols = "pred", type = "binomial", id_method = "mean")
}







#####Permutation test

ff <- function(x){
    datat <- data2
    datat$TxN <- sample(datat$TxN, length(datat$TxN), replace = TRUE) #shuffle TxN
    mod <- mboost((paste(paste("TxN ~ ", paste(features2, collapse = " + "), sep = ""))) |> as.formula(), data = datat, family = Binomial(), baselearner = 'bols', control = boost_control(mstop = )) #ols base learner
    true <- datat$TxN
    pred <- predict(mod, datat, type = 'class')
    acc <- sum(true == pred) / length(true)
    return(acc)    
}

require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(seq(100), ff, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))


####
ff_grid <- function(x, model, base_learner){
    datat <- data |> filter(!mID == mIDs[x]) 
    datat$mID <- droplevels(datat$mID)
    
    mod <- mboost(model, data = datat, family = Laplace(), 
                   baselearner = base_learner, 
                   control = boost_control(mstop = 50))
    yhat <- predict(mod, data |> filter(mID == mIDs[x]), type = 'response')
    
    return(list(
        mod = mod, 
        yhat = yhat, 
        formula = model,
        baselearner = base_learner
    ))
}


model_list <- list(
    M1 <- as.formula(paste("Sum_Bird ~ ", paste(features, collapse = " + "))),
    M2 <- as.formula(paste("Sum_Bird ~ Timepoint + ", paste(features, collapse = " + ")))
    #M3 <- as.formula(paste("Sum_Bird ~ Timepoint + Tx + ", paste(features, collapse = " + ")))
)

base_learners <- c("bols")

param_grid <- expand.grid(
    mID_idx = seq_along(mIDs),
    model_idx = seq_along(model_list),
    baselearner_idx = seq_along(base_learners),
    stringsAsFactors = FALSE
)

# Wrapper function
ff_wrapper <- function(row_idx) {
    mID_idx <- param_grid$mID_idx[row_idx]
    model_idx <- param_grid$model_idx[row_idx]
    baselearner_idx <- param_grid$baselearner_idx[row_idx]
    
    result <- ff_grid(
        x = mID_idx,
        model = model_list[[model_idx]],
        base_learner = base_learners[baselearner_idx]
    )
    
    result$model_name <- names(model_list)[model_idx]
    result$combination_id <- paste0("F", model_idx, "_B", baselearner_idx, "_M", mID_idx)
    
    return(result)
}

require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(seq(nrow(param_grid)), ff_wrapper,
                             .progress = TRUE, 
                             .options = furrr::furrr_options(seed = TRUE))




#M1, M2, M3 models

