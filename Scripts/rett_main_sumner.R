libs <- c('dplyr', 'ggplot2', 'readr', 'mixOmics', 'tidymodels', 'glmmLasso', 'brms')
sapply(libs, require, character.only = TRUE)

setwd("/Users/sabnig/Documents/WIP/Misc/Rett")
source("Scripts/rett_functions.R")
source("Scripts/rett_utils.R")

data <- read_csv("Data/final_nextflow_dataset_withtheta_bird.csv") |> dplyr::select(!MouseID) #inconsitent column names
qc <- read_csv("Data/qc_all.csv")
data <- data |> rename(MouseID = mID) |> mutate(mID = as.factor(MouseID)) |> rename(Asymptote = theta1, Slope = theta2, Displacement = theta3)
mIDs <- unique(data$MouseID)
Txs <- unique(data$Tx)

gait <- colnames(data)[12:95]
engineered <- colnames(data)[96:112]
jabs <- colnames(data)[113:208]
fboli <- colnames(data)[209:211]
features <- c(gait, engineered, jabs, fboli)

na_features <- which(apply(data, 2, function(x) sum(is.na(x))) > 0) |> names()
zero_var_features <- which(apply(data[, features], 2, function(x) sd(x)) < 1e-16) |> names()
remove_features <- c(na_features, zero_var_features)
features <- setdiff(features, remove_features)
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
ggsave("Results/rett_lda_loadings.pdf", width = 22.3, height = 5.1)


#GLMMLasso
lambdas <- seq(0, 5, by = 1)
ff <- function(lambda){
    fit <- glmmLasso(fix = (paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data |> mutate_at('Sum_Bird', list(~factor(., ordered = TRUE))), family = cumulative(), lambda = lambda, control = list(standardize = TRUE, center = TRUE)) #rnd = list(mID=~1) #gaussian(link="identity")
    return(fit$bic[[1]])
}

ffn <- function(lambda){
    fit <- glmmLasso(fix = (paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data, family = gaussian(link = 'identity'), lambda = lambda, control = list(standardize = TRUE, center = TRUE)) #rnd = list(mID=~1) #gaussian(link="identity")
    return(fit$bic[[1]])
}

require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(lambdas, ffn, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))

res <- data.frame(lambda = lambdas, bic = unlist(res_list))
res |> ggplot(aes(x = lambda, y = bic)) + geom_line() + geom_point() + theme_classic(base_size = 12) + labs(x = latex2exp::TeX("$\\lambda$"), y = "BIC") + scale_x_continuous(breaks = lambdas)

lambda <- res$lambda[which.min(res$bic)]
fit <- glmmLasso(fix = (paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data |> mutate_at('Sum_Bird', list(~factor(., ordered = TRUE))), family = cumulative(), lambda = lambda, control = list(standardize = TRUE, center = TRUE))

fit <- glmmLasso(fix = (paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data, family = gaussian(link = 'identity'), lambda = lambda, control = list(standardize = TRUE, center = TRUE))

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
df_univariate |> ggplot(aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Tx") + labs(x = "Univariate Bird Scale", y = "Density") + scale_y_continuous(expand = c(0,0)) + geom_vline(xintercept = tau[1], linetype = "dashed") + geom_vline(xintercept = tau[2], linetype = "dashed") + geom_vline(xintercept = tau[3], linetype = "dashed") + geom_vline(xintercept = tau[4], linetype = "dashed") + geom_vline(xintercept = tau[5], linetype = "dashed") + geom_vline(xintercept = tau[6], linetype = "dashed") + geom_vline(xintercept = tau[7], linetype = "dashed") + theme_classic(base_size = 16) + guides(color=guide_legend(title="Tx"))

kfold_fits <- kfold(fit, group = 'mID', chains = 1, save_fits = TRUE, future = TRUE) 

tmp <- kfold_predict(kfold_fits)

dataf <- data |> mutate(TxN = ifelse(Tx == "WT", 0, 1)) #|> mutate(across(features, ~as.vector(scale(., center = TRUE, scale = TRUE))))
fitb <- brm(bf(paste(paste("TxN | trials(1) ~ ", paste(features, collapse = " + "), sep = ""), " + (1|mID)") |> as.formula()), data = dataf, family = binomial(link = "logit"), prior = set_prior(horseshoe(1, scale_global = 1,par_ratio = 0.9)), iter = 5000, warmup = 2000, future = TRUE, control = list(adapt_delta = 0.99), backend = 'cmdstanr')


#Implementing LOOCV (leave one animal out cross-validation) 
fit <- cv.glmmLasso(fix = (paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data, family = gaussian(link = 'identity'), lambda = lambda, control = list(standardize = TRUE, center = TRUE))