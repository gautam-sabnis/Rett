libs <- c('dplyr', 'ggplot2', 'readr', 'mixOmics', 'tidymodels', 'glmmLasso')
sapply(libs, require, character.only = TRUE)

setwd("/Volumes/vkumar/kumarlab-new/Gautam/Misc/Rett")
source("Scripts/rett_functions.R")
source("Scripts/rett_utils.R")

data <- read_csv("Data/Rett_final_nextflow_withtheta_bird.csv") |> dplyr::select(!MouseID) #inconsitent column names
data <- data |> rename(MouseID = mID) |> mutate(mID = as.factor(MouseID))
mIDs <- unique(data$MouseID)
Txs <- unique(data$Tx)

gait <- colnames(data)[12:91]
engineered <- colnames(data)[92:108]
jabs <- colnames(data)[109:204]
fboli <- colnames(data)[205:207]
features <- c(gait, engineered, jabs, fboli)

na_features <- which(apply(data, 2, function(x) sum(is.na(x))) > 0) |> names()
zero_var_features <- which(apply(data[, features], 2, function(x) sd(x)) < 1e-16) |> names()
remove_features <- c(na_features, zero_var_features)
features <- setdiff(features, remove_features)
data <- data |> dplyr::select(!all_of(remove_features))

#PCA and sPLS-DA
tmp <- plot_sparse_dimRed(data = data, features = features)

#GLMMLasso
lambdas <- seq(0, 5, by = 1)
ff <- function(lambda){
    fit <- glmmLasso(fix = (paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = NULL, data = data, family = gaussian(link="identity"), lambda = lambda, control = list(standardize = TRUE)) #rnd = list(mID=~1)
    return(fit$bic)
}

require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(lambdas, ff, .progress = TRUE)

#brms
fit <- brm(bf(paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""), " + (1|mID)") |> as.formula()), data = data, family = gaussian(link="identity"), prior = set_prior("normal(0, 1)", class = "b"), iter = 2000, warmup = 1000, chains = 4, cores = 4, control = list(adapt_delta = 0.95))




####New finalized dataset 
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
#tmp$p1
#ggsave("Results/rett_pca.pdf", width = 23, height = 3.5)
#tmp$p2
#ggsave("Results/rett_lda.pdf", width = 23, height = 3.5)
#tmp$p3
#ggsave("Results/rett_pca_loadings.pdf", width = 22.3, height = 5.1)
#tmp$p4
#ggsave("Results/rett_lda_loadings.pdf", width = 22.3, height = 5.1)


#GLMMLasso
lambdas <- seq(0, 5, by = 1)
ff <- function(lambda){
    fit <- glmmLasso(fix = (paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), rnd = list(mID=~1), data = data |> mutate_at('Sum_Bird', list(~factor(., ordered = TRUE))), family = cumulative(), lambda = lambda, control = list(standardize = TRUE, center = TRUE)) #rnd = list(mID=~1) #gaussian(link="identity")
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
dataf <- data |> mutate_at('Sum_Bird', list(~factor(., ordered = TRUE)))
fit <- brm(bf(paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""), " + (1|mID)") |> as.formula()), data = data |> mutate_at('Sum_Bird', list(~factor(., ordered = TRUE))), family = "cumulative", prior = set_prior(horseshoe(1, scale_global = 5,par_ratio = 0.9)), iter = 5000, warmup = 2000, chains = 1, cores = 4, control = list(adapt_delta = 0.95), backend = 'cmdstanr', threads = threading(4))

df_theta <- fixef(fit)[-c(1:7),1] |> data.frame() |> rownames_to_column(var = 'Feature') |> rename(Coefficient = 'fixef.fit...c.1.7...1.') 
df_theta |> ggplot(aes(x = Feature, y = (Coefficient))) + geom_bar(stat = "identity") + theme_classic(base_size = 12) + labs(x = "Feature", y = "Coefficient") + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("Results/rett_brms_loadings.pdf", width = 18.75, height = 4.9)


tau <- fixef(fit)[c(1:7),1]
X <- data |> dplyr::select(all_of(features)) |> as.matrix()
theta_hat <- as.numeric(df_theta$Coefficient)
df_univariate <- data |> dplyr::select(Tx) |> mutate(score = as.numeric(X%*%theta_hat)) |> mutate(Tx = factor(Tx, ordered = TRUE))
df_univariate |> ggplot(aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Seizure") + labs(x = "Univariate Bird Scale", y = "Density") + scale_y_continuous(expand = c(0,0)) + theme_classic(base_size = 14) + guides(color=guide_legend(title="Tx"))
ggsave("Results/rett_brms_univariate.pdf", width = 6, height = 4.2)

#geom_vline(xintercept = tau[1], linetype = "dashed") + geom_vline(xintercept = tau[2], linetype = "dashed") + geom_vline(xintercept = tau[3], linetype = "dashed") + geom_vline(xintercept = tau[4], linetype = "dashed") + geom_vline(xintercept = tau[5], linetype = "dashed") + geom_vline(xintercept = tau[6], linetype = "dashed") + geom_vline(xintercept = tau[7], linetype = "dashed") +

kfold_fits <- kfold(fit, K = 2, chains = 1, save_fits = TRUE)
kfold_predict(kfold_fits)



##### Alternative PCA and LDA

Xtmp <- scale(X, center = TRUE, scale = TRUE)
tmp <- elasticnet::spca(x = Xtmp,K = 3,para = c(1,1,1), type = 'predictor', sparse = 'penalty', max.iter = 1000)
theta_loadings <- tmp$loadings |> as.matrix()
dfpc <- as.matrix(Xtmp)%*%theta_loadings |> as.matrix() |> bind_cols(dt |> dplyr::select(MouseID, Tx, Timepoint, Sex)) |> mutate(Tx = factor(Tx))
dfpc |> ggplot(aes(x = PC1, y = PC2)) + geom_point(size = 3, aes(color = Tx, shape = Sex)) + stat_ellipse(geom = "polygon", aes(fill = Tx), alpha = 0.3) + ggsci::scale_color_nejm() + ggsci::scale_fill_nejm() + labs(x = paste0("PC1 (", round(pca.results$prop_expl_var$X[1], 2)*100, "%)"), y = paste0("PC2 (", round(pca.results$prop_expl_var$X[2], 2)*100, "%)")) + theme_minimal(base_size = 14) + facet_grid(. ~ Timepoint)


df_loadings <- theta_loadings |> as.data.frame() |> rownames_to_column(var = "Feature") 
df_loadings |> ggplot(aes(x = Feature, y = PC1)) + geom_bar(stat = "identity") + theme_classic(base_size = 12) + labs(x = "Feature", y = "Loading") + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))


tmp <- sparsepca::spca(X, k = 3, scale = TRUE)



Y <- dt |> pull(Tx) |> as.factor()
Xtmp <- dfpc |> dplyr::select(-MouseID, -Tx, -Timepoint, -Sex)
tmp <- rda_high_dim(x = Xtmp, y = Y)
predict(tmp, newdata = Xtmp)

dflda <- as.matrix(Xtmp)%*%tmp$U1 
colnames(dflda) <- paste0("LD", 1:ncol(Xtmp))
dflda <- dflda |> bind_cols(dt |> dplyr::select(MouseID, Tx, Timepoint, Sex)) |> mutate(Tx = factor(Tx))
dflda |> ggplot(aes(x = LD1, y = LD2)) + geom_point(size = 3, aes(color = Tx, shape = Sex)) + stat_ellipse(geom = "polygon", aes(fill = Tx), alpha = 0.3) + ggsci::scale_color_nejm() + ggsci::scale_fill_nejm() + theme_minimal(base_size = 14) + facet_grid(. ~ Timepoint)


tmp <- rda_high_dim_cv(x = Xtmp, y = Y, num_folds = 2, verbose = TRUE, num_gamma = 5, num_lambda = 5, shrinkage_type = 'ridge')

tmpp <- bind_rows(tmp$est$Hemi$XU, tmp$est$WT$XU) 



#Fresh look at the data
