#Code for the complete data set that Michelle shared on 2025/08/14
libs <- c('dplyr', 'ggplot2', 'readr', 'mixOmics', 'tidymodels', 'glmmLasso', 'mboost', 'circlize', 'ComplexHeatmap')
sapply(libs, require, character.only = TRUE)

setwd("/Users/sabnig/Documents/WIP/Misc/Rett")
source("Scripts/rett_functions.R")
source("Scripts/rett_utils.R")
source("Scripts/cv.glmmLasso/R/cv.glmmLasso.R")
source("Scripts/cv.glmmLasso/R/calc.lossFunction.R")
source("Scripts/cv.glmmLasso/R/computeLambda.R")
source("Scripts/cv.glmmLasso/R/glmmLasso_MultLambdas.R")

data <- read_csv("Data/final_nextflow_dataset_withtheta_bird_v2.csv") |> dplyr::select(!MouseID) #inconsitent column names
qc <- read_csv("Data/qc_all.csv")
data <- data |> rename(MouseID = mID) |> mutate(mID = as.factor(MouseID)) |> rename(Asymptote = theta1, Slope = theta2, Displacement = theta3) |> mutate(Tx = case_when(mID %in% 'RE51304' ~ 'WT', TRUE ~ Tx))
mIDs <- unique(data$MouseID)
Txs <- unique(data$Tx)

gait <- colnames(data)[14:95]
engineered <- colnames(data)[96:112]
jabs <- colnames(data)[113:208]
fboli <- colnames(data)[209:211]
bird <- colnames(data)[215:220]
features <- c(gait, engineered, jabs, fboli) 

na_features <- which(apply(data, 2, function(x) sum(is.na(x))) > 0) |> names() |> setdiff(c('Weight', 'Sum_Bird'))
zero_var_features <- which(apply(data[, features], 2, function(x) sd(x)) < 1e-16) |> names()
remove_features <- c(na_features, zero_var_features)
features <- setdiff(features, remove_features)
#features <- setdiff(features, c('Body_Length', 'Speed'))
data <- data |> dplyr::select(!all_of(remove_features))

#
require(ssMRCD)
require(robustbase)
N_groups <- data$Timepoint |> as.factor() |> as.numeric()
N <- max(N_groups)
W <- time_weights(max(N_groups), c(8:1))
tmp <- ssMRCD(X = data |> dplyr::select(all_of(features)) |> as.matrix(), groups = N_groups, weights = W, tuning = list(method = "residuals", plot = TRUE), alpha = 0.75)

#PCA and sPLS-DA
tmp <- plot_sparse_dimRed(data = data, features = features)
tmp$p1
ggsave("Results/finalizedDataset/rett_pca.pdf", width = 23, height = 3.5)
tmp$p2
ggsave("Results/finalizedDataset/rett_lda.pdf", width = 23, height = 3.5)
tmp$p3
ggsave("Results/finalizedDataset/rett_pca_loadings.pdf", width = 22.3, height = 5.1)
tmp$p4
ggsave("Results/finalizedDataset/rett_lda_loadings.pdf", width = 15, height = 4.6)
tmp$p5
ggsave("Results/finalizedDataset/rett_lda_all.pdf", width = 6.1, height = 4.8)
tmp$ht_cluster
dev.print(pdf, "Results/finalizedDataset/feature_colors.pdf", width = 15, height = 0.31)
tmp$p6
dev.print(pdf, "Results/finalizedDataset/feature_legend.pdf", width = 4.79, height = 0.92)

#Modeling the Bird Score by boosting different base-learners: Implementing LOOCV (leave one animal out cross-validation)
require(mboost)
data <- data.frame(data) 
#data$Sum_Bird <- factor(data$Sum_Bird, ordered = TRUE)
mod <- mboost((paste(paste("Sum_Bird ~ brandom(mID) + ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), data = data, family = Laplace(), baselearner = 'bols', control = boost_control(mstop = 5000)) #ols base learner #if Sum_Bird is ordered, use PropOdds() family, otherwise use Gaussian(link = 'identity') or Laplace(), use Binomial() for Genotype

data <- data |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())
mod <- mboost((paste(paste("TxN ~ brandom(mID) + ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), data = data, family = Binomial(), baselearner = 'bols', control = boost_control(mstop = 5000))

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
ggsave("Results/finalizedDataset/Bird_score_coef2.pdf", width = 6.2, height = 4.5)

col_fun2 <- colorRamp2(c(1,2,3,4), c("#7570B3", '#ffcb69', "#D95F02", "#1B9E77"), transparency = 0)
my_features <- data.frame(Type = ifelse(features %in% gait, 1, ifelse(features %in% engineered, 2, ifelse(features %in% jabs, 3, 4))), Feature = features)
my_features <- my_features |> filter(Feature %in% df_coef$Feature) |> dplyr::select(!Feature)
colnames(my_features) <- ""
ht_cluster <- Heatmap(t(as.matrix(my_features)),cluster_rows = FALSE, cluster_columns = FALSE,col = col_fun2, show_heatmap_legend = FALSE,column_names_gp = gpar(fontsize = 10),row_names_gp = gpar(fontsize = 10),row_names_side = "left")
dev.print(pdf, "Results/finalizedDataset/composite_score_colors.pdf", width = 6.2, height = 0.31)

dftmp <- data.frame(score = X %*% df_coef$Coefficient) |> bind_cols(data |> dplyr::select(mID, Tx, Timepoint, Sum_Bird))
ggplot(dftmp, aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Tx") + labs(x = "Composite Score", y = "Density") + theme_classic(base_size = 14) + guides(color=guide_legend(title="Tx")) + expand_limits(y = 0)
ggsave("Results/finalizedDataset/composite_score_density.pdf")


p1 <- dftmp |> filter(Tx == "WT") |> ggplot(aes(x = Timepoint, y = score)) + geom_point(color = "#DF8F44FF") + geom_line(color = "#DF8F44FF") + theme_minimal(base_size = 12) + labs(x = "Timepoint (week)", y = "Composite Score") + scale_x_discrete(limits = unique(dftmp$Timepoint)) + facet_wrap(~mID) + ggtitle("WT")
p2 <- dftmp |> filter(Tx == "Hemi") |> ggplot(aes(x = Timepoint, y = score)) + geom_point(color = "#374E55FF") + geom_line(color = "#374E55FF") + theme_minimal(base_size = 12) + labs(x = "Timepoint (week)", y = NULL) + scale_x_discrete(limits = unique(dftmp$Timepoint)) + facet_wrap(~mID) + ggtitle("Hemi")

p2 + theme(legend.position = 'none') | p1
ggsave("Results/finalizedDataset/composite_score_timepoint.pdf")

dftmp2 <- dftmp |> group_by(Tx, Timepoint) |> summarize(across(c(score, Sum_Bird), list(mean = mean, sd = sd)), .groups = 'drop') 
p1 <- dftmp2 |> ggplot(aes(x = Timepoint, y = score_mean, color = Tx)) + geom_point(size = 1.5) + geom_line() + geom_errorbar(aes(ymin = score_mean - score_sd, ymax = score_mean + score_sd), width = 0.2) + theme_minimal(base_size = 18) + labs(x = "Timepoint (week)", y = "Composite Score") + ggsci::scale_color_jama(name = 'Tx') + scale_x_discrete(limits = unique(dftmp2$Timepoint)) 
#+ scale_y_continuous(breaks = seq(0,7))
p2 <- dftmp2 |> ggplot(aes(x = Timepoint, y = Sum_Bird_mean, color = Tx)) + geom_point(size = 1.5) + geom_line() + geom_errorbar(aes(ymin = Sum_Bird_mean - Sum_Bird_sd, ymax = Sum_Bird_mean + Sum_Bird_sd), width = 0.2) + theme_minimal(base_size = 18) + labs(x = "Timepoint (week)", y = "Bird Score") + ggsci::scale_color_jama(name = 'Tx') + scale_x_discrete(limits = unique(dftmp2$Timepoint)) + scale_y_discrete(limits = seq(1,6))

p2 + theme(legend.position = 'none') | p1
ggsave("Results/finalizedDataset/composite_score_bird_score_timepoint_TxN.pdf", width = 10.2, height = 4.6)


#Testing the Age at which the scores are sinificantly different
#dftmp2 <- dftmp2 |> mutate(Timepoint = factor(Timepoint, levels = unique(dftmp2$Timepoint)), Tx = factor(Tx, levels = c("WT", "Hemi")))
#mod <- lm(score_mean ~ Tx + Timepoint, data = dftmp2)
dftmp <- dftmp |> mutate(Timepoint = factor(Timepoint, levels = unique(dftmp$Timepoint)), Tx = factor(Tx, levels = c("WT", "Hemi")))
mod <- lmer(score ~ Tx * Timepoint + (1|mID), data = dftmp)

emm <- emmeans(mod, ~ Tx | Timepoint)
pairs(emm, adjust = "fdr")
comparisons(mod, variables = "Tx", by = "Timepoint")

sapply(3:10, function(x) t.test(dftmp[dftmp$Timepoint == x & dftmp$Tx == 'Hemi', 'score'], dftmp[dftmp$Timepoint == x & dftmp$Tx == 'WT', 'score'])$p.value) |> p.adjust(method = 'fdr')

mod <- lmer(Sum_Bird ~ Tx * Timepoint + (1|mID), data = dftmp)


emm <- emmeans(mod, ~ Tx | Timepoint)
pairs(emm, adjust = "fdr")
comparisons(mod, variables = "Tx", by = "Timepoint")

sapply(3:10, function(x) t.test(dftmp[dftmp$Timepoint == x & dftmp$Tx == 'Hemi', 'Sum_Bird'], dftmp[dftmp$Timepoint == x & dftmp$Tx == 'WT', 'Sum_Bird'])$p.value) |> p.adjust(method = 'fdr')



cv10f <- cv(model.weights(mod), type = "kfold") #type = "bootstrap"
tmp <- cvrisk(mod, folds = cv10f, papply = lapply)

mstop <- mstop(tmp)
mIDs <- unique(data$mID)

ff <- function(x){
    cat("Processing LOOCV for animal:", x, "\n")
    datat <- data |> filter(!mID == mIDs[x]) 
    datat$mID <- droplevels(datat$mID)
    mod <- gamboost((paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), data = datat, family = Laplace(), baselearner = 'bols', control = boost_control(mstop = mstop)) #ols base learner #if Sum_Bird is ordered, use PropOdds() family, otherwise use Gaussian(link = 'identity') or Laplace()
    yhat <- predict(mod, data |> filter(mID == mIDs[x]), type = 'response') #type = 'class'
    return(list(mod = mod, yhat = yhat))
}

require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(1:length(mIDs), ff, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))
dfres <- data.frame(pred = lapply(res_list, function(x) x[['yhat']]) |> unlist())
dfres <- dfres |> bind_cols(data |> dplyr::select(mID, Tx, Timepoint, Sum_Bird))

#Continuous Bird Score
ev <- evaluate(data = dfres, target_col = "Sum_Bird", prediction_cols = "pred", type = "gaussian", id_method = "mean")

ev$Predictions |> bind_cols(data |> dplyr::select(mID, Tx, Timepoint)) |> ggplot(aes(x = Target, y = Prediction, color = Tx)) + geom_point() + geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") + theme_minimal(base_size = 16) + labs(x = "Observed Bird Score", y = "Predicted Bird Score") + ggsci::scale_color_jama(name = 'Tx')

dfres |> group_by(Timepoint, Tx) |> evaluate(target_col = "Sum_Bird", prediction_cols = "pred", type = "gaussian", id_method = "mean") |> dplyr::select(Timepoint, Tx, MAE, RMSE) |> tidyr::pivot_longer(cols = c("MAE", "RMSE"), names_to = "Metric", values_to = "Value") |> ggplot(aes(y = Value, x = Metric, fill = Tx)) + geom_bar(stat = 'identity', position = 'dodge') + theme_minimal(base_size = 12) + labs(x = "Metric", y = "Value") + ggsci::scale_fill_jama(name = 'Tx')

ev <- dfres |> group_by(Timepoint, Tx) |> evaluate(target_col = "Sum_Bird", prediction_cols = "pred", type = "gaussian", id_method = "mean") 

ev |> ggplot(aes(y = MAE, x = Timepoint, color = Tx)) + geom_point() + geom_line() + theme_minimal(base_size = 14) + labs(x = "Timepoint", y = "MAE") + ggsci::scale_color_jama(name = 'Tx') + scale_x_discrete(limits = unique(ev$Timepoint))


dfres |> mutate(Diff = pred - Sum_Bird) |> group_by(Tx) |> summarise(MAE = mean(abs(Diff)), RMSE = sqrt(mean(Diff^2)), R2 = cor(pred, Sum_Bird)^2)

dfres |> ggplot(aes(x = pred, y = Sum_Bird)) + geom_point() + geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") + theme_classic(base_size = 16) + labs(x = "Predicted Bird Score", y = "Observed Bird Score") + facet_wrap(~Tx)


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




