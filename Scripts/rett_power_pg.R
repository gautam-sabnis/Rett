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
data <- data |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())

#
datav <- data |> dplyr::select(all_of(c(meta, features))) |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())
datab <- data |> dplyr::select(all_of(c(meta, bird))) |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())

#Power study for each week separately 
Nseq <- seq(8, 44, by = 4)
nboot <- 10

ev <- lapply(1:length(Nseq), function(x) matrix(nrow = nboot, ncol = 15))
eb <- lapply(1:length(Nseq), function(x) matrix(nrow = nboot, ncol = 15))



#ff <- function(week){

#    datavTP <- datav |> filter(Timepoint == week)
#    databTP <- datab |> filter(Timepoint == week)

#}
week <- 3
datavTP <- datav |> filter(Timepoint == week)
databTP <- datab |> filter(Timepoint == week)

for (n in 1:length(Nseq)){
    cat("Processing N:", Nseq[n], "\n")

    mID0 <- data |> filter(TxN == 0) |> dplyr::select(mID) |> unique() |> pull(mID)
    mID1 <- data |> filter(TxN == 1) |> dplyr::select(mID) |> unique() |> pull(mID)

    for (b in 1:nboot){
        cat("Processing bootstrap iteration:", b, "\n")

        #Video features
        mIDsamples <- c(sample(mID0, Nseq[n]/2, replace = FALSE), sample(mID1, Nseq[n]/2, replace = FALSE))
        data2v <- datavTP |> filter(mID %in% mIDsamples)
        mIDsub <- unique(data2v$mID)

        na_features <- which(apply(data2v, 2, function(x) sum(is.na(x))) > 0) |> names()
        zero_var_features <- which(apply(data2v[, features], 2, function(x) sd(x)) < 1e-16) |> names()
        remove_features <- c(na_features, zero_var_features)
        features_filtered <- setdiff(features, remove_features)

        X <- data2v |> dplyr::select(all_of(features_filtered)) |> as.matrix()
        X <- scale(X, center = TRUE, scale = TRUE) #standardize features
        pca_res <- prcomp(X, center = TRUE, scale. = TRUE)
        npcs <- which(cumsum(pca_res$sdev^2/sum(pca_res$sdev^2)) > 0.95)[1]
        Xpc <- pca_res$x[, 1:npcs]
        data2v <- data.frame(cbind(data2v |> dplyr::select(mID, Tx), Xpc)) #keep mID and Tx columns
        features3 <- colnames(data2v)[-c(1,2)] #update features2 to match the PCA features
        mIDs <- unique(data2v$mID)
        data2v <- data.frame(data2v) |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())

        tmp <- numeric(length(mIDs))
        for (x in 1:length(mIDs)) {
            #cat("Processing mouse ID:", mIDs[x], "\n")
            datat <- data2v |> filter(!mID == mIDs[x]) 
            datat$mID <- droplevels(datat$mID)
            mod <- cv.glmnet(x = as.matrix(datat |> dplyr::select(all_of(features3))), y = datat$TxN, family = "binomial") 
            tmp[x] <- predict(mod, newx = data2v |> filter(mID == mIDs[x]) |> dplyr::select(all_of(features3)) |> as.matrix(), type = 'class', s = "lambda.1se")[1,] |> as.numeric()
            tmp[x] <- ifelse(tmp[x] == 1, "Hemi", "WT")
            }
        dfres <- data.frame(pred = tmp)
        dfres <- dfres |> bind_cols(data2v |> dplyr::select(mID, Tx, TxN))
        tab <- dfres |> dplyr::select(pred, Tx) |> table() |> as_tibble()

        ev[[n]][b,] <- evaluate(data = dfres |> mutate_at(c('Tx', 'pred'), as.character), target_col = "Tx", prediction_cols = "pred", type = "binomial", id_method = "mean")[1:15] |> unlist()


        #Bird features
        data2b <- databTP |> filter(mID %in% mIDsamples)
        mIDsub <- unique(data2b$mID)

        na_features <- which(apply(data2b, 2, function(x) sum(is.na(x))) > 0) |> names()
        zero_var_features <- which(apply(data2b[, bird], 2, function(x) sd(x)) < 1e-16) |> names()
        remove_features <- c(na_features, zero_var_features)
        features_filtered <- setdiff(bird, remove_features)

        X <- data2b |> dplyr::select(all_of(features_filtered)) |> as.matrix()
        X <- scale(X, center = TRUE, scale = TRUE) #standardize features
        pca_res <- prcomp(X, center = TRUE, scale. = TRUE)
        npcs <- which(cumsum(pca_res$sdev^2/sum(pca_res$sdev^2)) > 0.95)[1]
        Xpc <- pca_res$x[, 1:npcs]
        data2b <- data.frame(cbind(data2b |> dplyr::select(mID, Tx), Xpc)) #keep mID and Tx columns
        features3 <- colnames(data2b)[-c(1,2)] #update features2 to match the PCA features
        mIDs <- unique(data2b$mID)
        data2b <- data.frame(data2b) |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())

        tmp <- numeric(length(mIDs))
        for (x in 1:length(mIDs)) {
            #cat("Processing mouse ID:", mIDs[x], "\n")
            datat <- data2b |> filter(!mID == mIDs[x]) 
            datat$mID <- droplevels(datat$mID)
            mod <- cv.glmnet(x = as.matrix(datat |> dplyr::select(all_of(features3))), y = datat$TxN, family = "binomial") 
            tmp[x] <- predict(mod, newx = data2b |> filter(mID == mIDs[x]) |> dplyr::select(all_of(features3)) |> as.matrix(), type = 'class', s = "lambda.1se")[1,] |> as.numeric()
            tmp[x] <- ifelse(tmp[x] == 1, "Hemi", "WT")
            }
        dfres <- data.frame(pred = tmp)
        dfres <- dfres |> bind_cols(data2b |> dplyr::select(mID, Tx, TxN))
        tab <- dfres |> dplyr::select(pred, Tx) |> table() |> as_tibble()

        eb[[n]][b,] <- evaluate(data = dfres |> mutate_at(c('Tx', 'pred'), as.character), target_col = "Tx", prediction_cols = "pred", type = "binomial", id_method = "mean")[1:15] |> unlist()


    }
}


evmean <- sapply(ev, function(mat) apply(mat, 2, mean, na.rm = TRUE))
evse <- sapply(ev, function(mat) apply(mat, 2, function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))))
ebmean <- sapply(eb, function(mat) apply(mat, 2, mean, na.rm = TRUE))
ebse <- sapply(eb, function(mat) apply(mat, 2, function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))))

dfresults <- data.frame(N = Nseq, vmean = evmean[2,], vse = evse[2,], bmean = ebmean[2,], bse = ebse[2,])


require(future)
plan(multisession, workers = availableWorkers() |> length())
res_list <- furrr::future_map(list(datavTP, features, 1:2, 1), boot_function, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))

results <- future_lapply(1:10, function(b) {
  boot_function(data = data, features = features, b = b, n = 1)
}, future.seed = TRUE)

results <- future_mapply(FUN = boot_function, b = 1:5, n = 1:2, MoreArgs = list(data = datavTP, features = features), future.seed = TRUE)

param_grid <- expand.grid(n = Nseq, b = 1:10)
results <- furrr::future_map(seq(nrow(param_grid)), function(x) {boot_function(data = datavTP, features = features, b = param_grid$b[x], n = param_grid$n[x])}, .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))


dfres <- sapply(results, function(l) sapply(l, function(x) c(mean(x[,2])))) |> as_tibble() |> mutate(N = Nseq)

dfres2 <- pivot_longer(dfres, cols = -N, names_to = "features_week", values_to = "mean") |> mutate(week = stringr::str_extract(features_week, "\\d+"), features = stringr::str_remove(features_week, "_\\d+w")) 

dfres2 |> filter(N == 44) |> ggplot(aes(x = week, y = mean, color = features, group = features)) + geom_line(lwd = 1) + geom_point(size = 2) + labs(x = "Week", y = "Mean Accuracy") + theme_minimal(base_size = 14) + scale_color_brewer(palette = "Set1") + theme(legend.position = "top", legend.title = element_blank())




#Power study for aggregated data (aggregated over weeks)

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
data2 <- data.frame(data2) |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())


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



###### A different way for the R24 grant ######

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
remove_features <- setdiff(remove_features, bird)
features <- setdiff(features, remove_features)
data <- data |> dplyr::select(!all_of(remove_features))


#Modeling the Bird Score by boosting different base-learners: Implementing LOOCV (leave one animal out cross-validation)
require(mboost)
data <- data.frame(data) 
dataTP <- data |> filter(Timepoint == 3) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
mod <- mboost((paste(paste("TxN ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), data = dataTP, family = Binomial(), baselearner = 'bols', control = boost_control(mstop = 5000)) #ols base learner #if Sum_Bird is ordered, use PropOdds() family, otherwise use Gaussian(link = 'identity') or Laplace()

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
#ggsave("Results/finalizedDataset/Bird_score_coef2.pdf", width = 6.2, height = 4.5)

X <- dataTP |> dplyr::select(all_of(features)) |> as.matrix()
dftmp <- data.frame(score = X %*% df_coef$Coefficient) |> bind_cols(data |> dplyr::select(mID, Tx, Timepoint, Sum_Bird))
ggplot(dftmp, aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Tx") + labs(x = "Composite Score", y = "Density") + theme_classic(base_size = 14) + guides(color=guide_legend(title="Tx")) + expand_limits(y = 0)
#ggsave("Results/finalizedDataset/composite_score_density.pdf")

require(glmnet)
data <- data.frame(data) 
dataTP <- data |> filter(Timepoint == 3) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
mod <- cv.glmnet(x = as.matrix(dataTP |> dplyr::select(all_of(features))), y = dataTP$TxN, family = "binomial") 
coef <- coef(mod, s = "lambda.min")[-1, 's0'] 
dftmp_coef <- data.frame(Feature = names(coef), Coefficient = coef |> as.numeric()) 
df_coef <- data.frame(Feature = features)
df_coef <- df_coef |> left_join(dftmp_coef, by = 'Feature')
df_coef2 <- df_coef |> filter(abs(Coefficient) > 0.05) 
df_coef2$Feature <- factor(df_coef2$Feature, levels = df_coef2$Feature)
df_coef2 <- df_coef2 |> mutate(Coefficient = round(Coefficient, 2))

ggplot(df_coef2, aes(x = Feature, y = Coefficient)) + geom_bar(stat = "identity") + theme_classic(base_size = 12) + labs(x = "Feature", y = latex2exp::TeX("Coefficient, $\\theta$")) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + ggbreak::scale_y_break(c(-7, -93), scales = 1) + ggbreak::scale_y_break(c(7, 11), scales = 1)

X <- dataTP |> dplyr::select(all_of(features)) |> as.matrix()
dftmp <- data.frame(score = X %*% df_coef$Coefficient) |> bind_cols(dataTP |> dplyr::select(mID, Tx, Timepoint, Sum_Bird))
ggplot(dftmp, aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Tx") + labs(x = "Composite Score", y = "Density") + theme_classic(base_size = 14) + guides(color=guide_legend(title="Tx")) + expand_limits(y = 0)

#Bird
require(glmnet)
data <- data.frame(data) 
dataTP <- data |> filter(Timepoint == 3) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
mod <- cv.glmnet(x = as.matrix(dataTP |> dplyr::select(all_of(bird))), y = dataTP$TxN, family = "binomial") 
coef <- coef(mod, s = "lambda.min")[-1, 's0'] 
dftmp_coef <- data.frame(Feature = names(coef), Coefficient = coef |> as.numeric()) 
df_coef <- data.frame(Feature = bird)
df_coef <- df_coef |> left_join(dftmp_coef, by = 'Feature')
df_coef2 <- df_coef |> filter(abs(Coefficient) > 0.05) 
df_coef2$Feature <- factor(df_coef2$Feature, levels = df_coef2$Feature)
df_coef2 <- df_coef2 |> mutate(Coefficient = round(Coefficient, 2))

ggplot(df_coef2, aes(x = Feature, y = Coefficient)) + geom_bar(stat = "identity") + theme_classic(base_size = 12) + labs(x = "Feature", y = latex2exp::TeX("Coefficient, $\\theta$")) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + ggbreak::scale_y_break(c(-7, -93), scales = 1) + ggbreak::scale_y_break(c(7, 11), scales = 1)

X <- dataTP |> dplyr::select(all_of(bird)) |> as.matrix()
dftmp <- data.frame(score = X %*% df_coef$Coefficient) |> bind_cols(dataTP |> dplyr::select(mID, Tx, Timepoint, Sum_Bird))
ggplot(dftmp, aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Tx") + labs(x = "Composite Score", y = "Density") + theme_classic(base_size = 14) + guides(color=guide_legend(title="Tx")) + expand_limits(y = 0)



data <- data.frame(data)
wks <- unique(data$Timepoint)

#Results

#Plots
pv <- list()
pb <- list()
#Overlap
ovv <- numeric()
ovb <-numeric()
#Coefficients
vcoef <- list()
bcoef <- list()
#CVerror
vcverr <- numeric()
bcverr <- numeric()


for (x in seq(1, length(wks)-1)) {

    cat("Processing week:", wks[x], "\n")

    #Video features
    dataTP <- data |> filter(Timepoint == wks[x]) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
    dataTP <- dataTP |> mutate(across(all_of(features), ~scale(.x, center = TRUE, scale = TRUE)))
    mod <- cv.glmnet(x = as.matrix(dataTP |> dplyr::select(all_of(features)) |> select_if(function(x) {!all(is.na(x))})), y = dataTP$TxN, family = "binomial", type.measure = "class", relax = TRUE, nfolds = nrow(dataTP)) 
    coef <- coef(mod, s = "lambda.min")[-1, 's0'] 
    dftmp_coef <- data.frame(Feature = names(coef), Coefficient = coef |> as.numeric()) 
    df_coef <- data.frame(Feature = features)
    df_coef <- df_coef |> left_join(dftmp_coef, by = 'Feature')
    vcoef[[x]] <- df_coef |> filter(Coefficient != 0)
    vcverr[x] <- mod$cvm[which(mod$lambda == mod$lambda.min)] |> as.numeric()

    X <- dataTP |> dplyr::select(all_of(features)) |> as.matrix()
    dftmp <- data.frame(score = X %*% df_coef$Coefficient) |> bind_cols(dataTP |> dplyr::select(mID, Tx, Timepoint, Sum_Bird))
    pv[[x]] <- ggplot(dftmp, aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Tx") + labs(x = "Composite Score", y = "Density") + theme_classic(base_size = 14) + guides(color=guide_legend(title="Tx")) + expand_limits(y = 0)
    
    tmp <- list(dftmp |> filter(Tx == 'WT') |> pull(score), dftmp |> filter(Tx == 'Hemi') |> pull(score))
    ovv[x] <- boot.overlap(tmp, type = "1", B = 10)$OVboot_stats$estOV


    #Bird features
    dataTP <- data |> filter(Timepoint == wks[x]) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
    dataTP <- dataTP |> mutate(across(all_of(bird), ~scale(.x, center = TRUE, scale = TRUE)))
    mod <- cv.glmnet(x = as.matrix(dataTP |> dplyr::select(all_of(bird)) |> select_if(function(x) {!all(is.na(x))})), y = dataTP$TxN, family = "binomial", relax = TRUE, nfolds = nrow(dataTP), type.measure = "class") 
    tmp_features <- colnames(dataTP |> dplyr::select(all_of(bird)) |> select_if(function(x) {!all(is.na(x))}))
    coef <- coef(mod, s = "lambda.min")[-1, 's0'] 
    dftmp_coef <- data.frame(Feature = names(coef), Coefficient = coef |> as.numeric()) 
    df_coef <- data.frame(Feature = tmp_features)
    df_coef <- df_coef |> left_join(dftmp_coef, by = 'Feature')
    bcoef[[x]] <- df_coef |> filter(Coefficient != 0)
    bcverr[x] <- mod$cvm[which(mod$lambda == mod$lambda.min)] |> as.numeric()

    X <- dataTP |> dplyr::select(all_of(bird)) |> select_if(function(x) {!all(is.na(x))}) |> as.matrix()
    dftmp <- data.frame(score = X %*% df_coef$Coefficient) |> bind_cols(dataTP |> dplyr::select(mID, Tx, Timepoint, Sum_Bird))
    pb[[x]] <- ggplot(dftmp, aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Tx") + labs(x = "Composite Score", y = "Density") + theme_classic(base_size = 14) + guides(color=guide_legend(title="Tx")) + expand_limits(y = 0)

    tmp <- list(dftmp |> filter(Tx == 'WT') |> pull(score), dftmp |> filter(Tx == 'Hemi') |> pull(score))
    ovb[x] <- boot.overlap(tmp, type = "1", B = 10)$OVboot_stats$estOV

}

pv[[1]] + theme(legend.position = 'none') | pv[[2]] + theme(legend.position = 'none') | pv[[3]] + theme(legend.position = 'none') | pv[[4]] + theme(legend.position = 'none') | pv[[5]] + theme(legend.position = 'none')| pv[[6]] + theme(legend.position = 'none') | pv[[7]] 

pb[[1]] + theme(legend.position = 'none') | pb[[2]] + theme(legend.position = 'none') | pb[[3]] + theme(legend.position = 'none') | pb[[4]] + theme(legend.position = 'none') | pb[[5]] + theme(legend.position = 'none')| pb[[6]] + theme(legend.position = 'none') | pb[[7]]



#power analysis 

library(glmnet)

# Function to simulate data and compute misclassification error for logistic regression with glmnet
simulate_misclass_error <- function(n, p, beta, seed=NULL, cutoff=0.5) {
  if (!is.null(seed)) set.seed(seed)

  # Simulate covariates (features)
  X <- matrix(rnorm(n * p), n, p)

  # Linear predictor
  lin_pred <- X %*% beta

  # Generate binary outcome from logistic model
  prob <- 1 / (1 + exp(-lin_pred))
  y <- rbinom(n, 1, prob)

  # Fit logistic regression using glmnet (LASSO logistic regression)
  fit <- cv.glmnet(X, y, family="binomial", alpha=1)
  pred_prob <- predict(fit, X, s="lambda.min", type="response")

  # Convert predicted probabilities to class predictions using cutoff
  pred_class <- ifelse(pred_prob > cutoff, 1, 0)

  # Compute misclassification error (proportion misclassified)
  misclass_error <- mean(pred_class != y)
  return(misclass_error)
}

# Power analysis function for difference in misclassification error between two feature sets
power_analysis_misclass_diff <- function(n, p1, p2, beta1, beta2, n_sims=500, alpha=0.05, seed=NULL, cutoff=0.5) {
  if (!is.null(seed)) set.seed(seed)

  error_diffs <- numeric(n_sims)

  for (i in 1:n_sims) {
    # Simulate misclassification error for feature set 1
    err1 <- simulate_misclass_error(n, p1, beta1, cutoff=cutoff)

    # Simulate misclassification error for feature set 2
    err2 <- simulate_misclass_error(n, p2, beta2, cutoff=cutoff)

    # Store difference in misclassification error
    error_diffs[i] <- err1 - err2
  }

  # Calculate power as proportion of simulations where difference is significant
  # Approximating test: test if difference is greater than zero (model 2 better)
  power <- mean(error_diffs > qnorm(1 - alpha) * sd(error_diffs) / sqrt(n_sims))
  return(power)
}

# Example usage
n <- 200      # sample size
p1 <- 5       # number of features in feature set 1
p2 <- 8       # number of features in feature set 2

# Coefficients for features - assume some non-zero effects
beta1 <- c(0.5, 0.3, 0, 0, 0)
beta2 <- c(0.5, 0.3, 0.2, 0.2, 0, 0, 0, 0)

power <- power_analysis_misclass_diff(n, p1, p2, beta1, beta2, n_sims=100, alpha=0.05, seed=123, cutoff=0.5)
print(paste("Estimated power for detecting difference in misclassification error:", power))


#####

wk <- 6
dataTP <- data |> filter(Timepoint == wk) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())

# Adjustable parameters for simulation
n <- nrow(dataTP)      # number of individuals
pv <- length(features) # number of features in main set
pb <- length(bird)   # number of features in additional set
nsim <- 20  # number of simulation repetitions
cutoff <- 0.5 # threshold for class prediction
alpha_power <- 0.05 # significance level

# Set true beta vectors (sparse main, dense add)
thetav <- rep(0, pv)
dataTP <- data |> filter(Timepoint == wk) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
dataTP <- dataTP |> mutate(across(all_of(features), ~scale(.x, center = TRUE, scale = TRUE)))
mod <- cv.glmnet(x = as.matrix(dataTP |> dplyr::select(all_of(features)) |> select_if(function(x) {!all(is.na(x))})), y = dataTP$TxN, family = "binomial", type.measure = "class", relax = TRUE, nfolds = nrow(dataTP))
thetav <- as.numeric(coef(mod, s = "lambda.min"))[-1]

thetab <- rep(0, pb)
dataTP <- data |> filter(Timepoint == wk) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
#dataTP <- dataTP |> mutate(across(all_of(bird), ~scale(.x, center = TRUE, scale = TRUE)))
mod <- cv.glmnet(x = as.matrix(dataTP |> dplyr::select(all_of(bird)) |> select_if(function(x) {!all(is.na(x))})), y = dataTP$TxN, family = "binomial", relax = TRUE, nfolds = nrow(dataTP), type.measure = "class")
thetab <- coef(mod, s = "lambda.min")[-1, 's0'] |> as.numeric()
if (length(thetab) < pb) {
  thetab <- c(thetab, rep(0, pb - length(thetab)))
}


Sigmav <- cov((dataTP |> dplyr::select(all_of(features)) |> select_if(function(x) {!all(is.na(x))})))
Sigmab <- cov((dataTP |> dplyr::select(all_of(bird)) |> select_if(function(x) {!all(is.na(x))})))


# Store error rates
misclassv <- numeric(nsim)
misclassb <- numeric(nsim)
count <- 0

set.seed(42)
for (sim in 1:nsim) {
  cat(sprintf("Simulation %d/%d\n", sim, nsim))

  # Simulate covariates
  Xv <- mvrnorm(n, mu = rep(0, pv), Sigma = Sigmav)
  Xb <- mvrnorm(n, mu = rep(0, pb), Sigma = Sigmab)

  # Linear predictors and outcome
  #lin_pred_main <- Xv %*% thetav
  #lin_pred_add <- Xb %*% thetab
  # Mix effects (optional): y depends on either, or both
  prob <- 1 / (1 + exp(-Xv%*%thetav)) # pure main set
  #y <- rbinom(n, 1, prob)
  y <- rep(0, n)
  ranked <- order(prob)
  y[ranked[(n/2 + 1):n]] <- 1  # Top half = group 1, bottom half = group 0
  
  # Model 1: Main features
  fitv <- cv.glmnet(Xv, y, relax = TRUE, nfolds = nrow(dataTP), type.measure = "class")
  misclassv[sim] <- fitv$cvm[which(fitv$lambda == fitv$lambda.min)] |> as.numeric()

  # Model 2: Additional features
  fitb <- cv.glmnet(Xb, y, relax = TRUE, nfolds = nrow(dataTP), type.measure = "class")
  misclassb[sim] <- fitb$cvm[which(fitb$lambda == fitb$lambda.min)] |> as.numeric()

  if (misclassv[sim] < misclassb[sim]) {
    count <- count + 1
  }

}

# Compare error distributions and calculate empirical power
meanv<- mean(misclassv)
meanb <- mean(misclassb)
diffs <- misclassv - misclassb
# Power: proportion of times main set error is less than add set error
power_v_less_b <- mean(diffs < 0)

cat(sprintf("Mean misclassification error (video features): %.3f\n", meanv))
cat(sprintf("Mean misclassification error (bird features): %.3f\n", meanb))
cat(sprintf("Empirical power: Probability video features have lower error than bird features = %.3f\n", power_v_less_b))

# Visualization (optional)
boxplot(misclass_main, misclass_add, names = c("Main features (240)", "Additional features (5)"),
        main = "Distribution of misclassification errors", ylab = "Error rate")




########09/16/2025



simulate_data <- function(wk, fset, n){

  p <- length(fset)
  dataTP <- data |> dplyr::filter(Timepoint == wk) |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
  #dataTP <- dataTP |> mutate(across(all_of(fset), ~scale(.x, center = TRUE, scale = TRUE)))
  mod <- cv.glmnet(x = as.matrix(dataTP |> dplyr::select(all_of(fset)) |> dplyr::select_if(function(x) {!all(is.na(x))})), y = dataTP$TxN, family = "binomial", type.measure = "class", relax = TRUE, nfolds = nrow(dataTP))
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

ff2 <- function(X, y){
    err <- fit_predict_err(X, y)
    return(err)
}


#power analysis via simulation
N <- seq(10, 50, by = 10)
effect_size <- seq(0.1, 0.15, by = 0.05)
nsim <- 50

results <- data.frame()

for (n in N) {
    cat("Processing sample size:", n, "\n")
    #datatmp <- simulate_data(wk = 3, fset = c(features, bird), n = n)
  #for (scale in effect_size) {
  #  cat("Processing effect size scale:", scale, "\n")

    #vres_list <- furrr::future_map(1:nsim, ~ ff2(X = datatmp$X[, features], y = datatmp$y), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))
    #bres_list <- furrr::future_map(1:nsim, ~ ff2(X = datatmp$X[, bird], y = datatmp$y), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))
    scale <- 1

    vres_list <- furrr::future_map(1:nsim, ~ ff(wk = 3, fset = features, n = n), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))
    bres_list <- furrr::future_map(1:nsim, ~ ff(wk = 3, fset = bird, n = n), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))

    tmpv <- vres_list |> unlist() < scale
    tmpb <- bres_list |> unlist() < scale

    powerv <- sum(tmpv) / nsim
    powerb <- sum(tmpb) / nsim

    results <- rbind(results, data.frame(SampleSize = n, EffectSize = scale, FeatureSet = "video", Power = powerv))
    results <- rbind(results, data.frame(SampleSize = n, EffectSize = scale, FeatureSet = "bird", Power = powerb))
    #}
}

print(results)


ggplot(results, aes(x = SampleSize, y = Power, color = FeatureSet)) + geom_line() + geom_point() + labs(y = "Power", x = "Sample Size") + facet_wrap(~EffectSize) + theme_minimal(base_size = 14) + ggsci::scale_color_jama()


    #countv <- 0
    #countb <- 0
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

        #powerv <- countv / nsim
    #powerb <- countb / nsim



        #vres_list <- furrr::future_map(1:nsim, ~ ff(wk = 3, fset = features, n = n), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))
    #bres_list <- furrr::future_map(1:nsim, ~ ff(wk = 3, fset = bird, n = n), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE))



########

data2 <- data |> group_by(mID) |> summarize(across(c(all_of(c(features, bird)), Sum_Bird), list(mean = mean)), .groups = 'drop')
dfTx <- data |> group_by(mID) |> dplyr::select(mID, Tx) |> distinct()
data2 <- data2 |> left_join(dfTx, by = 'mID') |> mutate(TxN = ifelse(Tx == "WT", 0, 1) |> as.factor())
#features2 <- data2 |> dplyr::select(-mID, -Tx) |> colnames() |> setdiff(c('Sum_Bird_mean', 'Sum_Bird_sd', 'Sum_Bird_slope')) #remove Sum_Bird features
#features2 <- setdiff(features2, features2[grepl('Body_Length', features2)])

features_mean <- paste0(features, "_mean")
bird_mean <- paste0(bird, "_mean")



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

ev <- list()
eb <- list()

nsim <- 100


#wk >= 7
#Nseq <- seq(8, 40, by = 4)

#wk >= 9
#Nseq <- seq(8, 20, by = 4)
for (n in 1:length(Nseq)){
    cat("Processing N:", Nseq[n], "\n")

    ev[[n]] <- furrr::future_map(1:nsim, ~ ff(wk = 4, fset = features, N = Nseq[n]), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE)) |> unlist()
    eb[[n]] <- furrr::future_map(1:nsim, ~ ff(wk = 4, fset = bird, N = Nseq[n]), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE)) |> unlist()

}

dfres <- data.frame(N = Nseq, vmean = sapply(ev, mean) |> unlist(), vse = sapply(ev, function(x) sd(x) / sqrt(length(x))) |> unlist(), bmean = sapply(eb, mean) |> unlist(), bse = sapply(eb, function(x) sd(x) / sqrt(length(x))) |> unlist())
dfres_long <- dfres |> pivot_longer(cols = -N, names_to = c("FeatureSet", "Stat"), names_sep = 1, values_to = "Value") |> pivot_wider(names_from = Stat, values_from = Value)
dfres_long$FeatureSet <- factor(dfres_long$FeatureSet, levels = c("v", "b"), labels = c("Video", "Bird"))

p2 <- dfres_long |> ggplot(aes(x = N, y = mean, color = FeatureSet)) + geom_line() + geom_point() + geom_ribbon(aes(ymin = mean - se, ymax = mean + se, fill = FeatureSet), alpha = 0.2, color = NA) + labs(y = "Cross-validated error", x = "Sample Size") + theme_minimal(base_size = 14) + scale_color_manual(values = c("#1B9E77", "#D95F02")) + scale_fill_manual(values = c("#1B9E77", "#D95F02")) + theme(legend.position = "top")

(p1 + theme_minimal(base_size = 14) + theme(legend.position = "none", plot.title = element_text(size = 13)) + labs(title = "Week = 3", y = "LOOCV error") + scale_y_continuous(limits = c(0, 0.2)) + geom_hline(linetype ='dashed', color = 'blue', yintercept = 0.05) + scale_color_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + scale_fill_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) | p2 + theme_minimal(base_size = 14) + theme(legend.position = "none", plot.title = element_text(size = 13)) + labs(y = NULL, title = "Week = 4") + scale_y_continuous(limits = c(0, 0.2)) + geom_hline(linetype ='dashed', color = 'blue', yintercept = 0.05) + scale_color_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + scale_fill_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) | p3 + theme_minimal(base_size = 14) + theme(legend.position = "none", plot.title = element_text(size = 13)) + labs(y = NULL, title = "Week = 5") + scale_y_continuous(limits = c(0, 0.2)) + geom_hline(linetype ='dashed', color = 'blue', yintercept = 0.05) + scale_color_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + scale_fill_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) | p4 + theme_minimal(base_size = 14) + theme(legend.position = "none", plot.title = element_text(size = 13)) + labs(y = NULL, title = "Week = 6") + scale_y_continuous(limits = c(0, 0.2)) + geom_hline(linetype ='dashed', color = 'blue', yintercept = 0.05) + scale_color_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + scale_fill_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) | p5 + theme_minimal(base_size = 14) + theme(legend.position = "none", plot.title = element_text(size = 13)) + labs(y = NULL, title = "Week = 7") + scale_y_continuous(limits = c(0, 0.2)) + geom_hline(linetype ='dashed', color = 'blue', yintercept = 0.05) + scale_color_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + scale_fill_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) | p6 + theme_minimal(base_size = 14) + labs(y = NULL, title = "Week = 8") + theme(legend.position = "none", plot.title = element_text(size = 13)) + scale_y_continuous(limits = c(0, 0.2)) + geom_hline(linetype ='dashed', color = 'blue', yintercept = 0.05) + scale_color_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02")) + scale_fill_manual(labels = c("JABS", "Bird"), values = c("#1B9E77", "#D95F02"))) + plot_layout(guides = "collect") & theme(legend.position = "bottom") 

dev.print(pdf, "Results/finalizedDataset/LOOCV_error_Nsample_size_v2.pdf", width = 16, height = 3.3)



furrr::future_map(1:nsim, ~ ff(wk = 9, fset = features_mean, N = 44), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE)) |> unlist()
furrr::future_map(1:nsim, ~ ff(wk = 9, fset = bird_mean, N = 44), .progress = TRUE, .options=furrr::furrr_options(seed = TRUE)) |> unlist()