libs <- c("dplyr", "readr", "ggplot2", "brms", "loo", "reshape2")
sapply(libs, require, character.only = TRUE)
setwd("/Users/sabnig/Documents/WIP/Misc/Rett")
source("Scripts/rett_functions.R")

data <- read_csv("Data/RETT_P2_final_nextflow_dataset.csv")
data <- data |> rename("Timepoint" = "TestWeek")
data <- data |> mutate(mID = MouseID) |> mutate(MouseID = paste0(MouseID, "_", Timepoint)) |> relocate(mID, .before = "MouseID")
data <- data |> mutate(Grp = paste0(Tx, "_", Gx))

tmpp <- data |> select('MouseID', 0:59 |> as.character()) |> apply(1, function(x) sum(is.na(x))) 

#remove_IDs <- data$MouseID[which(tmpp == 60)]
#data <- data |> filter(!MouseID %in% remove_IDs)

mIDs <- unique(data$MouseID)
Txs <- unique(data$Tx)
Grps <- unique(data$Grp)

dfboli <- prep_fboli_data(data = data)
dfboli$plot
ggsave('Results/FBoli_QC.pdf', width = 7.5, height = 4.5)

fits0 <- list()
fits1 <- list()
loos <- list()
dfthetas <- list()

for (g in Grps) {
  
  cat("Fitting group:", g, "\n")
  fits0[[g]] <- fit_bayes_growth_model(data = dfboli$df_unequal, grp = g, type = "Gompertz")
  fits1[[g]] <- fit_bayes_growth_model(data = dfboli$df_unequal, grp = g, type = "Logistic")
  loos[[g]] <- loo(fits0[[g]], fits1[[g]])
  dfthetas[[g]] <- extract_thetas(modelfit = fits0[[g]], data = data |> filter(Grp == g), fboli_data = dfboli$df_unequal |> filter(Grp == g))

}

dftheta <- do.call(rbind, lapply(dfthetas, function(x) x$data))

data <- data |> select(!c(0:59 |> as.character())) |> left_join(dftheta, by = "MouseID")

data |> write.csv("Data/RETT_P2_final_nextflow_dataset_with_thetas_2025_11_10.csv", row.names = FALSE)


#QC
vig <- prep_vignette(modelfit = fits0[[3]], data = dfboli$df_unequal, grp = Grps[3])

vig$p1
ggsave('Results/growth_curve_estimate_combined.pdf', width = 4.8, height = 4.8)

vig$p2 #random subset of 10 mice
ggsave('Results/growth_curve_estimate_individual.pdf', width = 9.7, height = 4.4)  


####
data <- read_csv("Data//RETT_P2_final_nextflow_dataset_with_thetas_2025_11_10.csv")
data <- data |> rename(Asymptote = theta1, Slope = theta2, Displacement = theta3) 
mIDs <- unique(data$MouseID)
Txs <- unique(data$Tx)

gait <- names(data)[14:89]
gait <- setdiff(gait, "Body Length")
jabs <- names(data)[90:496]
engineered <- names(data)[497:510]
fboli <- names(data)[512:514]
features <- c(gait, jabs, engineered, fboli)

na_features <- which(apply(data, 2, function(x) sum(is.na(x))) > 0) |> names() |> setdiff(c('Weight', 'Sum_Bird'))
zero_var_features <- which(apply(data[, features], 2, function(x) sd(x)) < 1e-16) |> names()
remove_features <- c(na_features, zero_var_features)
features <- setdiff(features, remove_features)
#features <- setdiff(features, c('Body_Length', 'Speed'))
data <- data |> dplyr::select(!all_of(remove_features))

#PCA and sPLS-DA
tmp <- plot_sparse_dimRed(data = data, features = features)
tmp$p1
tmp$p2
tmp