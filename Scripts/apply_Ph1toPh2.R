#Apply phase 1 Composite Index model to phase 2 data
#https://jacksonlaboratory.atlassian.net/browse/RETT-203

libs <- c('dplyr', 'ggplot2', 'readr', 'mixOmics', 'tidymodels', 'glmmLasso', 'mboost', 'circlize', 'ComplexHeatmap', 'janitor', 'cvms')
sapply(libs, require, character.only = TRUE)

setwd("/Users/sabnig/Documents/WIP/Misc/Rett")
source("Scripts/rett_functions.R")
source("Scripts/rett_utils.R")

#Create model on Phase 1 data
#Adapted from Scripts/rett_main_v2.R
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
data <- data |> rename_with(make_clean_names, .cols = all_of(features))
features <- make_clean_names(features)

#Modeling the Bird Score by boosting different base-learners: Implementing LOOCV (leave one animal out cross-validation)
require(mboost)
data <- data.frame(data) 
#data$Sum_Bird <- factor(data$Sum_Bird, ordered = TRUE)
mod1 <- mboost((paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), data = data, family = Laplace(), baselearner = 'bols', control = boost_control(mstop = 5000)) #ols base learner #if Sum_Bird is ordered, use PropOdds() family, otherwise use Gaussian(link = 'identity') or Laplace(), use Binomial() for Genotype
#Remove brandom(mID) + when building a model to apply to Phase 2 data, since mID will be different

data <- data |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())
mod2 <- mboost((paste(paste("TxN ~ ", paste(features, collapse = " + "), sep = ""))) |> as.formula(), data = data, family = Binomial(), baselearner = 'bols', control = boost_control(mstop = 5000))

#mod below can be mod1 or mod2
mod <- mod1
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

ggplot(df_coef2, aes(x = Feature, y = Coefficient)) + geom_bar(stat = "identity") + theme_classic(base_size = 14) + labs(x = "Feature", y = latex2exp::TeX("Coefficient, $\\theta$")) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + ggbreak::scale_y_break(c(-7, -93), scales = 1) + ggbreak::scale_y_break(c(7, 11), scales = 1)
ggsave("Results/Phase1_CompositeScore_featureCoefficients.png", width = 11.4, height = 7.3)

X <- data |> dplyr::select(all_of(features)) |> as.matrix()
dftmp_old <- data.frame(score = X %*% df_coef$Coefficient) |> bind_cols(data |> dplyr::select(mID, Tx, Timepoint, Sum_Bird))
ggplot(dftmp_old, aes(x = score, color = Tx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Tx") + labs(x = "Composite Score", y = "Density") + theme_classic(base_size = 14) + guides(color=guide_legend(title="Tx")) + expand_limits(y = 0)
ggsave("Results/Phase1_CompositeScore_density_byTx.png", width = 5.4, height = 3.5)


#Apply model to Phase 2 data
data2 <- read_csv("Data/RETT_P2_limited.csv") |> rename("asymptote" = theta1, "slope" = theta2, "displacement" = theta3)

# Clean feature names in data2 to match training data
data2 <- data2 |> rename_with(make_clean_names)

# Replace 'sum' with 'avg' in features containing '_time_secs' suffix
data2 <- data2 |> rename_with(~ gsub("sum_(.+)_time_secs", "avg_\\1_time_secs", .x), .cols = contains("_time_secs"))

# Check which features are missing in data2
data2_cols <- colnames(data2)
missing_features <- setdiff(features, data2_cols)
available_features <- intersect(features, data2_cols)

cat("Missing features in data2:", length(missing_features), "\n")
if(length(missing_features) > 0) {
  print(missing_features)
}

cat("\nAvailable features:", length(available_features), "out of", length(features), "\n")

#Predict Sum_Bird for Phase 2 data (using only available features)
data2$sum_bird_pred <- predict(mod1, newdata = data.frame(data2), type = "response")[,1]

dfres <- data2 |> dplyr::select(mouse_id, test_week, sum_bird, sum_bird_pred, gx, tx) |> mutate(gxtx = paste(gx, tx, sep = "_"))

eval_metrics <- cvms::evaluate(
  data = dfres,
  target_col = "sum_bird",
  prediction_cols = "sum_bird_pred",
  type = "gaussian"
)

ggplot(dfres, aes(x = sum_bird_pred, color = gxtx)) + geom_density(lwd = 1.1) + ggsci::scale_color_jama(name = "Genotype_Tx") + labs(x = "Predicted Bird Score", y = "Density") + theme_classic(base_size = 14) + guides(color=guide_legend(title="Genotype_Tx")) + expand_limits(y = 0)
ggsave("Results/Phase2_BirdScore_density_byGenotypeTx.pdf", width = 13.4, height = 7.3)
ggsave("Results/Phase2_BirdScore_density_byGenotypeTx.png", width = 6.23, height = 4)


dfres_phase1 <- dftmp_old |> rename(mouse_id = mID, sum_bird = Sum_Bird, test_week = Timepoint, gx = Tx, sum_bird_pred = score) |> mutate(tx = 'Control', gxtx = paste0(gx, "_Control"))
dfres_phase1 <- dfres_phase1 |> mutate(Phase = 'Phase1')
dfres <- dfres |> mutate(Phase = 'Phase2')
dfres_all <- bind_rows(dfres_phase1, dfres)

# Get Phase 1 gxtx groups and assign JAMA colors
phase1_groups <- dfres_all |> filter(Phase == "Phase1") |> pull(gxtx) |> unique() |> sort()
jama_colors <- ggsci::pal_jama()(length(phase1_groups))
names(jama_colors) <- phase1_groups

# Get all gxtx groups from both phases
all_groups <- dfres_all |> pull(gxtx) |> unique() |> sort()
phase2_only_groups <- setdiff(all_groups, phase1_groups)

# Assign colors for Phase 2-only groups (using remaining JAMA colors or gray)
if(length(phase2_only_groups) > 0) {
  remaining_jama <- ggsci::pal_jama()(length(all_groups))
  phase2_colors <- remaining_jama[(length(phase1_groups) + 1):length(all_groups)]
  names(phase2_colors) <- phase2_only_groups
  color_scale <- c(jama_colors, phase2_colors)
} else {
  color_scale <- jama_colors
}

# Create plot with fixed Phase 1 colors
dfres_all |>
  ggplot(aes(x = sum_bird_pred, color = gxtx, linetype = Phase)) +
  geom_density(aes(alpha = Phase, size = Phase)) +
  scale_alpha_manual(values = c("Phase1" = 1, "Phase2" = 0.5)) +
  scale_size_manual(values = c("Phase1" = 1.2, "Phase2" = 0.6)) +
  scale_linetype_manual(values = c("Phase1" = "solid", "Phase2" = "dashed")) +
  scale_color_manual(values = color_scale, name = "Genotype_Tx") +
  labs(x = "Composite Score", y = "Density") +
  theme_classic(base_size = 14) +
  guides(color = guide_legend(title = "Genotype_Tx")) +
  expand_limits(y = 0)
ggsave("Results/Phase12_BirdScore_density_byGenotypeTx.png", width = 6.23, height = 4)


#Composite score captures Phase 1 genotype differences
#Does it also capture Phase 2 genotype differences?
dfres_all |> filter(Phase == "Phase2") |> filter(tx == "Control") |>
  ggplot(aes(x = sum_bird_pred, color = gx)) +
  geom_density(lwd = 1.1) +
  ggsci::scale_color_jama(name = "Genotype") +
  labs(x = "Composite Score", y = "Density") +
  theme_classic(base_size = 14) +
  guides(color=guide_legend(title="Genotype")) +
  expand_limits(y = 0) + ggtitle("Phase 2 Control Group")

dfres_all |> filter(Phase == "Phase2") |> filter(tx == "Test") |>
  ggplot(aes(x = sum_bird_pred, color = gx)) +
  geom_density(lwd = 1.1) +
  ggsci::scale_color_jama(name = "Genotype") +
  labs(x = "Composite Score", y = "Density") +
  theme_classic(base_size = 14) +
  guides(color=guide_legend(title="Genotype")) +
  expand_limits(y = 0) + ggtitle("Phase 2 Test Group")

dfres_all |>
  ggplot(aes(x = sum_bird_pred, color = gx, linetype = tx)) +
  geom_density(aes(alpha = Phase, size = Phase)) +
  scale_alpha_manual(values = c("Phase1" = 1, "Phase2" = 0.5)) +
  scale_size_manual(values = c("Phase1" = 1.2, "Phase2" = 0.6)) +
  ggsci::scale_color_jama(name = "Genotype") +
  labs(x = "Composite Score", y = "Density") +
  theme_classic(base_size = 14) +
  guides(
    alpha = guide_legend(title = "Phase", order = 1),
    size = guide_legend(title = "Phase", order = 1),
    color = guide_legend(title = "Genotype", order = 2),
    linetype = guide_legend(title = "Treatment", order = 3)
  ) +
  expand_limits(y = 0) 

ggsave("Results/Phase12_BirdScore_density_byGenotype_Tx.png", width = 6.23, height = 4)
ggsave("Results/Phase12_BirdScore_density_byGenotype_Tx.pdf", width = 7.7, height = 5.5)

# Predict TxN for Phase 2 data (using only available features)
data2 <- data2 |> mutate(TxN = ifelse(gx == 'WT', 0, 1) |> as.factor())
data2$TxN_pred <- predict(mod2, newdata = data.frame(data2), type = "class")

sum(as.numeric(data2$TxN_pred) == as.numeric(data2$TxN))/nrow(data2) #Overall Accuracy

data2 <- data2 |> mutate(gx_pred = ifelse(TxN_pred == 0, 'WT', 'Hemi'))

dfres <- data2 |> dplyr::select(mouse_id, test_week, gx, gx_pred, TxN, TxN_pred, tx) |> mutate(gxtx = paste(gx, tx, sep = "_"))

# Calculate accuracy by treatment group
accuracy_by_tx <- dfres |> group_by(tx) |> summarise(n = n(), correct = sum(gx == gx_pred), accuracy = correct/n)

print(accuracy_by_tx)

# Compute classification metrics
eval_metrics <- cvms::evaluate(
  data = dfres,
  target_col = "gx",
  prediction_cols = "gx_pred",
  type = "binomial"
)

eval_metrics |> print(width = Inf)

# Plot confusion matrix
eval_metrics <- cvms::evaluate(
  data = dfres |> dplyr::filter(tx == "Test"),
  target_col = "gx",
  prediction_cols = "gx_pred",
  type = "binomial"
)

cvms::plot_confusion_matrix(eval_metrics,add_sums = TRUE, add_normalized = TRUE,add_row_percentages = TRUE, add_col_percentages = TRUE, palette = "Oranges") + theme_minimal(base_size = 14) + labs(x = 'True Genotype', y = 'Predicted Genotype')
ggsave("Results/Phase2_confusion_matrix_TxTest.png", width = 5, height = 5)
