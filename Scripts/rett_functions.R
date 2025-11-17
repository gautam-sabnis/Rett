#' Fit growth model in a Bayesian framework
#' 
#' Fit a growth model to the data 
#' @param data data frame containing equally/unequally spaced time 
#' points
#' @param grp Group
#' @param type type of growth curve
#' @return Estimated growth curve parameters 
#' @examples 
#' fit_growth_model(data = df_equal, grp = "PBS", type = "Gompertz")
#' @export 

fit_bayes_growth_model <- function(data, grp, type){
    df_grp <- data[data$Grp %in% grp, ]
    df_grp$MouseID <- droplevels(df_grp$MouseID)
    df_grp$Sex <- as.factor(as.numeric(df_grp$Sex))
    if (type == "Gompertz"){
    	fit <- brm(bf(value ~ theta1*exp(-exp(-theta2*(variable - theta3))), theta1 ~ (1|MouseID), theta2 ~ (1|MouseID), theta3 ~ (1|MouseID), nl = TRUE), prior = c(prior(normal(0,5), class = "b", nlpar = "theta1", lb = 0), prior(normal(0,1), class = "b", nlpar = "theta2", lb = 0), prior(normal(0,7), class = "b", nlpar = "theta3", lb = 0)), data = df_grp, family = gaussian(), iter = 2000, cores = 4, backend = "cmdstanr", threads = threading(2), silent = 2, control = list(max_treedepth = 10), , sample_prior = "yes")
    } else if (type == "Logistic"){
    	fit <- brm(bf(value ~ theta1/(1 + exp(-theta2*(variable - theta3))), theta1 ~ (1|MouseID), theta2 ~ (1|MouseID), theta3 ~ (1|MouseID), nl = TRUE), prior = c(prior(normal(0,5), class = "b", nlpar = "theta1", lb = 0), prior(normal(0,1), class = "b", nlpar = "theta2",lb = 0), prior(normal(0,7), class = "b", nlpar = "theta3", lb = 0)), data = df_grp, family = gaussian(), iter = 2000, cores = 4, backend = "cmdstanr", threads = threading(2), silent = 2, control = list(max_treedepth = 10), , sample_prior = "yes")
    } else {
    	fit <- brm(bf(value ~ theta1*(1 + psi*exp(-theta2*(variable - theta3)))^(-1/psi), theta1 ~ (1|MouseID), theta2 ~ (1|MouseID), theta3 ~ (1|MouseID), psi ~ 1, nl = TRUE), prior = c(prior(normal(0,4), class = "b", nlpar = "theta1"), prior(normal(0,4), class = "b", nlpar = "theta2"), prior(normal(0,4), class = "b", nlpar = "theta3"), prior(normal(0,4), class = "b", nlpar = "psi")), data = df_grp, family = gaussian(), iter = 2000, cores = 4, backend = "cmdstanr", threads = threading(2), refresh = 0, silent = 2)
    }

    return(fit)
}

#' Prepare fecal boli data for analysis
#'
#' This function processes fecal boli data to create datasets with equally and unequally spaced time points.
#' It also generates a plot of the processed data.
#'
#' @param data A data frame containing fecal boli data with columns for 'NetworkFilename', 'MouseID', 'Tx', 'Sex', and time points (0 to 59).
#' @return A list containing:
#' \item{df_equal}{A grouped data frame with equally spaced time points.}
#' \item{df_unequal}{A grouped data frame with unequally spaced time points.}
#' \item{plot}{A ggplot object visualizing the processed data.}
#' @examples
#' processed_data <- prep_fboli_data(data = fecal_boli_data)
#' processed_data$plot
#' @export
prep_fboli_data <- function(data){

    fboli <- data |> select(c('NetworkFilename', 'MouseID', 'Tx', 'Sex', 'Grp', 0:59 |> as.character()))
    colnames(fboli)[6:65] <- paste0('minuteMax', colnames(fboli)[6:65]) |> as.character()
    fboli$MouseID <- as.factor(fboli$MouseID)
    Txs <- unique(fboli$Tx)
    mIDs <- unique(fboli$MouseID)
    Grps <- unique(fboli$Grp)

    df_equal <- data.frame()
    df_unequal <- data.frame()
    pb <- txtProgressBar(min = 0, max = length(Grps), style = 3)

    for (t in seq(Grps)){

  	    df <- fboli[fboli$Grp %in% Grps[t],]
  	    tmp <- list()
  	    invisible(suppressMessages({(lapply(seq(nrow(df)), function(x) {
            #cat("Processing MouseID:", x, "\n")
            tmp[[x]] <<- reshape2::melt(df[df$NetworkFilename == unique(df$NetworkFilename)[x], which(names(df) %in% c('MouseID','Sex','Grp', sapply(seq(0,59), function(x) paste0("minuteMax",x))))]);
			tmpp <<- tmp[[x]]$value;
            if (!all(is.na(tmpp))) {while (any(diff(tmpp) < 0)){
                ind <- which(diff(tmpp) < 0)
				for (i in ind){
					tmpp[i + 1] <- tmpp[i]
				}
			}}
			tmp[[x]]$value <<- tmpp;}))}))
  		df_melt <- do.call(rbind,tmp)
  		df_melt$value <- as.numeric(df_melt$value)
  		df_melt$variable <- as.integer(df_melt$variable)
  		df_melt$Sex <- as.factor(rep(df$Sex,each = 60)) 
  		df_equal <- rbind(df_equal, df_melt)

  		tmp <- list()
  		invisible(lapply(seq(length(unique(df_melt$MouseID))), function(x) {
            tmpp <<- df_melt[df_melt$MouseID == unique(df_melt$MouseID)[x],]
            tmp[[x]] <<- tmpp[!duplicated(tmpp$value),]}))
        df_melt2 <- do.call(rbind,tmp)
  		df_melt2$variable <- as.integer(df_melt2$variable)
  		df_unequal <- rbind(df_unequal, df_melt2)

  		setTxtProgressBar(pb, t)
  		close(pb)
        }
    df_equal <- nlme::groupedData(value ~ variable|MouseID, data = df_equal, order.groups=FALSE)
    df_unequal <- nlme::groupedData(value ~ variable|MouseID, data = df_unequal, order.groups=FALSE)
    df_equal <- df_equal[complete.cases(df_equal),]
    df_unequal <- df_unequal[complete.cases(df_unequal),]
    df_unequal <- df_unequal[!duplicated(df_unequal[c("MouseID", "variable")]),]
    names(df_unequal)[names(df_unequal) == "time"] <- "variable"
    df_unequal <- df_unequal |> filter(!variable == 59)
    df_unequal <- bind_rows(df_unequal, df_equal |> group_by(MouseID) |> filter(variable == last(variable)))

    p <- ggplot(df_unequal, aes(x = variable, y = value, fill = MouseID)) + geom_point(size = 2, alpha = 0.3) + geom_line(alpha = 0.3) + theme_minimal(base_size = 14) + theme(legend.position = "none") + facet_wrap(. ~ Grp, scales = "free") + labs(x = "Time (in minutes)", y = "Count")

    return(list(df_equal = df_equal, df_unequal = df_unequal, plot = p))

}

#' Prepare Vignette Plots for Model Fit
#'
#' This function generates two types of plots based on the provided model fit and data:
#' a population-level plot and an animal-level plot. The population-level plot visualizes
#' the fixed effects, while the animal-level plot includes random effects for a subset of
#' animals.
#'
#' @param modelfit A fitted model object, typically from a Bayesian modeling framework.
#' @param data A data frame containing the data used for the model fit. It must include
#'   columns `Tx` (treatment) and `MouseID` (animal identifier).
#'
#' @return A list containing two ggplot objects:
#' \itemize{
#'   \item \code{p1}: A population-level plot showing fixed effects.
#'   \item \code{p2}: An animal-level plot showing random effects for a subset of animals.
#' }
#' @examples
#' prep_vignette(modelfit = fitted_model, data = data)
#' @export
prep_vignette <- function(modelfit, data, grp){

    fit <- modelfit
    Txs <- unique(data$Tx)
    Grps <- unique(data$Grp)

    #Population level
    p <- conditional_effects(fit) |> plot() #fixed effect
    p1 <- p[[1]] + theme_bw(base_size = 14) + labs(x = "Time (in mins)", y = "Fecal Boli Count")

    #Animal Level
    conditions <- data |> select(MouseID, Grp) |> filter(Grp == grp) |> distinct() |> as.data.frame() 
    rownames(conditions) <- paste0(conditions$MouseID, "_", conditions$Grp)
    conditions$MouseID <- droplevels(conditions$MouseID)


    p <- plot(conditional_effects(fit, conditions = conditions[sample(10),], re_formula = NULL, method = "predict"), points = T, ncol = 5)
    
    p2 <- p[[1]] + theme_bw(base_size = 14) + labs(x = "Time (in mins)", y = "Fecal Boli Count") + scale_x_continuous(limits = c(0, 60)) + theme(strip.text.x = element_text(size = 7)) 

    return(list(p1 = p1, p2 = p2))

}

#' Extract Theta Parameters from Model Fit
#'
#' This function extracts fixed and random effects from a fitted model object, computes theta parameters, 
#' and combines them with data from the provided dataset.
#'
#' @param modelfit A fitted model object from which fixed and random effects will be extracted.
#' @param data A data frame containing data, including `MouseID`, `Tx`, and `Sex` columns and other features, 
#' which will be merged with the computed theta parameters.
#'
#' @return A list containing a single element:
#'   \item{data}{A tibble with columns `MouseID`, `theta1`, `theta2`, and `theta3`, representing the computed 
#'   theta parameters along with the corresponding metadata.}
#'
#' @examples
#' result <- extract_thetas(modelfit, data)
#' head(result$data)
#'
#' @export
extract_thetas <- function(modelfit, data, fboli_data){

    fit <- modelfit
    fe <- fixef(fit)
    re <- ranef(fit)
    rnames <- rownames(re[[1]])
    re <- re[[1]]
    mIDs <- unique(data$MouseID)
    missing_IDs <- setdiff(mIDs, rnames)
    dftmp <- data |> filter(MouseID %in% missing_IDs) |> select(MouseID, Grp, Sex)
    df_fe <- matrix(fixef(fit)[c(1,2,3),1], nrow = 1, ncol = 3) %x% rep(1, length(setdiff(mIDs, missing_IDs))) # %x% is the kronecker product
    df_re <- matrix(re[,1,1:3], nrow = length(setdiff(mIDs, missing_IDs)), ncol = 3) #animal level

    dftheta <- df_fe + df_re
    colnames(dftheta) <- c("theta1", "theta2", "theta3")
    dftheta <- as_tibble(dftheta)
    dftheta <- dftheta |> mutate(MouseID = rnames) |> left_join(data |> distinct(MouseID, .keep_all = TRUE) |> select(MouseID, Grp, Sex)) |> 
    bind_rows(dftmp |> mutate(theta1 = fixef(fit)[c(1,2,3),1][1], theta2 = fixef(fit)[c(1,2,3),1][2], theta3 = fixef(fit)[c(1,2,3),1][3])) #add metadata

    dftheta <- dftheta |> select(MouseID, theta1, theta2, theta3)
    return(list(data = dftheta))

}

plot_sparse_dimRed <- function(data, features){

    dt <- data |> dplyr::select(any_of(c(meta, features)))
    #dt <- dt |> filter(!Timepoint %in% remove_timepoint)
    #dt <- dt |> filter(!Tx %in% remove_tx)
    #dt <- dt |> filter(Sex %in% sex)

    pca_recipe <- recipe(~ ., data = dt |> dplyr::select(all_of(features))) |> step_nzv(all_predictors()) |> step_normalize(all_predictors()) |> step_pca(all_predictors(), threshold = 0.99) |> prep()
    zero_var_features <- pca_recipe |> tidy(number = 1) |> pull(terms)
    
    #corr_filter <- recipe(~ ., data = dt |> dplyr::select(all_of(c(setdiff(features, zero_var_features))))) |> step_corr(all_predictors(), threshold = 0.9) |> prep()
    #high_corr_features <- corr_filter |> tidy(number = 1) |> pull(terms)

    remove_features <- c(zero_var_features)
    X <- dt |> dplyr::select(setdiff(features, remove_features))   

    pca.results <- mixOmics::spca(X, scale = TRUE, ncomp = ncol(X)-200)
    dfpc <- pca.results$X%*%pca.results$loadings[[1]] |> bind_cols(dt |> dplyr::select(MouseID, Grp, Timepoint, Sex)) |> mutate(Grp = factor(Grp))

    p1 <- dfpc |> ggplot(aes(x = PC1, y = PC2)) + geom_point(size = 3, aes(color = Grp, shape = Sex)) + stat_ellipse(geom = "polygon", aes(color = Grp), alpha = 0) + ggsci::scale_color_nejm() + ggsci::scale_color_nejm() + labs(x = paste0("PC1 (", round(pca.results$prop_expl_var$X[1], 2)*100, "%)"), y = paste0("PC2 (", round(pca.results$prop_expl_var$X[2], 2)*100, "%)")) + theme_minimal(base_size = 14) + facet_grid(. ~ Timepoint)

    Y <- dt |> pull(Grp) |> as.factor()
    Yshuff <- sample(Y, length(Y))
    res <- splsda(X, Y)
    dff <- res$X%*%res$loadings[[1]] |> bind_cols(dt |> dplyr::select(mID, Grp, Timepoint, Sex)) |> mutate(Grp = factor(Grp))
    
    week_labels <- c(`3` = "Week 3", `4` = "Week 4", `5` = "Week 5", `6` = "Week 6", `7` = "Week 7", `8` = "Week 8", `9` = "Week 9")
    p2 <- dff |> ggplot(aes(x = comp1, y = comp2)) + geom_point(size = 3, aes(color = Grp)) + stat_ellipse(geom = "polygon", aes(color = Grp), alpha = 0, level = 0.99) + ggsci::scale_color_jama() + ggsci::scale_color_jama() + labs(x = latex2exp::TeX("$LD_\\1$"), y = latex2exp::TeX("$LD_\\2$")) + theme_minimal(base_size = 12) + facet_grid(. ~ Timepoint, labeller = labeller(Timepoint = week_labels)) + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), strip.text = element_text(size = 15), axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14), legend.text = element_text(size=14), legend.title = element_text(size=14)) + guides(color = guide_legend(title = "Genotype"), color = guide_legend(title = "Genotype"))

    p5 <- dff |> ggplot(aes(x = comp1, y = comp2)) + geom_point(size = 3, aes(color = Grp)) + stat_ellipse(geom = "polygon", aes(fill = Grp), alpha = 0.3, level = 0.99) + ggsci::scale_color_jama() + ggsci::scale_fill_jama() + labs(x = latex2exp::TeX("$LD_\\1$"), y = latex2exp::TeX("$LD_\\2$")) + theme_minimal(base_size = 12) + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), strip.text = element_text(size = 15), axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14), legend.text = element_text(size=14), legend.title = element_text(size=14)) + guides(color = guide_legend(title = "Genotype"), fill = guide_legend(title = "Genotype"))

    #Loadings
    #PCA
    df_loadings <- pca.results$loadings[[1]] |> as.data.frame() |> rownames_to_column(var = "Feature") 
    p3 <- df_loadings |> ggplot(aes(x = Feature, y = PC1)) + geom_bar(stat = "identity") + theme_classic(base_size = 12) + labs(x = "Feature", y = "Loading") + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

    #LDA
    df_loadings <- res$loadings[[1]] |> as.data.frame() |> rownames_to_column(var = "Feature") |> filter(abs(comp1) > 0.05)
    df_loadings$Feature <- factor(df_loadings$Feature, levels = df_loadings$Feature)
    p4 <- df_loadings |> ggplot(aes(x = Feature, y = comp1)) + geom_bar(stat = "identity", color = 'black') + theme_classic(base_size = 12) + labs(x = "Feature", y = latex2exp::TeX("Loading")) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14))

    #Feature colors 
    col_fun2 <- colorRamp2(c(1,2,3,4), c("#7570B3", '#ffcb69', "#D95F02", "#1B9E77"), transparency = 0)
    my_features <- data.frame(Type = ifelse(features %in% gait, 1, ifelse(features %in% engineered, 2, ifelse(features %in% jabs, 3, 4))), Feature = features)
    my_features <- my_features |> filter(Feature %in% df_loadings$Feature) |> dplyr::select(!Feature)
    colnames(my_features) <- ""
    ht_cluster <- Heatmap(t(as.matrix(my_features)),cluster_rows = FALSE, cluster_columns = FALSE,col = col_fun2, show_heatmap_legend = FALSE,column_names_gp = gpar(fontsize = 10),row_names_gp = gpar(fontsize = 10),row_names_side = "left")

    #Extract legend
    my_features <- data.frame(Type = ifelse(features %in% gait, 1, ifelse(features %in% engineered, 2, ifelse(features %in% jabs, 3, 4))), Feature = features) |> mutate(Type = factor(Type, levels = c(1, 2, 3, 4), labels = c("Gait", "Morphometric", "JABS", "FBoli")))
    p <- ggplot(my_features, aes(x = Type, fill = factor(Type))) + geom_bar() + scale_fill_manual(values = c("#7570B3", '#ffcb69', "#D95F02", "#1B9E77")) + guides(fill = guide_legend(title = "Feature Type")) + theme(legend.position = "top", legend.text = element_text(size = 12))
    legend <- cowplot::get_plot_component(p, 'guide-box-top', return_all = TRUE)
    p6 <- cowplot::ggdraw(legend)


    return(list(p1 = p1, p2 = p2, p3 = p3, p4 = p4, p5 = p5, pca.results = pca.results, lda.results = dff, ht_cluster = ht_cluster, p6 = p6))


}


boot_function <- function(data, features, N){
    
    cat("Processing bootstrap iteration:", b, "\n")
    mIDsamples <- c(sample(mID0, N/2, replace = FALSE), sample(mID1, N/2, replace = FALSE))
    data2 <- data |> filter(mID %in% mIDsamples)
    mIDsub <- unique(data2$mID)

    na_features <- which(apply(data2, 2, function(x) sum(is.na(x))) > 0) |> names()
    zero_var_features <- which(apply(data2[, features], 2, function(x) sd(x)) < 1e-16) |> names()
    remove_features <- c(na_features, zero_var_features)
    features_filtered <- setdiff(features, remove_features)

    X <- data2 |> dplyr::select(all_of(features_filtered)) |> as.matrix()
    X <- scale(X, center = TRUE, scale = TRUE) #standardize features
    pca_res <- prcomp(X, center = TRUE, scale. = TRUE)
    npcs <- which(cumsum(pca_res$sdev^2/sum(pca_res$sdev^2)) > 0.95)[1]
    Xpc <- pca_res$x[, 1:npcs]
    data2 <- data.frame(cbind(data2 |> dplyr::select(mID, Tx), Xpc)) #keep mID and Tx columns
    features2 <- colnames(data2)[-c(1,2)] 
    mIDs <- unique(data2$mID)
    data2 <- data.frame(data2) |> mutate(TxN = ifelse(Tx == 'WT', 0, 1) |> as.factor())

    tmp <- numeric(length(mIDs))
    for (x in 1:length(mIDs)) {
        datat <- data2 |> filter(!mID == mIDs[x]) 
        datat$mID <- droplevels(datat$mID)
        mod <- cv.glmnet(x = as.matrix(datat |> dplyr::select(all_of(features2))), y = datat$TxN, family = "binomial") 
        tmp[x] <- predict(mod, newx = data2 |> filter(mID == mIDs[x]) |> dplyr::select(all_of(features2)), type = 'class', s = "lambda.1se")[1,] |> as.numeric()
        tmp[x] <- ifelse(tmp[x] == 1, "Hemi", "WT")
    }

    dfres <- data.frame(pred = tmp)
    dfres <- dfres |> bind_cols(data2 |> dplyr::select(mID, Tx, TxN))
    tab <- dfres |> dplyr::select(pred, Tx) |> table() |> as_tibble()

    return((evaluate(data = dfres |> mutate_at(c('Tx', 'pred'), as.character), target_col = "Tx", prediction_cols = "pred", type = "binomial", id_method = "mean")[1:15]))

}