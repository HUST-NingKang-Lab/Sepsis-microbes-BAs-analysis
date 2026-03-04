
########loading packages########
library(ranger)
library(pROC)



########loading data########
microbes <- read_excel("./data/microbes.xlsx", sheet = "Sheet1")
ba_data <- read_excel("data/BA_data.xlsx", sheet = "Sheet1")
metadata <- read_excel("data/metadata.xlsx", sheet = "Sheet1")



########Functions for RandomForest classification########
rf.class.cross_validation <- function(x, y, nfolds=5, ntree=500, verbose=TRUE){
  folds <- balanced.folds(y, nfolds = nfolds)
  if (any(table(folds) < 5)) 
    stop("Less than 5 samples in at least one fold!\n")
  result <- list()
  result$rf.model <- list()
  if (is.factor(y)) {
    result$y <- as.factor(y)
    result$predicted <- y
    result$probabilities <- matrix(0, nrow = length(result$y), 
                                   ncol = length(levels(result$y)))
    rownames(result$probabilities) <- rownames(x)
    colnames(result$probabilities) <- levels(result$y)
    result$confusion.matrix <- t(sapply(levels(y), function(level) table(y[y == level])))
    result$errs <- numeric(length(unique(folds)))
    names(result$errs) = sort(unique(folds))
  }else {
    stop("the input y is not factor!\n")
  }
  for (fold in sort(unique(folds))) {
    cat("The # of folds: ", fold, "\n")
    foldix <- which(folds == fold)
    x_train <- as.data.frame(x[-foldix, ])
    colnames(x_train) <- colnames(x)
    y_train <- factor(result$y[-foldix])
    data <- data.frame(y = y_train, x_train)
    result$rf.model[[fold]] <- model <- ranger(dependent.variable.name = "y", 
                                               data = data, keep.inbag = TRUE, importance = "permutation", 
                                               classification = TRUE, num.trees = ntree, verbose = verbose)
    result$rf.model[[fold]]$x <- x[-foldix, ]
    result$rf.model[[fold]]$y <- y_train
    predicted_train_fold <- predict(model, x_train)$predictions
    predicted_train_fold <- factor(predicted_train_fold, levels = levels(y))
    result$rf.model[[fold]]$predicted <- predicted_train_fold
    train_fold_probs <- get.predict.probability.from.forest(model, x_train)
    colnames(train_fold_probs) <- levels(result$rf.model[[fold]]$y)
    result$rf.model[[fold]]$probabilities <- train_fold_probs
    result$rf.model[[fold]]$errs <- mean(result$rf.model[[fold]]$predicted != result$rf.model[[fold]]$y)
    result$train_errs[fold] <- result$rf.model[[fold]]$errs
    result$rf.model[[fold]]$confusion.matrix <- 
      t(sapply(levels(y_train), function(level) table(result$rf.model[[fold]]$predicted[y_train == level])))

    newx <- data.frame(x[foldix, ])
    colnames(newx) <- colnames(x)
    if (length(foldix) == 1) 
      newx <- data.frame(matrix(newx, nrow = 1))
    predicted_foldix <- predict(model, newx)$predictions
    predicted_foldix <- factor(predicted_foldix, levels = levels(y))
    result$predicted[foldix] <- predicted_foldix
    probs <- get.predict.probability.from.forest(model, newx)
    colnames(probs) <- levels(result$y)
    result$probabilities[foldix, colnames(probs)] <- probs
    result$errs[fold] <- mean(result$predicted[foldix] != result$y[foldix])
    result$confusion.matrix <- t(sapply(levels(y), function(level) table(result$predicted[y == level])))
  }
  result$importances <- matrix(0, nrow = ncol(x), ncol = nfolds+2)
  colnames(result$importances) <- c(sort(unique(folds)),"mean","rank")
  rownames(result$importances) <- names(result$rf.model[[1]]$variable.importance)
  for (fold in sort(unique(folds))) {
    result$importances[, fold] <- result$rf.model[[fold]]$variable.importance
  }
  result$importances[, "mean"] <- apply(result$importances[,1:nfolds], 1, mean)
  result$importances[, "rank"] <- rank(-result$importances[,"mean"])
  return(result)
}



########Functions for model evaluation########
repeat_rf_class_model_evaluate <- function(x, y, nfolds=5, repeats=40){
  repeat_rf_result <- data.frame(matrix(data=NA,nrow=nrow(x),ncol=repeats))
  rownames(repeat_rf_result) <- rownames(x)
  colnames(repeat_rf_result) <- paste0("repeat_",1:repeats)
  AUC_value <- c()
  for(i in 1:repeats){
    print(paste0("----------",i,"-------------"))
    rf_result <- rf.class.cross_validation(x, y, nfolds=nfolds)
    phenotype <- levels(rf_result$y)
    repeat_rf_result[,i] <- rf_result$probabilities[,phenotype[2]]
    rocobj <- roc(rf_result$y, rf_result$probabilities[,phenotype[1]], levels = c(phenotype[2], phenotype[1]))
    AUC_value <- c(AUC_value, auc(rocobj)[1])
  }
  repeat_rf_result$true_label <- rf_result$y
  return(list(repeat_rf_result=repeat_rf_result,AUC_value=AUC_value))
}



########RF classification---Microbes########
x <- microbes
y <- as.factor(metadata[rownames(microbes),"group"])
set.seed(123)
RF_repeat <- repeat_rf_class_model_evaluate(x, y, repeats = 40)

#feature importance
feature_imp <- as.data.frame(RF_repeat$importances)
feature_imp$rank <- rank(-feature_imp$mean)
feature_imp <- feature_imp[order(feature_imp$rank),]

#feature selection
set.seed(0)
feature_select_result <- Greedy_feature_select(x, y, feature_imp, repeats = 40)
feature_select_result$final_features
feature_select_result$final_AUC

#feature importance plot
feature_imp_fs <- feature_imp[feature_select_result$final_features,]
ggplot(feature_imp_fs, aes(x = reorder(feature,mean), y = mean))+
  geom_segment( aes(x = feature, xend = feature, y = 0, yend = mean),color = "black")+
  geom_point(aes(fill = mean), size = 10, pch = 21, col = 1) + 
  scale_fill_gradient(low = "#ebf0f5", high = "#3670a3") +
  geom_hline(yintercept = c(0,0.002,0.004,0.006), linetype = "dashed", color = "black", size = 0.5)+
  coord_flip()+
  labs(x = 'Feature', y = 'Importance') + theme_bw() + mytheme



########RF classification---BAs########
x <- ba_data
y <- as.factor(metadata[rownames(ba_data),"group"])
set.seed(123)
RF_repeat <- repeat_rf_class_model_evaluate(x, y, repeats = 40)

#feature importance
feature_imp <- as.data.frame(RF_repeat$importances)
feature_imp$rank <- rank(-feature_imp$mean)
feature_imp <- feature_imp[order(feature_imp$rank),]

#feature selection
set.seed(0)
feature_select_result <- Greedy_feature_select(x, y, feature_imp, repeats = 40)
feature_select_result$final_features
feature_select_result$final_AUC

#feature importance plot
feature_imp_fs <- feature_imp[feature_select_result$final_features,]
ggplot(feature_imp_fs, aes(x = reorder(feature,mean), y = mean))+
  geom_segment( aes(x = feature, xend = feature, y = 0, yend = mean),color = "black")+
  geom_point(aes(fill = mean), size = 10, pch = 21, col = 1) + 
  scale_fill_gradient(low = "#ebf0f5", high = "#3670a3") +
  geom_hline(yintercept = c(0,0.002,0.004,0.006), linetype = "dashed", color = "black", size = 0.5)+
  coord_flip()+
  labs(x = 'Feature', y = 'Importance') + theme_bw() + mytheme





