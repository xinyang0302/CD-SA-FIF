##########
library(readxl)
library(openxlsx)
library(MatchIt)
library(corrplot)
library(glmnet)
library(caret)
library(CBCgrps)
library(nortest)
library(tidyverse)
library(ggpubr)
library(rms)
library(pROC)
library(foreign)
library(compareGroups)
library(glue)
library(pm3)
library(survival)
library(survminer)
library(twang)
library(tableone)
library(Matching)
library(dplyr)
rm(list = ls())  
load("GSE186582_CDvsCon.Rdata")#
load("GSE59071_CDvsCon.Rdata")#
load("GSE66407_CDvsCon.Rdata")#

expr1 = exp_GSE186582
expr2 = exp_GSE59071
expr3 = exp_GSE66407

exp=expr3
# 1. 原始数据箱线图 (按批次着色)
boxplot(as.data.frame(exp), 
        main = "Original Data", 
        #col = sample_colors,  
        las = 2,              
        cex.axis = 0.6,       
        xlab = "", 
        ylab = "Expression")


expr_all = limma::normalizeBetweenArrays(exp)
boxplot(as.data.frame(expr_all), 
        main = "Original Data", 
        #col = sample_colors,  
        las = 2,              
        cex.axis = 0.6,       
        xlab = "", 
        ylab = "Expression")

pd_all = pd_GSE186582
pd_all = pd_GSE59071 
pd_all = pd_GSE66407 
rownames(pd_all) = pd_all$Sample


p = identical(rownames(pd_all),colnames(expr_all));p
if(!p) exp = exp[,match(rownames(pd_all),colnames(exp))]
library(stringr)

Group=ifelse(str_detect(pd_all$Diagnosis,"control"),
             "control",
             "CD")
Group


Group = factor(Group,
               levels = c("control","CD"))
Group


library(limma)
design=model.matrix(~Group)
fit=lmFit(expr_all,design)
fit=eBayes(fit)
deg=topTable(fit,coef=2,number = Inf)


library(dplyr)
deg <- mutate(deg,symbol=rownames(deg))
head(deg)

library(corrplot)
library(glmnet)
library(caret)
library(CBCgrps)
library(nortest)
library(tidyverse)
library(ggpubr)
library(rms)
library(pROC)
library(readxl)

rm(list = ls())  
min_max_scale = function(x){(x-min(x))/(max(x)-min(x))}
load("CD.Rdata")
data2 = data_FC_2
data2 = data2 %>% mutate_if(.predicate = is.numeric,.funs = min_max_scale)%>% as.data.frame()

set.seed(10086)


lasso = glmnet(x,y, family = "binomial",nlambda = 1000,alpha = 1)
print(lasso)
plot(lasso,xvar="lambda",label = TRUE)

lasso.cv = cv.glmnet(x,y,alpha = 1,nfolds = 10, family  = "binomial")
plot(lasso.cv)
lasso.cv$lambda.min
lasso.cv$lambda.1se
coef(lasso.cv, s ="lambda.1se")
coef(lasso.cv, s ="lambda.min")

data=data_FC_2
data3 = as.data.frame(data)
model<-glm(diagnosis~IGFBP5+WNT5A+CXCL1+MMP3,data = data3,family = binomial())
lasso_ylc <- summary(model)$coefficients
summary(model)$coefficients[1,4]
write.csv(lasso_ylc,file = "lasso.csv") 

rm(list = ls()) 

library(tidyverse)
library(glmnet)
source('msvmRFE.R')   
library(VennDiagram)
library(sigFeature)
library(e1071)
library(caret)
library(randomForest)
library(CORElearn)

load("CD.Rdata")
data=data_FC_2
class(data$diagnosis)
data$diagnosis <- as.numeric(as.character(data$diagnosis))
class(data$diagnosis)
colnames(data)[colnames(data) == "diagnosis"] <- "Type"
library(dplyr)
data <- data %>% 
  dplyr::select(Type, everything())  

input=data
svmRFE(input, k = 5, halve.above = 100)

nfold = 5
nrows = nrow(input)
folds = rep(1:nfold, len=nrows)[sample(nrows)]
folds = lapply(1:nfold, function(x) which(folds == x))
results = lapply(folds, svmRFE.wrap, input, k=5, halve.above=100)

top.features = WriteFeatures(results, input, save=F)
head(top.features)



featsweep = lapply(1:33, FeatSweep.wrap, results, input) 



load("resultFC2.RData")

no.info = min(prop.table(table(input[,1])))
errors = sapply(featsweep, function(x) ifelse(is.null(x), NA, x$error))

PlotErrors(errors, no.info=no.info) 

Plotaccuracy(1-errors,no.info=no.info) 

which.min(errors)

top<-top.features[1:which.min(errors), "FeatureName"]
top

rm(list = ls()) 
library(randomForest)
library(limma)
library(ggpubr)
set.seed(123)

load("CD.Rdata")
data=data_FC_2

class(data$diagnosis)
data$diagnosis <- as.numeric(as.character(data$diagnosis))
class(data$diagnosis)
colnames(data)[colnames(data) == "diagnosis"] <- "Type"
library(dplyr)
data <- data %>% 
  dplyr::select(Type, everything())  

group <- as.character(data$Type)
data=(data[,-1])

rf=randomForest(as.factor(group)~., data=data, ntree=500)
plot(rf, main="Random forest", lwd=2)

optionTrees=which.min(rf$err.rate[,1])
optionTrees
rf2=randomForest(as.factor(group)~., data=data, ntree=optionTrees)
plot(rf2, main="Random forest", lwd=2)

importance=importance(x=rf2)
importance=as.data.frame(importance)
importance$size=rownames(importance)
importance=importance[,c(2,1)]
names(importance)=c("Gene","importance")

af=importance[order(importance$importance,decreasing = T),]
af=af[1:20,]
af=af[1:7,]

p1=ggplot(af, aes(x=reorder(Gene, importance), y=importance, fill=importance)) +  
  geom_bar(stat="identity", width=0.7) +  
  coord_flip() +  
  scale_fill_gradient(low=ggsci::pal_npg()(2)[1], high=ggsci::pal_npg()(2)[2]) +  
  labs(x="Gene", y="Importance", title="Genes by Importance") +  
  theme_bw() +  
  theme(axis.text.x=element_text(angle=0, hjust=1), 
        axis.text.y=element_text(size=12),
        plot.title=element_text(hjust=0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())  
p1


print(p1)
dev.off()

p2=ggdotchart(af, x = "Gene", y = "importance",
              color = "importance", 
              sorting = "descending",                       
              add = "segments",                             
              add.params = list(color = "lightgray", size = 2), 
              dot.size = 6,                        
              font.label = list(color = "white", size = 9,
                                vjust = 0.5),               
              ggtheme = theme_bw()         ,               
              rotate=TRUE                                       )
p3=p2+ geom_hline(yintercept = 0, linetype = 2, color = "lightgray")+
  gradient_color(palette =c(ggsci::pal_npg()(2)[2],ggsci::pal_npg()(2)[1])      ) 

p3

print(p3)
dev.off()

rfGenes=importance[order(importance[,"importance"], decreasing = TRUE),]


rm(list = ls()) 
library(VennDiagram)


LASSO

SVM=read.csv("FC2.csv",row.names = 1)
SVM <- SVM[, 1]
SVM

RF=read.csv("3FC2.csv",row.names = 1)
selected_genes <- RF[RF$importance > 5, "Gene"]
print(selected_genes)
RF=selected_genes
RF

library(VennDiagram)
library(grid)

gene_list <- list(
  LASSO = LASSO,
  RF = RF,
  SVM = SVM
)
common_genes <- intersect(intersect(LASSO,RF),SVM)
common_genes

p1 <- venn.diagram(
  x = gene_list,
  scaled = FALSE,
  category.names = c(
    "LASSO\n(8)",
    "RF\n(11)",
    "SVM\n(12)"
  ),
  fill = c("#E59CC4", "#4DBBD4", "#FEF392"),
  cat.col = c("#E59CC4", "#4DBBD4", "#FEF392"),
  alpha = 0.5,
  col = "transparent",
  disable.logging = FALSE,
  lwd = 1.5,
  cex = 1.5,
  cat.cex = 1.3,
  cat.default.pos = "outer",
  cat.dist = 0.15,
  cat.pos = c(-120, 120, 0),
  output = FALSE,
  filename = NULL,
  height = 200,
  width = 200,
  resolution = 200,
  margin = 0.25
)

grid.newpage()
grid.draw(p1)



rocdata <- data 
roc.list = roc(diagnosis ~ IGFBP5+WNT5A+CXCL1+MMP3,
               data = rocdata)
g.list = ggroc(roc.list,alpha = 0.5, linetype = 1, size = 0.5,legacy.axes =TRUE)
g.list+theme_bw()

auc = sapply(roc.list,"[",9)
auc = as.data.frame(auc)
auc = t(auc)
auc = as.data.frame(auc)
AUC = arrange(auc,desc(V1),by_group = FALSE)

ggplot(AUC,aes(x = V1,y=reorder(rownames(AUC),V1)))+
  geom_bar(stat = "identity",fill = "#ba82a7",alpha = 1, width=.4)
AUC
write.csv(AUC,file = "AUC.csv")

up
down
second_deg_genes = c("IGFBP5","WNT5A","CXCL1","MMP3" )
save(second_deg_genes,file="Second_gene.Rdata")
save(data,file = "lasso.Rdata") 

library(corrplot)
library(glmnet)
library(caret)
library(CBCgrps)
library(nortest)
library(tidyverse)
library(ggpubr)
library(rms)
library(pROC)
library(readxl)
library(dplyr)
library(ggplot2)
library(tidyr)
library(tibble)
rm(list = ls())  

load("GSE_hebing2.Rdata")
load("Second_gene.Rdata")

exp=expr_all
up=subset(deg, change == "up", select = symbol)
up=up$symbol
up
deg_down = deg[deg$change =="down",]
down=subset(deg, change == "down", select = symbol)
down=down$symbol
down
up
down

g=second_deg_genes  
n=exp[g,]
library(pheatmap)
annotation_col=data.frame(group=Group)
rownames(annotation_col)=colnames(n) 
heatmap_plot <- pheatmap(n,show_colnames =F,show_rownames =T,
                         scale = "row",
                         cluster_cols = F,
                         annotation_col=annotation_col,
                         breaks = seq(-1,1,length.out = 100)
)                                  
heatmap_plot


g=second_deg_genes  
dat = t(exp[g,]) %>% 
  as.data.frame() %>% 
  rownames_to_column() %>% 
  mutate(group = Group)
pdat = dat%>% 
  pivot_longer(cols = 2:(ncol(dat)-1),
               names_to = "gene",
               values_to = "count")

pdat$gene = factor(pdat$gene,levels = g,ordered = T)
pdat$change = ifelse(pdat$gene %in% up,"up","down")
library(ggplot2)                  
library(paletteer)
box_plot = ggplot(pdat,aes(gene,count))+
  geom_boxplot(aes(fill = group),outlier.size = 0.5)+
  scale_fill_manual(values = c("#36B7B5","#FDBBAF"))+
  geom_jitter(size = 0.5) +
  theme_bw()+
  facet_wrap(~change,scales = "free")
box_plot


g=second_deg_genes  
library(corrplot)
M = cor(t(exp[g,]))
pheatmap(M)

my_color = rev(paletteer_d("RColorBrewer::RdYlBu"))
my_color = colorRampPalette(my_color)(10)

corrplot(M, type="upper",
         method="pie",
         order="hclust", 
         col=my_color,
         tl.col="black", 
         tl.srt=45)


mycol <- colorRampPalette(c("#06a7cd", "white", "#e74a32"), alpha = TRUE)
mycol2 <- colorRampPalette(c("#0AA1FF","white", "#F5CC16"), alpha = TRUE)

corrplot(M, method = c('square'), type = c('lower'), 
         col = mycol2(100),
         outline = 'grey',
         order = c('AOE'),
         diag = FALSE,
         tl.cex = 1.2,
         tl.col = 'black',
         addgrid.col= 'grey'
)
dev.off()


par(family = "Times") 
p <- corrplot(M, method = 'ellipse', 
              type = 'lower', 
              col = mycol(100),
              outline = 'grey',
              order = 'AOE',
              diag = TRUE,
              tl.cex = 1.3,
              tl.col = 'black',
              addCoef.col = 'black',
              number.cex = 0.75,
              cl.ratio = 0.2
)
p
dev.off()

library(caret)
library(pROC)
library(ggplot2)
library(shapviz)
library(kernelshap)
library(dplyr)
library(naivebayes)
library(kernelshap)
library(adabag)
##########
rm(list = ls())
load("GSE_hebing2.Rdata")
exp=expr_all
down=c()
up=c("IGFBP5","WNT5A","CXCL1","MMP3")
table(rownames(exp)%in%up)
table(rownames(exp)%in%down)
table(up%in%rownames(exp))
table(down%in%rownames(exp))

exp = limma::normalizeBetweenArrays(exp)
exp_1 = exp[up,]
exp_1 = exp[c(up, down), ]
exp_1 = limma::normalizeBetweenArrays(exp_1)

boxplot(exp_1 )
exp_2 = t(exp_1 )
exp_2 = as.data.frame(exp_2)

Group

exp_2 = mutate(exp_2,Group = Group)
table(exp_2$Group)
train_data = exp_2
head(train_data)
str(train_data)
summary(train_data)
names(train_data)
class(train_data$Group)
train_data$Group <- as.character(train_data$Group)
class(train_data$Group)

response_var <- "Group"
train_data$Group <- ifelse(grepl("Health", train_data$Group), "Control", "Disease")
table(train_data$Group)
Group

cv_control <- trainControl(
  method = "repeatedcv",
  number = 5,
  repeats = 1,
  savePredictions = "final",
  classProbs = TRUE,
  summaryFunction = twoClassSummary
)

set.seed(123)

if(!response_var %in% colnames(train_data)) {
  stop(paste("Response variable", response_var, "not found in training data"))
}

train_data[[response_var]] <- factor(train_data[[response_var]])
levels(train_data[[response_var]]) <- c("Control", "Disease")

formula <- as.formula(paste(response_var, "~ ."))

model_settings <- data.frame(
  AlgorithmName = c("Forest", "GradientBoosting", "SVM_Kernel", "LogisticModel", "NeighborMethod",
                    "PLSModel", "NeuralNet", "BayesMethod", "DiscriminantModel",
                    'Lasso',"AdaptiveBoosting"),
  Implementation = c("rf", "xgbTree", "svmRadial", "glm", "knn",
                     "pls", "nnet", "nb", "lda",'glmnet',
                     "AdaBoost.M1")
)

modelContainer <- list()
AUCresults <- c()
ROCcurves <- list()

total_start_time <- Sys.time()
cat("===== Starting Machine Learning Model Training =====", "\n")
cat("Total models to train:", nrow(model_settings), "\n")

model_times <- list()

for (idx in seq_len(nrow(model_settings))) {
  model_start_time <- Sys.time()
  
  algoName <- model_settings$AlgorithmName[idx]
  algoImpl <- model_settings$Implementation[idx]
  
  cat("\n===== Training Model ", idx, "/", nrow(model_settings), ": ", 
      algoName, " (", algoImpl, ") =====", "\n")
  
  if (algoName == "BayesMethod") {
    cat("Using naivebayes package for Bayesian model\n")
    
    nb_start_time <- Sys.time()
    
    target_var <- all.vars(formula)[1]
    train_data[[target_var]] <- factor(train_data[[target_var]])
    
    k <- 5
    set.seed(123)
    folds <- createFolds(train_data[[target_var]], k = k)
    
    all_preds <- data.frame(
      obs = train_data[[target_var]],
      rowIndex = seq_len(nrow(train_data)),
      Disease = NA
    )
    
    cat("  Performing cross-validation...\n")
    for (i in 1:k) {
      cat("    * Processing fold", i, "/", k, "\n")
      
      train_idx <- unlist(folds[-i])
      valid_idx <- folds[[i]]
      
      nb_model <- naive_bayes(
        formula, 
        data = train_data[train_idx, ],
        usekernel = TRUE,
        laplace = 1
      )
      
      pred_probs <- predict(nb_model, newdata = train_data[valid_idx, ], type = "prob")
      all_preds$Disease[valid_idx] <- pred_probs[, "Disease"]
    }
    
    cat("  Training final Bayesian model\n")
    final_model <- naive_bayes(
      formula, 
      data = train_data,
      usekernel = TRUE,
      laplace = 1
    )
    
    model_time <- difftime(Sys.time(), nb_start_time, units = "mins")
    model_minutes <- round(as.numeric(model_time), 1)
    
    trainedModel <- list(
      method = "naivebayes",
      model = final_model,
      pred = all_preds,
      bestTune = data.frame(usekernel = TRUE, laplace = 1),
      metric = "ROC",
      results = data.frame(ROC = NA),
      time = model_minutes
    )
    class(trainedModel) <- "train"
    
    cat("Bayesian model completed! Time elapsed:", model_minutes, "minutes\n")
    
  } 
  else if (algoName == "SVM_Kernel") {
    trainedModel <- caret::train(formula, data = train_data, method = algoImpl, 
                                 prob.model = TRUE, trControl = cv_control,
                                 metric = "ROC", tuneLength = 5)
  } else if (algoName == "GradientBoosting") {
    trainedModel <- caret::train(formula, data = train_data, method = algoImpl, 
                                 trControl = cv_control, metric = "ROC",
                                 tuneGrid = expand.grid(
                                   nrounds = c(50, 100),
                                   max_depth = c(3, 5),
                                   eta = c(0.1, 0.3),
                                   gamma = 0,
                                   colsample_bytree = 0.7,
                                   min_child_weight = 1,
                                   subsample = 0.7
                                 ))
  } else {
    trainedModel <- caret::train(formula, data = train_data, method = algoImpl, 
                                 trControl = cv_control, metric = "ROC", tuneLength = 5)
  }
  
  if (algoName != "BayesMethod") {
    model_time <- difftime(Sys.time(), model_start_time, units = "mins")
    model_minutes <- round(as.numeric(model_time), 1)
  } else {
    model_minutes <- trainedModel$time
  }
  
  model_times[[algoName]] <- model_minutes
  cat("Training completed! Time elapsed:", model_minutes, "minutes", "\n")
  
  modelContainer[[algoName]] <- list(
    model = trainedModel, 
    name = algoName,
    impl = algoImpl,
    time = model_minutes
  )
  
  if (algoName == "BayesMethod") {
    predProbsBest <- trainedModel$pred
  } else {
    predProbs <- trainedModel$pred
    bestTune <- trainedModel$bestTune
    
    predProbsBest <- predProbs %>%
      semi_join(bestTune, by = names(bestTune)) %>%
      arrange(rowIndex)
  }
  
  roc_data <- roc(predProbsBest$obs, predProbsBest$Disease, levels = c("Control", "Disease"))
  
  AUCresults <- c(AUCresults, paste0(algoName, ": ", sprintf("%.03f", roc_data$auc)))
  ROCcurves[[algoName]] <- roc_data
  
  cat("Training set AUC: ", sprintf("%.03f", roc_data$auc), "\n")
  
  if (idx < nrow(model_settings)) {
    elapsed_total <- difftime(Sys.time(), total_start_time, units = "mins")
    avg_time_per_model <- as.numeric(elapsed_total) / idx
    remaining_models <- nrow(model_settings) - idx
    estimated_remaining <- round(avg_time_per_model * remaining_models, 1)
    
    cat("\n----- Progress Report -----", "\n")
    cat("Elapsed time: ", round(as.numeric(elapsed_total), 1), "minutes", "\n")
    cat("Average time per model: ", round(avg_time_per_model, 1), "minutes", "\n")
    cat("Remaining models: ", remaining_models, "\n")
    cat("Estimated remaining time: ", estimated_remaining, "minutes", "\n")
    cat("Estimated completion time: ", 
        format(Sys.time() + estimated_remaining * 60, "%Y-%m-%d %H:%M:%S"), "\n")
    cat("--------------------------", "\n\n")
  }
}

total_time <- difftime(Sys.time(), total_start_time, units = "mins")
total_minutes <- round(as.numeric(total_time), 1)
cat("\n===== All models training completed! =====", "\n")
cat("Total time elapsed: ", total_minutes, "minutes (approx ", round(total_minutes/60, 1), "hours)", "\n")
cat("Completion time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")

cat("\n===== Model Training Time Statistics =====", "\n")
for (model in names(model_times)) {
  cat(sprintf("%-20s: %5.1f minutes\n", model, model_times[[model]]))
}
cat("----------------------------------------", "\n")
cat("Shortest time: ", round(min(unlist(model_times)), 1), "minutes (", 
    names(which.min(model_times)), ")", "\n")
cat("Longest time: ", round(max(unlist(model_times)), 1), "minutes (", 
    names(which.max(model_times)), ")", "\n")
cat("Average time: ", round(mean(unlist(model_times)), 1), "minutes", "\n")

pdf("1_ROC_Comparison_TrainingSet.pdf", width=7, height=7)
colors <- rainbow(length(ROCcurves))
plot(ROCcurves[[1]], col = colors[1], lwd = 2, 
     xlab = "False Positive Rate (1 - Specificity)", 
     ylab = "True Positive Rate (Sensitivity)", 
     main = "ROC Curve Comparison (Training Set, CV)")
abline(a=0, b=1, lty=3, col="gray")

for (i in 2:length(ROCcurves)) {
  plot(ROCcurves[[i]], add=TRUE, col=colors[i], lwd=2)
}
legend("bottomright", legend=AUCresults, col=colors, lwd=2, cex=0.8)
dev.off()

model_performance <- sapply(ROCcurves, function(x) x$auc)
best_algo_name <- names(which.max(model_performance))
best_model_info <- modelContainer[[best_algo_name]]
best_model <- best_model_info$model
best_model_impl <- best_model_info$impl

cat("Best model:", best_algo_name, "(", best_model_impl, ")", 
    "AUC:", max(model_performance), "\n")

cat("\n===== Starting SHAP Interpretability Analysis =====\n")
cat("Best model:", best_algo_name, "(", best_model_impl, ")\n")

best_model_impl <- "pls"

if (best_model_impl == "naivebayes") {
  pred_fun <- function(object, newdata) {
    pred_probs <- predict(object, newdata = newdata, type = "prob")
    return(pred_probs[, "Disease"])
  }
  
  X_train <- train_data %>% 
    dplyr::select(-all_of(response_var)) %>%
    as.data.frame()
  
  shap_values <- kernelshap(
    best_model, 
    X = X_train,
    pred_fun = pred_fun,
    bg_X = X_train[1:min(50, nrow(X_train)), ]
  )
  
} else if (best_model_impl == "AdaBoost.M1") {
  cat("Special handling for AdaBoost.M1 model, please wait\n")
  
  X_train <- train_data %>% 
    dplyr::select(-all_of(response_var)) %>%
    as.data.frame()
  
  final_model <- caret::train(
    formula, 
    train_data,
    method = "AdaBoost.M1",
    trControl = cv_control
  )
  
  pred_fun <- function(object, newdata) {
    p <- predict(object, newdata = newdata, type = "prob")
    
    if (is.matrix(p)) {
      if ("Disease" %in% colnames(p)) {
        return(p[, "Disease"])
      } else {
        return(p[, 2])
      }
    } else {
      if ("Disease" %in% names(p)) {
        return(p$Disease)
      } else if ("Disease" %in% names(p[[1]])) {
        return(sapply(p, function(x) x[["Disease"]]))
      } else {
        return(sapply(p, function(x) x[[2]]))
      }
    }
  }
  
  shap_values <- kernelshap(
    final_model, 
    X = X_train,
    pred_fun = pred_fun,
    bg_X = X_train[1:min(50, nrow(X_train)), ]
  )
  
} else {
  if (best_model_impl == "xgbTree") {
    final_model <- caret::train(
      formula, 
      train_data,
      method = best_model_impl
    )
  } else {
    final_model <- caret::train(
      formula, 
      train_data,
      method = best_model_impl,
      trControl = trainControl(
        method = "none",
        classProbs = TRUE
      )
    )
  }
  
  X_train <- train_data %>% 
    dplyr::select(-all_of(response_var)) %>%
    as.data.frame()
  
  pred_fun <- function(object, newdata) {
    p <- predict(object, newdata = newdata, type = "prob")
    if ("Disease" %in% colnames(p)) {
      return(p[["Disease"]])
    } else {
      return(p[[2]])
    }
  }
  
  shap_values <- kernelshap(
    final_model, 
    X = X_train,
    pred_fun = pred_fun,
    bg_X = X_train[1:min(50, nrow(X_train)), ]
  )
}

shap_vis <- shapviz(shap_values, X = X_train)

feature_importance <- colMeans(abs(shap_values$S))
sorted_features <- names(sort(feature_importance, decreasing = TRUE))

visualization_theme <- theme_minimal() + 
  theme(plot.title = element_text(face = "bold", size = 14),
        axis.title = element_text(size = 12))

pdf("2_SHAP_Feature_Importance_Barplot.pdf", width=8, height=6)
sv_importance(shap_vis, kind="bar", show_numbers=TRUE) +
  visualization_theme +
  labs(title = "Feature Importance (Mean Absolute SHAP)",
       subtitle = "Average impact magnitude of each feature on model predictions",
       x = "Mean |SHAP value|", y = "Feature",
       caption = "Bar height indicates feature importance, with value showing mean absolute SHAP")
dev.off()

pdf("3_SHAP_BeeSwarm_Plot.pdf", width=9, height=7)
sv_importance(shap_vis, kind="bee", show_numbers=TRUE) +
  visualization_theme +
  labs(title = "SHAP Value Distribution (Bee Swarm)",
       subtitle = "Each point represents one sample, color indicates feature value",
       x = "SHAP value (impact on model output)",
       y = "Feature",
       caption = "Red: high feature values | Blue: low feature values | Horizontal spread: direction of effect")
dev.off()

pdf("4_SHAP_Feature_Dependence.pdf", width=10, height=8)
sv_dependence(shap_vis, sorted_features[1:2]) +
  visualization_theme
dev.off()

pdf("5_SHAP_Sample_Waterfall.pdf", width=9, height=6)
sv_waterfall(shap_vis, row_id=30) +
  labs(title = "Prediction Breakdown (Waterfall Plot)",
       subtitle = "Cumulative contribution of features to final prediction",
       caption = "E[f(x)] = base value | f(x) = model output\nBar length: feature contribution | Direction: sign of effect")
dev.off()

pdf("6_SHAP_Force_Plot.pdf", width=10, height=6)
sv_force(shap_vis, row_id=7) +
  labs(title = "Feature Contributions (Force Plot)",
       subtitle = "Visual forces pushing prediction from base value to output")
dev.off()

cat("\n===== SHAP analysis completed! Results saved as PDF files =====")


rm(list = ls())
library(GEOquery)
gse_number = "GSE16879"
eSet <- getGEO(gse_number, 
               destdir = '.', 
               getGPL = F)
class(eSet)
length(eSet)
eSet = eSet[[1]]
exp <- exprs(eSet)
exp[1:4,1:4]
exp = log2(exp+1)
exp=limma::normalizeBetweenArrays(exp)
boxplot(exp)
pd <- pData(eSet)
p = identical(rownames(pd),colnames(exp));p
if(!p) exp = exp[,match(rownames(pd),colnames(exp))]
gpl_number <- eSet@annotation
save(gse_number,pd,exp,gpl_number,file = "GSE16879step1output.Rdata")

library(tinyarray)
find_anno(gpl_number)
ids <- AnnoProbe::idmap('GPL570')
head(ids)
View(ids)
View(exp)
exp1=as.data.frame(exp)
View(exp1)
exp1$probe_id <- rownames(exp1)
exp1 <- exp1[, c("probe_id", setdiff(names(exp1), "probe_id"))]
rownames(exp1) <- NULL
View(exp1)

library(dplyr)
exp1 <- inner_join(exp1,ids,by="probe_id")
head(exp1)
nrow(exp1)
View(exp1)
exp1 = exp1[!duplicated(exp1$symbol),]
rownames(exp1) <- exp1$symbol
exp1=exp1[,-1]
exp1=exp1[,-length(exp1)]
View(exp1)
save(exp1,ids,gse_number,file = "GSE16879step3output.Rdata")

rm(list = ls())  
load(file = "GSE16879step1output.Rdata")
head(pd)
pd2<- pd%>%filter(`disease:ch1`%in% c("CD","Control"))
save(gse_number,pd2,exp,gpl_number,file = "GSE16879step2output.Rdata")

rm(list = ls())  
load(file = "GSE16879step2output.Rdata")
load(file = "GSE16879step3output.Rdata")
common_samples <- intersect(colnames(exp1), rownames(pd2))
exp1_filtered <- exp1[, common_samples, drop = FALSE]
pd_filtered <- pd2[common_samples, , drop = FALSE]
View(exp1_filtered)
exp=exp1_filtered
save(gse_number,pd2,exp,gpl_number,file = "GSE16879step4output.Rdata")

rm(list = ls())  
load(file = "GSE16879step4output.Rdata")
library(stringr)
library(dplyr)
head(pd2)
Group=ifelse(str_detect(pd2$`disease:ch1`,"CD"),
             "CD",
             "Control")
Group
Group = factor(Group,
               levels = c("Control","CD"))
Group

aa = data.frame(colname = colnames(exp),Group = Group)
a1 = aa[aa$Group=="CD",]
a2 = aa[aa$Group!="CD",]
a3 = rbind(a1,a2)
exp = exp[,colnames(exp)%in% a3$colname]
p = identical(a3$colname,colnames(exp));p
if(!p) exp = exp[,match(a3$colname,colnames(exp))]
Group =a3$Group
Group = factor(Group,
               levels = c("Control","CD"))
Group
save(Group,gse_number,pd2,exp,gpl_number,file = "GSE16879step5output.Rdata")

rm(list = ls()) 
load(file = "GSE16879step5output.Rdata") 
second_deg_genes=c("IGFBP5","WNT5A","CXCL1","MMP3")
exp_CS = exp[second_deg_genes,]
save(exp_CS,file = "exp_mydata.Rdata")
Group
pd=pd2
table(pd$`disease:ch1`)
pdcon = pd[pd$`disease:ch1`=="Control",]
pdIFX = pd[pd$`disease:ch1`=="CD",]

pdIFX_W4_6 = pdIFX[pdIFX$`before or after first infliximab treatment:ch1`== "After first infliximab treatment",]
pdIFX_R = pdIFX_W4_6[pdIFX_W4_6$`response to infliximab:ch1`== "Yes",]
pdIFX_NR = pdIFX_W4_6[pdIFX_W4_6$`response to infliximab:ch1`== "No",]
pdIFX_W0 = pdIFX[pdIFX$`before or after first infliximab treatment:ch1`== "Before first infliximab treatment",]

pd = rbind(pdcon,pdIFX_W0,pdIFX_NR,pdIFX_R )
Group = rep(c("Control","IFX_CD_Pre_therapy","W4-6_NR_IFX","W4-6_R_IFX"),
            times = c(12,37,17,19))
Group
load("exp_mydata.Rdata")
exp = exp_CS
exp = exp[,colnames(exp)%in%rownames(pd)]
p = identical(rownames(pd),colnames(exp));p
if(!p) exp = exp[,match(rownames(pd),colnames(exp))]
p = identical(rownames(pd),colnames(exp));p
exp = t(exp)
library(dplyr)
exp1 =as.data.frame(exp)
exp1 = mutate(exp1,Group = Group)

library(ggpubr)
library(reshape2)
library(ggsci)
c("Control","IFX_CD_Pre_therapy","W4-6_NR_IFX","W4-6_R_IFX")
comparisons <- list(c("Control", "IFX_CD_Pre_therapy"),
                    c("Control", "W4-6_NR_IFX"), 
                    c("Control","W4-6_R_IFX"),
                    c("IFX_CD_Pre_therapy", "W4-6_NR_IFX"),
                    c("IFX_CD_Pre_therapy", "W4-6_R_IFX"), 
                    c("W4-6_NR_IFX","W4-6_R_IFX"))
colnames(exp1)

p1<-ggplot(exp1, aes(Group, MMP3, fill = Group)) + 
  geom_violin()+
  geom_boxplot(width = 0.2) + 
  scale_fill_jco() +
  geom_jitter(shape = 16, size = 1, position = position_jitter(0.2)) + 
  geom_signif(comparisons = comparisons, 
              map_signif_level = F, 
              textsize =3, 
              test = t.test, 
              step_increase = 0.2) + 
  guides(fill = F) + xlab(NULL) +
  theme_classic()
p1

pd = rbind(pdIFX_NR,pdIFX_R)
Group = rep(c("0","1"),
            times = c(17,19))
load("exp_mydata.Rdata")
exp = exp_CS
exp = exp[,colnames(exp)%in%rownames(pd)]
p = identical(rownames(pd),colnames(exp));p
if(!p) exp = exp[,match(rownames(pd),colnames(exp))]
p = identical(rownames(pd),colnames(exp));p
exp = t(exp)
library(dplyr)
exp1 =as.data.frame(exp)
exp1 = mutate(exp1,Respond = Group)
library(pROC)
data <-as.data.frame(exp1)
data$Respond = as.factor(data$Respond)
rocdata <- data 
colnames(exp1)

roc.list = roc(Respond ~ CXCL1+IGFBP5+WNT5A+MMP3,
               data = rocdata)
g.list = ggroc(roc.list,alpha = 0.5, linetype = 1, size = 1,legacy.axes =TRUE)
P0=g.list+theme_bw()
P0
ggsave("9ROC for IFX1.tiff", 
       plot = P0,
       width = 8, height = 6, 
       dpi = 600)  

auc = sapply(roc.list,"[",9)
auc = as.data.frame(auc)
auc = t(auc)
auc = as.data.frame(auc)
AUC = arrange(auc,desc(V1),by_group = FALSE)

P1=ggplot(AUC,aes(x = V1,y=reorder(rownames(AUC),V1)))+
  geom_bar(stat = "identity",fill = "#ba82a7",alpha = 1, width=.4)
AUC
P1
ggsave("9AUC for IFX.tiff", 
       plot = P1,
       width = 8, height = 5, 
       dpi = 600)  
write.csv(AUC,file = "AUC_IFX.csv")

pd = pdIFX_W0
pdIFX_W0$`study individual number:ch1`%in%pdIFX_NR$`study individual number:ch1`

pdIFX_W0 <- mutate(pdIFX_W0,respond = ifelse(pdIFX_W0$`study individual number:ch1`%in%pdIFX_NR$`study individual number:ch1`,
                                             "0","1"))
pd = pdIFX_W0
Group = pdIFX_W0$respond
load("exp_mydata.Rdata")
exp = exp_CS
exp = exp[,colnames(exp)%in%rownames(pd)]
p = identical(rownames(pd),colnames(exp));p
if(!p) exp = exp[,match(rownames(pd),colnames(exp))]
exp = t(exp)
library(dplyr)
exp1 =as.data.frame(exp)
exp1 = mutate(exp1,respond = Group)
exp1 = mutate(exp1,Time = rep(4,23))

k1 = exp1$TWIST1 > median(exp1$TWIST1)
exp2 <- mutate(exp1,change = ifelse(k1,"up","down"))
colnames(exp2)
library(survival)
library(survminer)
data=exp2
group = data$change
exp1$respond = as.factor(exp1$respond)
fit <- survfit(Surv(Time, respond)~group, data=exp1)
colnames(exp1)
exp1$respond =as.numeric(exp1$respond)
ggsurvplot(fit, 
           data = exp1,     
           pval=TRUE,         
           pval.method=TRUE,  
           palette = "lancet",
           risk.table = TRUE, 
           conf.int = TRUE)  

library(dplyr)
library(stringr)
pd1 = pdvdz_W0
load("exp_mydata.Rdata")
exp1 = exp_CS
exp1 = exp1[,colnames(exp1)%in%rownames(pd1)]
p = identical(rownames(pd1),colnames(exp1));p
if(!p) exp1 = exp1[,match(rownames(pd1),colnames(exp1))]
exp1 = t(exp1)
exp1 = as.data.frame(exp1)

pd2 = pdvdz_R
exp2 = exp_CS
exp2 = exp2[,colnames(exp2)%in%rownames(pd2)]
p = identical(rownames(pd2),colnames(exp2));p
if(!p) exp2 = exp2[,match(rownames(pd2),colnames(exp2))]
exp2 = t(exp2)
Time2 = str_remove(pd2$`week (w):ch1`,"W")

pd3 = pdvdz_NR
exp3 = exp_CS
exp3 = exp3[,colnames(exp3)%in%rownames(pd3)]
p = identical(rownames(pd3),colnames(exp3));p
if(!p) exp3 = exp3[,match(rownames(pd3),colnames(exp3))]
exp3 = t(exp3)
Time3 = str_remove(pd3$`week (w):ch1`,"W")

exp = rbind(exp2,exp3)
Time = c(Time2,Time3)
Group = rep(c("0","1"),
            times = c(19,47))
exp = as.data.frame(exp)
exp = mutate(exp,Time=Time)
exp = mutate(exp,respond=Group)
exp = as.matrix(exp)
exp = as.data.frame(exp)

exp$CXCL1 = as.numeric(exp$CXCL1)
k1 = exp$CXCL1 > mean(exp1$CXCL1)
exp_t <- mutate(exp,change = ifelse(k1,"Yes","No"))
library(survival)
library(survminer)
group = exp_t$change
exp_t$Time = as.numeric(exp_t$Time)
exp_t$respond = as.numeric(exp_t$respond)
fit <- survfit(Surv(Time, respond)~group, data=exp_t)
p1=ggsurvplot(fit, 
              data = exp_t,     
              pval=TRUE,         
              pval.method=TRUE,  
              palette = "lancet",
              risk.table = TRUE, 
              conf.int = TRUE,
              legend.title = "CXCL1",
              ylab="VDZ response probability",
              xlab="Time(weeks)")  
p1

exp$IFI16= as.numeric(exp$IFI16)
k1 = exp$IFI16 < median(exp1$IFI16)
exp_t <- mutate(exp,change = ifelse(k1,"Yes","No"))
library(survival)
library(survminer)
group = exp_t$change
exp_t$Time = as.numeric(exp_t$Time)
exp_t$respond = as.numeric(exp_t$respond)
fit <- survfit(Surv(Time, respond)~group, data=exp_t)
ggsurvplot(fit, 
           data = exp_t,     
           pval=TRUE,         
           pval.method=TRUE,  
           palette = "lancet",
           risk.table = TRUE, 
           conf.int = TRUE,
           legend.title = "IFI16",
           ylab="VDZ response probability",
           xlab="Time(weeks)")  

exp$IFNG = as.numeric(exp$IFNG)
k1 = exp$IFNG < mean(exp1$IFNG)
exp_t <- mutate(exp,change = ifelse(k1,"Yes","No"))
library(survival)
library(survminer)
group = exp_t$change
exp_t$Time = as.numeric(exp_t$Time)
exp_t$respond = as.numeric(exp_t$respond)
fit <- survfit(Surv(Time, respond)~group, data=exp_t)
ggsurvplot(fit, 
           data = exp_t,     
           pval=TRUE,         
           pval.method=TRUE,  
           palette = "lancet",
           risk.table = TRUE, 
           conf.int = TRUE,
           legend.title = "IFNG",
           ylab="VDZ response probability",
           xlab="Time(weeks)")  

exp$PPARG = as.numeric(exp$PPARG)
k1 = exp$PPARG > mean(exp1$PPARG)
exp_t <- mutate(exp,change = ifelse(k1,"Yes","No"))
library(survival)
library(survminer)
group = exp_t$change
exp_t$Time = as.numeric(exp_t$Time)
exp_t$respond = as.numeric(exp_t$respond)
fit <- survfit(Surv(Time, respond)~group, data=exp_t)
ggsurvplot(fit, 
           data = exp_t,     
           pval=TRUE,         
           pval.method=TRUE,  
           palette = "lancet",
           risk.table = TRUE, 
           conf.int = TRUE,
           legend.title = "PPARG",
           ylab="VDZ response probability",
           xlab="Time(weeks)")  

library(ConsensusClusterPlus)
library(limma)

data=exp_CS
data=as.matrix(data)
getwd()

maxK=9
{
  result <-  ConsensusClusterPlus(data, maxK = maxK,reps = 1000,   
                                  pItem = 0.8,   
                                  pFeature = 1,
                                  clusterAlg = "km", 
                                  distance="euclidean",  
                                  title="",
                                  innerLinkage="complete",  
                                  plot="pdf",   
                                  seed = 123) 
  
}

{
  icl <- calcICL(result, 
                 title = "",
                 plot = "png")
}

Num=2      
{
  cluster=result[[Num]][["consensusClass"]]
  
  write.csv(cluster,"cluster.csv")
}

rrrtt = read.table("cluster.csv")
rrrtt$V1 %in% rownames(exp)

p = identical(rownames(exp),rrrtt$V1);p

rrrtt1 = rrrtt[match(rownames(exp),rrrtt$V1),]
exp = mutate(exp,cu =rrrtt1$V2 )

k1 = exp$cu ==",2"
exp_t <- mutate(exp,change = ifelse(k1,"Low risk","High risk"))

group = exp_t$change
exp_t$Time = as.numeric(exp_t$Time)
exp_t$respond = as.numeric(exp_t$respond)
fit <- survfit(Surv(Time, respond)~group, data=exp_t)

ggsurvplot(fit, 
           data = exp_t,     
           pval=TRUE,         
           pval.method=TRUE,  
           palette = "lancet",
           risk.table = TRUE, 
           conf.int = TRUE,
           legend.title = " ",
           ylab="VDZ response probability",
           xlab="Time(weeks)")  

rm(list = ls())

library(rms)
library(regplot)
library(ggplot2)

load("CD.test.Rdata")
data = data_FC_2
colnames(data)

set.seed(12)
train_id = sample(1:nrow(data), 0.70*nrow(data))
train = data[train_id,]
test = data[-train_id,]
write.csv(train, file = "train.csv")
write.csv(test, file = "test.csv")

mydata <- train
attach(mydata)
dd <- datadist(mydata)
options(datadist = "dd")

library(rms)
library(regplot)
library(ggplot2)

fit1 <- lrm(diagnosis ~ IGFBP5+WNT5A+CXCL1+MMP3, data = mydata, x = T, y = T)

#pdf("5nomogram_plot.pdf", width = 8, height = 8)
nom1 = regplot(fit1,
               observation = data[10,],
               center = TRUE,
               title = "Nomogram",
               points = TRUE,
               odds = FALSE,
               showP = F,
               rank = "sd",
               clickable = F)

dev.off()

gd <- predict(fit1, newdata = train,
              se.fit = FALSE,
              dispersion = NULL,
              terms = NULL,
              na.action = na.pass)

gd2 <- predict(fit1, newdata = test,
               se.fit = FALSE,
               dispersion = NULL,
               terms = NULL,
               na.action = na.pass)

library(pROC)
library(ggplot2)

roc.list <- roc(train$diagnosis, gd)
roc.list

library(cowplot)
library(survminer)

g.list <- ggroc(roc.list,
                alpha = 1,
                size = 0.8,
                legacy.axes = TRUE,
                color = "red")

g.list + theme_classic2() + ggtitle("train") + annotate(geom = "segment", x = 0, y = 0, xend = 1, yend = 1) +
  annotate(geom = "text", x = 0.7, y = 0.3, 
           label = paste("AUC =0.9836"), 
           size = 4, color = "black")

ggsave("5ROCtrain_curve.png", width = 8, height = 6, dpi = 300)

library(corrplot)
library(glmnet)
library(caret)
library(CBCgrps)
library(nortest)
library(tidyverse)
library(ggpubr)
library(rms)
library(pROC)
library(readxl)
library(dplyr)
library(ggplot2)
library(tidyr)
library(tibble)

roc.list <- roc(test$diagnosis, gd2)
roc.list

g.list <- ggroc(roc.list, alpha = 1, size = 0.8, legacy.axes = TRUE,
                color = "red")

g.list + theme_classic2() + ggtitle("test") + annotate(geom = "segment", x = 0, y = 0, xend = 1, yend = 1) +
  annotate(geom = "text", x = 0.7, y = 0.3, 
           label = paste("AUC =0.995"), 
           size = 4, color = "black")

ggsave("5ROCtest_curve.png", width = 8, height = 6, dpi = 300)

ca11 <- calibrate(fit1,
                  cmethod = "hare",
                  method = "boot",
                  B = 1000,
                  xlab = "Nomogram Predicted Survial",
                  ylab = "Actual Survial")


plot(ca11, xlim = c(0, 1.0), ylim = c(0, 1.0),
     xlab = "Nomogram Predicted",
     ylab = "Actual",
     axes = TRUE)

rm(list = ls())

load("CD.test.Rdata")
data = data_FC_2
colnames(data)
class(data)

data2 = data
data2$diagnosis = as.factor(data2$diagnosis)
data2$diagnosis = as.numeric(data2$diagnosis)
data2$diagnosis = (data2$diagnosis - 1)

str(data2)
summary(data2)

formula3 <- as.formula(diagnosis ~ IGFBP5+WNT5A+CXCL1+MMP3)

library(rmda)

#data2 = as.data.frame(data2)
#data2 $CDAI = as.factor(data2 $CDAI)
#str(data2)

model_3 <- decision_curve(formula3, data = data2, family = binomial(link = "logit"),
                          thresholds = seq(0, 1, by = 0.01),
                          confidence.intervals = 0.95, study.design = "case-control",
                          population.prevalence = 0.7)


plot_decision_curve(model_3,
                    curve.names = c("model"),
                    xlim = c(0, 1), ylim = c(0, 1),
                    cost.benefit.axis = F,
                    col = c("red"),
                    confidence.intervals = T,
                    standardize = F)
dev.off()


plot_clinical_impact(model_3,
                     population.size = 1000,
                     cost.benefit.axis = T,
                     ylim = c(600, 1000),
                     n.cost.benefits = 8,
                     col = c("red", "blue"),
                     confidence.intervals = F)

# 加载必要的包
library(rhdf5)
library(Matrix)

# 设置路径
input_dir <- "filtered_processed_data"  # 替换为包含样本文件夹的父目录
output_dir <- "GSE282122_filtered_processed_data"  # 替换为输出目录

# 创建输出目录（如果不存在）
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# 获取所有样本文件夹
sample_folders <- list.dirs(input_dir, full.names = TRUE, recursive = FALSE)

# 遍历每个样本文件夹
for (folder in sample_folders) {
  # 获取样本ID（文件夹名称）
  sample_id <- basename(folder)
  
  # 原始h5文件路径
  original_file <- file.path(folder, "filtered_feature_bc_matrix.h5")
  
  # 检查文件是否存在
  if (file.exists(original_file)) {
    # 新文件名（使用样本ID）
    new_file <- file.path(output_dir, paste0(sample_id, ".h5"))
    
    # 复制并重命名文件
    file.copy(from = original_file, to = new_file)
    
    cat("已复制:", sample_id, "\n")
  } else {
    cat("警告: 文件不存在 -", original_file, "\n")
  }
}

cat("\n完成! 所有文件已复制到:", output_dir)
########################################3
library(readxl)

data <- read_excel("数据来源.xlsx")
colnames(data)
#sample_id Remission
# 设置工作目录（包含h5文件的文件夹）
h5_dir <- "GSE282122"

# 获取所有h5文件路径
all_h5_files <- list.files(path = h5_dir, 
                           pattern = "\\.h5$", 
                           full.names = TRUE)

# 提取文件名（不含扩展名）作为样本ID
file_samples <- tools::file_path_sans_ext(basename(all_h5_files))



# 筛选出匹配的h5文件路径
matched_files <- all_h5_files[file_samples %in% data$sample_id]

# 打印结果
cat("找到", length(matched_files), "个匹配的h5文件:\n")
print(matched_files)

# 如果需要将这些文件复制到新位置
output_dir <- "selected_h5_files"
if (!dir.exists(output_dir)) dir.create(output_dir)

# 复制匹配的文件到新目录
file.copy(from = matched_files, to = file.path(output_dir, basename(matched_files)))

cat("\n已将匹配的文件复制到:", output_dir)

rm(list = ls())
gc()

library(WGCNA)
library(FactoMineR)
library(factoextra)
library(tidyverse)
library(data.table)
library(caret)
library(limma)
library(clusterProfiler)
library(org.Hs.eg.db)
library(pheatmap)
library(ggthemes)
library(enrichplot)
library(ggraph)
library(ggprism)
library(officer)
library(rvg)


enableWGCNAThreads(nThreads = 1)


load("GSE_hebing2.Rdata")
target_genes <- c("IGFBP5", "WNT5A", "CXCL1", "MMP3")


clinic <- t(expr_all[target_genes, ])
save(clinic, file = "clinic.Rdata")

exp <- expr_all[!rownames(expr_all) %in% target_genes, ]
exp <- limma::normalizeBetweenArrays(exp)


datExpr0 <- data.frame(t(exp))
colnames(datExpr0) <- rownames(exp)
rownames(datExpr0) <- colnames(exp)

m.vars <- apply(datExpr0, 2, var)
expro.upper <- datExpr0[, which(m.vars > quantile(m.vars, probs = 0.75))]
datExpr1 <- data.matrix(expro.upper)



gsg <- goodSamplesGenes(datExpr1, verbose = 3)
if (!gsg$allOK) {
  if (sum(!gsg$goodGenes) > 0) {
    printFlush(paste("Removing genes:", paste(names(datExpr0)[!gsg$goodGenes], collapse = ", ")))
  }
  if (sum(!gsg$goodSamples) > 0) {
    printFlush(paste("Removing samples:", paste(rownames(datExpr1)[!gsg$goodSamples], collapse = ", ")))
  }
  datExpr1 <- datExpr1[gsg$goodSamples, gsg$goodGenes]
}


pdf("1_sample_clustering.pdf", width = 12, height = 6)
sampleTree <- hclust(dist(datExpr1), method = "average")
par(cex = 0.7, mar = c(0, 4, 2, 0))
plot(sampleTree, main = "Sample Clustering to Detect Outliers", 
     sub = "", xlab = "", cex.lab = 1.5, cex.axis = 1.5, cex.main = 2)

abline(h = 100, col = "red", lwd = 2)
dev.off()

clust <- cutreeStatic(sampleTree, cutHeight = 100, minSize = 10)
keepSamples <- (clust == 1)
datExpr <- datExpr1[keepSamples, ]
nGenes <- ncol(datExpr)
nSamples <- nrow(datExpr)


dat.pca <- PCA(datExpr, graph = FALSE)
pca <- fviz_pca_ind(dat.pca,
                    title = "Sample PCA",
                    legend.title = "Groups",
                    geom.ind = "point",
                    pointsize = 2,
                    repel = TRUE,
                    col.ind = Group[keepSamples],
                    axes.linetype = NA,
                    mean.point = TRUE) +
  theme_classic() +
  theme(legend.position = "right",
        legend.background = element_rect(fill = "white", color = "gray"),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12, face = "bold")) +
  coord_fixed(ratio = 1)
ggsave("2_sample_pca.pdf", plot = pca, width = 8, height = 8, dpi = 300)

save(nGenes, nSamples, datExpr, Group, file = "step1_input.Rdata")


load("step1_input.Rdata")


powers <- c(c(1:10), seq(from = 12, to = 20, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)

pdf("3_soft_threshold.pdf", width = 10, height = 5)
par(mfrow = c(1, 2))
cex1 <- 0.9

plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit, signed R^2",
     type = "n", main = "Scale Independence") +
  text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
       labels = powers, cex = cex1, col = "red") +
  abline(h = 0.8, col = "red", lwd = 2)

plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = "Mean Connectivity") +
  text(sft$fitIndices[, 1], sft$fitIndices[, 5],
       labels = powers, cex = cex1, col = "red")
dev.off()


power <- sft$powerEstimate
if (is.na(power)) {
  type <- "unsigned"
  power <- ifelse(nSamples < 20, ifelse(type == "unsigned", 9, 18),
                  ifelse(nSamples < 30, ifelse(type == "unsigned", 8, 16),
                         ifelse(nSamples < 40, ifelse(type == "unsigned", 7, 14),
                                ifelse(type == "unsigned", 6, 12))))
}
save(sft, power, file = "step2_power.Rdata")


net <- blockwiseModules(datExpr, power = power,
                        TOMType = "unsigned", minModuleSize = 30,
                        reassignThreshold = 0, mergeCutHeight = 0.25,
                        numericLabels = TRUE, pamRespectsDendro = FALSE,
                        saveTOMs = TRUE, saveTOMFileBase = "TOM_matrix",
                        verbose = 3)


moduleColors <- labels2colors(net$colors)
pdf("4_module_dendrogram.pdf", width = 12, height = 6)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    "Module Colors", dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()


dir.create("module_genes", showWarnings = FALSE)
unique_colors <- unique(moduleColors)
for (color in unique_colors) {
  module_genes <- colnames(datExpr)[moduleColors == color]
  write.csv(module_genes, file = paste0("module_genes/", color, "_module_genes.csv"), 
            row.names = FALSE, quote = FALSE)
}


set.seed(123)
inTraining <- createDataPartition(Group[keepSamples], p = 0.7, list = FALSE)
train <- datExpr[inTraining, ]
test <- datExpr[-inTraining, ]

multiExpr <- list(Train = list(data = train), Test = list(data = test))
multiColor <- list(Train = moduleColors)


mp <- modulePreservation(multiExpr, multiColor,
                         referenceNetworks = 1,
                         nPermutations = 200,
                         randomSeed = 123,
                         quickCor = 0,
                         verbose = 3)
save(mp, file = "step3_module_preservation.Rdata")


ref <- 1
test_set <- 2
statsObs <- cbind(mp$quality$observed[[ref]][[test_set]][, -1], 
                  mp$preservation$observed[[ref]][[test_set]][, -1])
statsZ <- cbind(mp$quality$Z[[ref]][[test_set]][, -1], 
                mp$preservation$Z[[ref]][[test_set]][, -1])


preservation_result <- cbind(statsObs[, c("medianRank.pres", "medianRank.qual")],
                             signif(statsZ[, c("Zsummary.pres", "Zsummary.qual")], 2))
write.csv(preservation_result, file = "module_preservation_stats.csv", quote = FALSE)


modColors <- rownames(mp$preservation$observed[[ref]][[test_set]])
moduleSizes <- mp$preservation$Z[[ref]][[test_set]][, 1]
plotMods <- !(modColors %in% c("grey", "gold"))
text <- modColors[plotMods]
plotData <- cbind(mp$preservation$observed[[ref]][[test_set]][, 2], 
                  mp$preservation$Z[[ref]][[test_set]][, 2])
mains <- c("Preservation Median Rank", "Preservation Zsummary")

pdf("5_module_preservation.pdf", width = 12, height = 6)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1))
for (p in 1:2) {
  min_val <- min(plotData[, p], na.rm = TRUE)
  max_val <- max(plotData[, p], na.rm = TRUE)
  if (p == 2) {
    if (min_val > -max_val/10) min_val <- -max_val/10
    ylim <- c(min_val - 0.1*(max_val-min_val), max_val + 0.1*(max_val-min_val))
  } else {
    ylim <- c(min_val - 0.1*(max_val-min_val), max_val + 0.1*(max_val-min_val))
  }
  plot(moduleSizes[plotMods], plotData[plotMods, p], col = 1, 
       bg = modColors[plotMods], pch = 21, main = mains[p],
       cex = 2.4, ylab = mains[p], xlab = "Module Size", log = "x",
       ylim = ylim, xlim = c(10, 2000), cex.lab = 1.2, cex.axis = 1.2, cex.main = 1.4)
  labelPoints(moduleSizes[plotMods], plotData[plotMods, p], text, cex = 1, offs = 0.08)
  if (p == 2) {
    abline(h = 0, lwd = 1)
    abline(h = 2, col = "blue", lty = 2, lwd = 2)
    abline(h = 10, col = "darkgreen", lty = 2, lwd = 2)
  }
}
dev.off()


good_modules <- modColors[plotMods & statsZ[plotMods, "Zsummary.pres"] > 10]
good_module_genes <- unlist(lapply(good_modules, function(x) colnames(datExpr)[moduleColors == x]))


load("clinic.Rdata")
clinic <- clinic[rownames(datExpr), ]

MEs0 <- moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs <- orderMEs(MEs0)

modTraitCor <- cor(MEs, clinic, use = "p")
modTraitP <- corPvalueStudent(modTraitCor, nSamples)


textMatrix <- paste(signif(modTraitCor, 2), "\n(", signif(modTraitP, 1), ")", sep = "")
dim(textMatrix) <- dim(modTraitCor)

pdf("6_module_trait_correlation.pdf", width = 10, height = 12)
labeledHeatmap(Matrix = modTraitCor, 
               xLabels = colnames(clinic), 
               yLabels = names(MEs),
               cex.lab = 0.8, yColorWidth = 0.01, xColorWidth = 0.03,
               colorLabels = FALSE, colors = blueWhiteRed(50),
               textMatrix = textMatrix, setStdMargins = FALSE,
               cex.text = 0.7, zlim = c(-1, 1),
               main = "Module-Trait Relationships")
dev.off()


sig_modules <- rownames(modTraitCor)[apply(modTraitP, 1, function(x) any(x < 0.01)) & 
                                       apply(abs(modTraitCor), 1, function(x) any(x > 0.5))]
sig_module_genes <- unlist(lapply(sig_modules, function(x) colnames(datExpr)[moduleColors == x]))


exp_sig <- t(datExpr[, sig_module_genes])


design <- model.matrix(~Group)
fit <- lmFit(exp_sig, design)
fit <- eBayes(fit)
deg <- topTable(fit, coef = 2, number = Inf)


deg <- deg %>%
  rownames_to_column("symbol") %>%
  mutate(change = case_when(
    P.Value < 0.05 & logFC > 1 ~ "up",
    P.Value < 0.05 & logFC < -1 ~ "down",
    TRUE ~ "stable"
  ))


s2e <- bitr(deg$symbol, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
deg <- inner_join(deg, s2e, by = c("symbol" = "SYMBOL"))

save(deg, Group, file = "step4_deg_result.Rdata")


load("step4_deg_result.Rdata")

# 火山图
volcano_plot <- ggplot(deg, aes(x = logFC, y = -log10(P.Value), color = change)) +
  geom_point(alpha = 0.6, size = 2) +
  scale_color_manual(values = c("down" = "#36638a", "stable" = "gray80", "up" = "#ed6ca4")) +
  geom_vline(xintercept = c(-1, 1), color = "orange", linetype = "dashed", size = 0.6) +
  geom_hline(yintercept = -log10(0.05), color = "orange", linetype = "dashed", size = 0.6) +
  labs(x = "log2(Fold Change)", y = "-log10(P-value)") +
  theme_bw() +
  theme(legend.position = "right", panel.grid = element_blank())
ggsave("7_volcano_plot.pdf", plot = volcano_plot, width = 8, height = 6, dpi = 300)


cg <- deg$symbol[deg$change != "stable"]
exp_heat <- exp_sig[cg, ]
annotation_col <- data.frame(Group = Group)
rownames(annotation_col) <- colnames(exp_heat)

heatmap_plot <- pheatmap(
  exp_heat,
  show_colnames = FALSE, show_rownames = FALSE,
  scale = "row", cluster_cols = FALSE,
  annotation_col = annotation_col,
  color = colorRampPalette(c("#36638a", "white", "#ed6ca4"))(100),
  breaks = seq(-2, 2, length.out = 100),
  border_color = NA, fontsize = 10,
  treeheight_row = 20, treeheight_col = 20,
  main = "Differentially Expressed Genes Heatmap"
)
ggsave("8_deg_heatmap.pdf", plot = heatmap_plot, width = 10, height = 8, dpi = 300)


load("step4_deg_result.Rdata")
gene_up <- deg$ENTREZID[deg$change == "up"]
gene_down <- deg$ENTREZID[deg$change == "down"]
gene_diff <- c(gene_up, gene_down)


ego <- enrichGO(gene = gene_diff, OrgDb = org.Hs.eg.db, ont = "ALL", readable = TRUE)
ego_BP <- enrichGO(gene = gene_diff, OrgDb = org.Hs.eg.db, ont = "BP", readable = TRUE)


go_dotplot <- dotplot(ego, split = "ONTOLOGY", showCategory = 5) +
  facet_grid(ONTOLOGY ~ ., space = "free_y", scales = "free_y") +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 40)) +
  theme_bw() +
  theme(axis.text.y = element_text(size = 8))
ggsave("9_go_enrichment.pdf", plot = go_dotplot, width = 10, height = 8, dpi = 300)


kk_diff <- enrichKEGG(gene = gene_diff, organism = "hsa")
kk_up <- enrichKEGG(gene = gene_up, organism = "hsa")
kk_down <- enrichKEGG(gene = gene_down, organism = "hsa")


if (nrow(kk_up@result) > 0 & nrow(kk_down@result) > 0) {
  up_kegg <- kk_up@result %>%
    filter(pvalue < 0.05) %>%
    mutate(group = 1) %>%
    head(10)
  
  down_kegg <- kk_down@result %>%
    filter(pvalue < 0.05) %>%
    mutate(group = -1) %>%
    head(10)
  
  kegg_dat <- rbind(up_kegg, down_kegg) %>%
    mutate(pvalue = -log10(pvalue) * group) %>%
    arrange(pvalue) %>%
    mutate(Description = factor(Description, levels = unique(Description)))
  
  kegg_plot <- ggplot(kegg_dat, aes(x = Description, y = pvalue, fill = factor(group))) +
    geom_col(alpha = 0.8) +
    scale_fill_manual(values = c("-1" = "#36638a", "1" = "#ed6ca4"), guide = "none") +
    geom_hline(yintercept = c(-1.3, 1.3), color = "gray", linetype = "dashed") +
    coord_flip() +
    labs(x = NULL, y = "-log10(P-value)", title = "KEGG Pathway Enrichment") +
    scale_y_continuous(
      limits = c(-max(abs(kegg_dat$pvalue))-0.5, max(abs(kegg_dat$pvalue))+0.5),
      labels = function(x) abs(x)
    ) +
    theme_bw() +
    theme(panel.grid = element_blank(), axis.text.y = element_text(size = 8))
  
  ggsave("10_kegg_enrichment.pdf", plot = kegg_plot, width = 10, height = 8, dpi = 300)
}


geneList <- deg$logFC
names(geneList) <- deg$ENTREZID
geneList <- sort(geneList, decreasing = TRUE)

gse_kk <- gseKEGG(geneList = geneList, organism = "hsa", pvalueCutoff = 0.05, verbose = FALSE)
if (nrow(gse_kk@result) > 0) {
  gse_plot <- gseaplot2(gse_kk, geneSetID = 1, title = gse_kk$Description[1], pvalue_table = TRUE)
  ggsave("11_gsea_example.pdf", plot = gse_plot, width = 10, height = 8, dpi = 300)
}

library(dplyr)
library(Seurat)
packageVersion("Seurat")
library(patchwork)
library(ggplot2)

library(CCA)
library(clustree)
library(cowplot)
library(monocle)
library(tidyverse)
library(SCpubr)
library(GSEABase)
library(harmony)

rm(list=ls())
options(stringsAsFactors = F) 
dir<- paste0(getwd(),"/data")       
samples = list.files(dir) 
samples 
sceList = lapply(samples,function(pro){ 
  # pro=samples[1] 
  print(pro)  
  tmp = Read10X_h5(file.path(dir,pro )) 
  if(length(tmp)==2){
    ct = tmp[[1]] 
  }else{ct = tmp}
  yjsl =CreateSeuratObject(counts =  ct ,
                           project =  pro  ,
                           min.cells = 5, 
                           min.features = 300 )
  return(yjsl)
}) 
do.call(rbind,lapply(sceList, dim))

sce.all=merge(x=sceList[[1]],
              y=sceList[ -1 ],
              add.cell.ids = samples  ) 

names(sce.all@assays$RNA@layers)
sce.all[["RNA"]]$counts 
# Alternate accessor function with the same result
LayerData(sce.all, assay = "RNA", layer = "counts")
sce.all <- JoinLayers(sce.all)
dim(sce.all[["RNA"]]$counts )
#[1]  23683 239981
#as.data.frame(sce.all@assays$RNA$counts[1:10, 1:2])
head(sce.all@meta.data, 10)
table(sce.all$orig.ident) 
yjsl=sce.all
library(plyr)
afidens=mapvalues(Idents(yjsl), from = levels(Idents(yjsl)), to = samples)
Idents(yjsl)=afidens
yjsl$Type=Idents(yjsl)
library(readxl)

data <- read_excel("数据来源.xlsx")

yjsl$sample_id <- gsub("\\.h5$", "", yjsl$orig.ident)




yjsl$group <- group_mapping$Disease[match(yjsl$sample_id, group_mapping$sample_id)]


print(colnames(yjsl@meta.data))  
print(table(yjsl$group))          
head(yjsl@meta.data)
table(yjsl$group) 

Idents(yjsl) <- "group"


print(levels(Idents(yjsl)))

saveRDS(yjsl, file = "yjsl_with_groups.rds")

rm(list=ls())
options(stringsAsFactors = F) 
yjsl <- readRDS("yjsl_with_groups.rds")

###### step2:QC ######

dir.create("./1-QC")
setwd("./1-QC")
getwd()

source('../scRNA_scripts/qc.R')
sce.all=yjsl
sce.all.filt = basic_qc(sce.all)
print(dim(sce.all))

print(dim(sce.all.filt))

sp='human'

setwd('../')
dir.create("2-harmony")
getwd()
setwd("./2-harmony")
source('../scRNA_scripts/harmony.R')


set.seed(0312)
sce.all.int = run_harmony(sce.all.filt)
setwd('../')
save(sce.all.int,file = "sce.all.int.rdata")


table(Idents(sce.all.int))
table(sce.all.int$seurat_clusters)
table(sce.all.int$RNA_snn_res.0.1) 
table(sce.all.int$RNA_snn_res.0.8) 

getwd()
dir.create('check-by-0.1')
setwd('check-by-0.1')
sel.clust = "RNA_snn_res.0.1"
sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
table(sce.all.int@active.ident) 

sp='human'
source('../check-all-markers.R')
setwd('../') 
getwd()


rm(list=ls())
options(stringsAsFactors = F) 

source('./单细胞流程文件/lib.R')
load("sce.all.int.rdata")
table(sce.all.int$orig.ident)
source('./单细胞流程文件/mycolors.R')
sel.clust = "RNA_snn_res.0.1" ####
sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
table(sce.all.int@active.ident) 
colnames(sce.all.int@meta.data) 



dir.create('3-Celltype')
setwd("./3-Celltype")
scRNA=sce.all.int

genes_to_check = c("IGFBP5","LRRK2","CDKN2B","IL1A","PTGS2","CXCL8","ICAM1","PLAU","CCL2","CXCL2","CXCL3","ITPKA","CSF2RB","MMP10","MMP9","CXCL10","CD55","MMP1","LCP1","CCL20","GMFG","EDN1","C3","IL1A","CXCR2","PLAUR","SPP1",
                   'PTPRC' , 'IL7R', 'CD3D', "CCL5", 
                   'ANPEP','ALDOB','PIGR','EPCAM',"CEACAM1" ,"CEACAM5", 
                   'CD74', 'CD79A', 'MS4A1',  
                   'JCHAIN' ,'IGHA1', 'MZB1', 'IGHG1',
                   'AIF1', 'C1QC','C1QB','LYZ',  
                   'ADAMDEC1' , 'CXCL14', 'MME',  
                   "SPARCL1","CLDN5","ABCB1","EBF1",
                   'MKI67', 'STMN1', 'PCNA',  
                   "CPA3","KIT","LTC4S",
                   "FABP4","PLIN1","ADIPOQ","LEP","PPARG",
                   "L1CAM", "NRXN1", "PLP1", "RET", "UCHL1")
genes_to_check = c("ACVR1B","ANG","ANGPT1","ANGPTL4","AREG","AXL","BEX3","BMP2","BMP6","C3","CCL1","CCL13","CCL16","CCL2","CCL20","CCL24","CCL26","CCL3","CCL3L1","CCL4","CCL5","CCL7","CCL8","CD55","CD9","CSF1","CSF2","CSF2RB","CST4","CTNNB1","CTSB","CXCL1","CXCL10","CXCL12","CXCL16","CXCL2","CXCL3","CXCL8","CXCR2","DKK1","EDN1","EGF","EGFR","EREG","ESM1","ETS2","FAS","FGF1","FGF2","FGF7","GDF15","GEM","GMFG","HGF","HMGB1","ICAM1","ICAM3","IGF1","IGFBP1","IGFBP2","IGFBP3","IGFBP4","IGFBP5","IGFBP6","IGFBP7","IL10","IL13","IL15","IL18","IL1A","IL1B","IL2","IL32","IL6","IL6ST","IL7","INHA","IQGAP2","ITGA2","ITPKA","JUN","KITLG","LCP1","MIF","MMP1","MMP10","MMP12","MMP13","MMP14","MMP2","MMP3","MMP9","NAP1L4","NRG1","PAPPA","PECAM1","PGF","PIGF","PLAT","PLAU","PLAUR","PTBP1","PTGER2","PTGES","RPS6KA5","SCAMP4","SELPLG","SEMA3F","SERPINB4","SERPINE1","SERPINE2","SPP1","SPX","TIMP2","TNF","TNFRSF10C","TNFRSF11B","TNFRSF1A","TNFRSF1B","TUBGCP2","VEGFA","VEGFC","VGF","WNT16","WNT2")
library(stringr)  
genes_to_check=str_to_upper(genes_to_check)
genes_to_check

p = DotPlot(scRNA, features = unique(genes_to_check),
            assay='RNA'  )  + coord_flip()
p




#另一种颜色气泡图
DotPlot(scRNA, features = genes,cols = "RdYlBu") +
  RotatedAxis()+ theme(
    
    text = element_text(size = 8)        
    #legend.text = element_text(size = 8)    
  )

source('../Bottom_left_axis.R')
result <- left_axes(scRNA)
axes <- result$axes
label <- result$label


umap =DimPlot(scRNA, reduction = "umap",cols = my36colors,pt.size = 0.8,
              group.by = "RNA_snn_res.0.1",label = T,label.box = T) + 
  NoAxes() + 
  theme(aspect.ratio = 1) +
  geom_line(data = axes,
            aes(x = x,y = y,group = group),
            arrow = arrow(length = unit(0.1, "inches"),
                          ends="last", type="closed")) +
  geom_text(data = label,
            aes(x = x,y = y,angle = angle,label = lab),fontface = 'italic')+
  theme(plot.title = element_blank())
umap

ggsave('RNA_snn_res.0.1_umap.pdf',width = 9,height = 7)
library(SCP)
CellDimPlot(scRNA,group.by="RNA_snn_res.0.1",reduction="UMAP")
CellDimPlot(scRNA,group.by="RNA_snn_res.0.1",reduction="UMAP",theme_use="theme_blank")
CellDimPlot(scRNA,group.by="RNA_snn_res.0.1",reduction="UMAP",
            theme_use=ggplot2::theme_classic,theme_args=list(base_size=16), raster.dpi = c(1024,1024))#2.3#添加标签和调整透明度

sample_umap =DimPlot(scRNA, reduction = "umap",cols = my36colors,pt.size = 0.8,
                     group.by = "group") +
  NoAxes() + 
  theme(aspect.ratio = 1) +
  geom_line(data = axes,
            aes(x = x,y = y,group = group),
            arrow = arrow(length = unit(0.1, "inches"),
                          ends="last", type="closed")) +
  geom_text(data = label,
            aes(x = x,y = y,angle = angle,label = lab),fontface = 'italic')+
  theme(plot.title = element_blank())
sample_umap
ggsave('group_umap.pdf',width = 9,height = 7)

umap+sample_umap


celltype=data.frame(ClusterID=0:11,
                    celltype= 0:11) 

celltype[celltype$ClusterID %in% c( 0 ),2]='T cell'
celltype[celltype$ClusterID %in% c( 1 ),2]='Plasma cell'
celltype[celltype$ClusterID %in% c( 2 ),2]='B cell'
celltype[celltype$ClusterID %in% c( 3 ),2]='Intestinal epithelial cell'
celltype[celltype$ClusterID %in% c( 4 ),2]='Fibroblast'
celltype[celltype$ClusterID %in% c( 5 ),2]='Macrophage'
celltype[celltype$ClusterID %in% c( 6 ),2]='Endothelial cell'
celltype[celltype$ClusterID %in% c( 7 ),2]='Pericyte'
celltype[celltype$ClusterID %in% c( 8 ),2]='Glial cell'
celltype[celltype$ClusterID %in% c( 9 ),2]='Transit amplifying cell'
celltype[celltype$ClusterID %in% c( 10 ),2]='Enteroendocrine cell'
celltype[celltype$ClusterID %in% c( 11 ),2]='Mast cell'

celltype=data.frame(ClusterID=0:25,
                    celltype= 0:25) 


celltype[celltype$ClusterID %in% c( 0 ),2]='T cell'
celltype[celltype$ClusterID %in% c( 1 ),2]='T cell'
celltype[celltype$ClusterID %in% c( 2 ),2]='B cell'
celltype[celltype$ClusterID %in% c( 3 ),2]='Plasma cell'
celltype[celltype$ClusterID %in% c( 4 ),2]='Plasma cell'
celltype[celltype$ClusterID %in% c( 5 ),2]='T cell'
celltype[celltype$ClusterID %in% c( 6 ),2]='Monocyte'
celltype[celltype$ClusterID %in% c( 7 ),2]='Fibroblast'
celltype[celltype$ClusterID %in% c( 8 ),2]='Myeloid dendritic cell'
celltype[celltype$ClusterID %in% c( 9 ),2]='B cell'
celltype[celltype$ClusterID %in% c( 10 ),2]='Enterocyte'
celltype[celltype$ClusterID %in% c( 11 ),2]='Endothelial cell'
celltype[celltype$ClusterID %in% c( 12 ),2]='Enterocyte'
celltype[celltype$ClusterID %in% c( 13 ),2]='Monocyte'
celltype[celltype$ClusterID %in% c( 14 ),2]='Transit amplifying cell'
celltype[celltype$ClusterID %in% c( 15 ),2]='Enterocyte'
celltype[celltype$ClusterID %in% c( 16 ),2]='Pericyte'
celltype[celltype$ClusterID %in% c( 17 ),2]='Endothelial cell'
celltype[celltype$ClusterID %in% c( 18 ),2]='Mast cell'
celltype[celltype$ClusterID %in% c( 19 ),2]='Glial cell'
celltype[celltype$ClusterID %in% c( 20 ),2]='Endothelial cell'
celltype[celltype$ClusterID %in% c( 21 ),2]='Pericyte'
celltype[celltype$ClusterID %in% c( 22 ),2]='Plasma cell'
celltype[celltype$ClusterID %in% c( 23 ),2]='Plasma cell'
celltype[celltype$ClusterID %in% c( 24 ),2]='Enteroendocrine cell'
celltype[celltype$ClusterID %in% c( 25 ),2]='T cell'



table(scRNA@meta.data$RNA_snn_res.0.1)
table(celltype$celltype)
scRNA@meta.data$celltype = "NA"
for(i in 1:nrow(celltype)){                     
  scRNA@meta.data[which(scRNA@meta.data$RNA_snn_res.0.1 == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}
table(scRNA@meta.data$celltype)

th=theme(axis.text.x = element_text(angle = 45, 
                                    vjust = 0.5, hjust=0.5)) 
library(patchwork)
celltype_umap =DimPlot(scRNA, reduction = "umap",cols = my36colors,pt.size = 0.8,
                       group.by = "celltype",label = T) +
  NoAxes() + 
  theme(aspect.ratio = 1) +
  geom_line(data = axes,
            aes(x = x,y = y,group = group),
            arrow = arrow(length = unit(0.1, "inches"),
                          ends="last", type="closed")) +
  geom_text(data = label,
            aes(x = x,y = y,angle = angle,label = lab),fontface = 'italic')+
  theme(plot.title = element_blank(),             
        raster.dpi = c(1024, 1024))

celltype_umap
ggsave('umap_by_celltype.pdf',width = 9,height = 7)

umap + sample_umap+celltype_umap 
ggsave('combine_umap.pdf',width = 15,height = 7)
library(SCP)
CellDimPlot(scRNA,group.by="celltype",reduction="UMAP")
CellDimPlot(scRNA,group.by="celltype",reduction="UMAP",theme_use="theme_blank")

sce.all.anno = scRNA
table(sce.all.anno$orig.ident)
setwd("../")
save(sce.all.anno,file = "sce.all.anno0.1.Rdata")

load("sce.all.anno0.1.Rdata")
selected_group3 <- "CD"

yjsl_CD <- subset(sce.all.anno, subset = group == selected_group3)



dot_plot <- DotPlot(
  object = sce.all.anno,      #
  features = features,# 
  
  group.by = "celltype"    
) +
  RotatedAxis() +         
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)  # ）
  )
print(dot_plot)

dot_plot <- DotPlot(
  object = yjsl_CD,      
  features = features,# 
  cols=c("#f0dd93","#bd4335"),
  scale.min=0,
  scale.max=15,
  group.by = "celltype"    
) +
  RotatedAxis() +           
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)  
  )

print(dot_plot)

library(Nebulosa)



p3<-plot_density(yjsl_CD,features,size=0.3)
p3

p4<-plot_density(sce.all.anno,features,joint=TRUE,combine=FALSE)
p4




rm(list=ls())
options(stringsAsFactors = F)
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)
library(celldex)
library(singleseqgset)
library(devtools)
library(tidyr)
library(reshape2)


getwd()
dir.create("5-prop")
setwd('5-prop/')
load("../sce.all.anno0.1.Rdata")
sce.all = sce.all.anno




table(sce.all$group)
sce.all$sample = factor(sce.all$group,levels = c("CD",
                                                 "Healthy"))
tb=table(sce.all$sample, sce.all$celltype)
head(tb)
library (gplots) 
balloonplot(tb)

bar_data <- as.data.frame(tb)

bar_per <- bar_data %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = Freq / `sum(Freq)`)
head(bar_per)
col =c("#3176B7","#F78000","#3FA116","#CE2820","#9265C1",
       "#885649","#DD76C5","#BBBE00","#41BED1","#00A88F","#FFB6C1"
       ,"#808080","#2E2E2E","#99B2C8","#00CED1","#FFD700")
colnames(bar_per)
library(ggthemes)
p1 = ggplot(bar_per, aes(x = percent, y = Var1)) +
  geom_bar(aes(fill = Var2) , stat = "identity") + coord_flip() +
  theme(axis.ticks = element_line(linetype = "blank"),
        legend.position = "top",
        panel.grid.minor = element_line(colour = NA,linetype = "blank"), 
        panel.background = element_rect(fill = NA),
        plot.background = element_rect(colour = NA)) +
  labs(y = " ", fill = NULL)+labs(x = 'Relative proportion(%)')+
  scale_fill_manual(values=col)+
  theme_few()+
  theme(plot.title = element_text(size=12,hjust=0.5))

p1
p2 = ggplot(bar_per, aes(x = Freq, y = Var1)) +
  geom_bar(aes(fill = Var2) , stat = "identity") + coord_flip() +
  theme(axis.ticks = element_line(linetype = "blank"),
        legend.position = "top",
        panel.grid.minor = element_line(colour = NA,linetype = "blank"), 
        panel.background = element_rect(fill = NA),
        plot.background = element_rect(colour = NA)) +
  labs(y = " ", fill = NULL)+labs(x = 'Total cell number')+
  scale_fill_manual(values=col)+
  theme_classic()+
  theme(plot.title = element_text(size=12,hjust=0.5))
p2

p1+p2

ggsave(filename="prop.pdf",width = 12,height = 7)


setwd('../')


library(Seurat)
library(tidyverse)
library(ggplot2)
library(Seurat)
library(ggplot2)
library(clustree)
library(tidyverse)
library(cowplot)
library(dplyr)
library(patchwork)
library(tidydr)
library(scCustomize)#通过scCustomize 实现画多个基因共表达在一张图
library(ggSCvis)
######
rm(list=ls())
options(stringsAsFactors = F) 
dir.create("./5.1-AddModuleScore评分")
setwd("./5.1-AddModuleScore评分")

load("~/单细胞SQ/GSE282122衰老/sce.all.anno0.1.Rdata")
yjsl=sce.all.anno
table(yjsl$group)
########################
colnames(yjsl@meta.data)[colnames(yjsl@meta.data) == 'celltype'] <- 'cellType'
table(yjsl$cellType)  

library(openxlsx)
library(readxl)
data1 <- read.xlsx("ag.xlsx")

CS_Genes1=data1$Gene

CS_Genes <- union(union(CS_Genes1, CS_Genes2), CS_Genes3)
CS_Genes=CS_Genes1

print(CS_Genes)

{
  gene <- CS_Genes
 
  genes=list(gene) 
}

colnames(yjsl@meta.data)
set.seed(123)

yjsl=AddModuleScore(yjsl,features = genes,name = 'autophagy')


plot(yjsl$autophagy1)


FeaturePlot(yjsl,features = 'autophagy1',
            label = T,reduction = 'umap')
FeaturePlot(yjsl,features = 'autophagy1',
            label = T,reduction = 'umap',split.by='group')

{
  nature_colors <- c("#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
  
  p1=FeaturePlot(yjsl, features = 'autophagy1', label = TRUE, 
                 reduction = 'umap', col = nature_colors,split.by='group')
  #+tidydr::theme_dr()+theme(panel.grid=element_blank())+ggplot2::coord_fixed()
  
}
p1



selected_group3 <- "CD"
selected_group4 <- "Healthy"



yjsl_PRE_REC1 <- subset(yjsl, subset = group == selected_group3)#
yjsl_PRE_REM2 <- subset(yjsl, subset = group == selected_group4)#


p2POSTREC=FeaturePlot(yjsl_PRE_REC1, 
                      features = 'autophagy1', 
                      label = TRUE, 
                      reduction = 'umap', 
                      cols = nature_colors) +
  #tidydr::theme_dr() +
  theme(panel.grid = element_blank()) +
  ggplot2::coord_fixed() +
  ggtitle("CD")
p2POSTREC

p3POSTREM=FeaturePlot(yjsl_PRE_REM2, 
                      features = 'autophagy1', 
                      label = TRUE, 
                      reduction = 'umap', 
                      cols = nature_colors) +
  #tidydr::theme_dr() +
  theme(panel.grid = element_blank()) +
  ggplot2::coord_fixed() +
  ggtitle("Healthy")
p3POSTREM

p2POSTREC+p3POSTREM
plot_grid(plotlist=list(p2POSTREC+p3POSTREM),nrow=1)





##美化
{
  color <- c('#5470c6','#91cc75','#fac858','#ee6666','#73c0de','#3ba272',
             '#fc8452','#9a60b4','#ea7ccc','#446983','#BB6239','#5DB1DC','#7F2268','#800202','#D8D8CD')
}

#my_comparisons <- list(c('T cells','B cells'),c('T cells','Mast cells'))
library(ggpubr)
ggviolin(yjsl@meta.data, x = "cellType", y = "autophagy1",
         color = "cellType",add = 'mean_sd',fill = 'cellType',
         add.params = list(color = "black")) + 
  #stat_compare_means(comparisons = my_comparisons,label = "p.signif") + 
  scale_color_manual(values = color) + 
  scale_fill_manual(values = color) +
  theme(axis.text.x.bottom = element_text(angle = 90,vjust = 0.5,hjust = 1)) + 
  NoLegend() + labs(x = '')

library(ggpubr)



selected_group1 <- "CD"  

yjsl_POST_REC1 <- subset(yjsl, subset = group == selected_group1)

ggviolin(yjsl_POST_REC1@meta.data, x = "cellType", y = "autophagy1",
         color = "cellType",add = 'mean_sd',fill = 'cellType',
         add.params = list(color = "black")) + 
  #stat_compare_means(comparisons = my_comparisons,label = "p.signif") + 
  scale_color_manual(values = color) + 
  scale_fill_manual(values = color) +
  theme(axis.text.x.bottom = element_text(angle = 90,vjust = 0.5,hjust = 1)) + 
  NoLegend() + labs(x = '')

library(ggpubr)

ggviolin(yjsl@meta.data, 
         x = "cellType", 
         y = "autophagy1",
         fill = "group",          
         color = "group",        
         add = "mean_sd",         
         add.params = list(color = "black"),
         position = position_dodge(0.8)) + 
  

  stat_compare_means(aes(group = group), 
                     method = "t.test", 
                     label = "p.signif",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), 
                                        symbols = c("***", "**", "*", "ns")),
                     size = 4) +
  

  scale_fill_manual(values = c("CD" = "#ea7ccc", "Healthy" = "#73c0de")) +
  scale_color_manual(values = c("CD" = "#ea7ccc", "Healthy" = "#73c0de")) +

  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        legend.position = "right") +
  
  labs(x = "", 
       y = "Autophagy Expression", 
       fill = "Group", 
       color = "Group")

library(Seurat)
library(tidyverse)
library(Matrix)
library(stringr)
library(dplyr)
library(patchwork)
library(ggplot2)
#library(SingleR)
library(CCA)
library(clustree)
library(cowplot)
library(monocle)
library(tidyverse)
library(SCpubr)
library(harmony)
library(plyr)
library(randomcoloR)
library(CellChat)
#devtools::install_github("sqjin/CellChat", dependencies = TRUE)
#devtools::install_local("CellChat-master.zip")
library(devtools)
rm(list=ls())
options(stringsAsFactors = F) 
dir.create("./8.1-")
setwd("./8.1-")


load("20251203.rda")

fibroblast_subs <- data.frame(
  barcode = rownames(Macrophage@meta.data),
  subcluster = Macrophage@meta.data$newType
)

load("sce.all.anno0.1.Rdata")

seurat_obj=sce.all.anno
head(seurat_obj@meta.data)


match_idx <- match(rownames(seurat_obj@meta.data), fibroblast_subs$barcode)


seurat_obj@meta.data$subcluster <- fibroblast_subs$subcluster[match_idx]


seurat_obj@meta.data$celltype_detailed <- ifelse(
  seurat_obj@meta.data$celltype == "Fibroblast" & !is.na(seurat_obj@meta.data$subcluster),
  as.character(seurat_obj@meta.data$subcluster),  
  as.character(seurat_obj@meta.data$celltype)    
)

# 5. 清理临时列
seurat_obj@meta.data$subcluster <- NULL


yjsl <- subset(seurat_obj, subset = group == "CD") 

head(yjsl@meta.data)
table(yjsl@meta.data$celltype_detailed)
save(yjsl,file = "yjsl.Rdata")

cellchat = createCellChat(object =yjsl,
                          group.by = "celltype_detailed")




levels(cellchat@idents) 



CellChatDB <- CellChatDB.human 

showDatabaseCategory(CellChatDB)


unique(CellChatDB$interaction$annotation)


CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")
cellchat@DB <- CellChatDB.use 



cellchat <- subsetData(cellchat)

workers <- 6
memory_limit <- 50 * 1024^3  # 50GB


workers <- 8
memory_limit <- 80 * 1024^3  # 80GB

future::plan("multisession", workers = workers)
options(future.globals.maxSize = memory_limit)

print(paste("设置:", workers, "workers,", memory_limit/1024^3, "GB内存限制"))

{
  
  cellchat <- identifyOverExpressedGenes(cellchat)
  
  cellchat <- identifyOverExpressedInteractions(cellchat)
}
{
  
  cellchat <- projectData(cellchat, PPI.human)
  
  
  cellchat <- computeCommunProb(cellchat, raw.use = TRUE)#raw.use = TRUE 表示使用raw数据，而不使用上一步projectData后的结果
  
  
}


save(cellchat,file = "cellchat20251203.rda")

load("cellchat.rda")



df.net <- subsetCommunication(cellchat)
head(df.net)
write.csv(df.net,"df.net.csv")


levels(cellchat@idents)



cellchat <- computeCommunProbPathway(cellchat)


cellchat <- aggregateNet(cellchat)



# SA-FIF → 其他
netVisual_bubble(cellchat,sources.use = "SA-FIF",
                 targets.use = setdiff(levels(cellchat@idents), "SA-FIF"))
netVisual_bubble(cellchat,sources.use = "N-SA-FIF",
                 targets.use = setdiff(levels(cellchat@idents), "N-SA-FIF"))
# 其他 → SA-FIF
netVisual_bubble(cellchat,
                 sources.use = setdiff(levels(cellchat@idents), "N-SA-FIF"),
                 targets.use = "N-SA-FIF")



groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, 
                 weight.scale = T, 
                 label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, 
                 weight.scale = T, 
                 label.edge= F, title.name = "Interaction weights/strength")


p3 <- netVisual_heatmap(cellchat)
p3
p4 <- netVisual_heatmap(cellchat, measure = "weight")
p4
p3 + p4

cellchat=netAnalysis_computeCentrality(cellchat,slot.name ="netP" )
netAnalysis_signalingRole_heatmap(cellchat,pattern = "outgoing")
netAnalysis_signalingRole_heatmap(cellchat,pattern = "incoming")



library(patchwork)
library(reshape2)
library(RColorBrewer)
library(ggplot2)
library(ggrepel) 
library(magrittr)
library(Seurat)
library(tidyverse)
library(dplyr)
library(cowplot)
#devtools::install_github('junjunlab/scRNAtoolVis')
library(scRNAtoolVis)
load("Macrophage.rda")


markers <- FindAllMarkers(Macrophage, only.pos = FALSE,
                          min.pct = 0.25,
                          logfc.threshold = 0)


save(markers,file = "markers.rda")
load("markers.rda")

yjsl=Macrophage

jjVolcano  


n_groups <- length(unique(yjsl$RNA_snn_res.0.2))

fixed_jjVolcano <- function(diffData = NULL, myMarkers = NULL, order.by = c("avg_log2FC"), 
                            log2FC.cutoff = 0.25, pvalue.cutoff = 0.05, adjustP.cutoff = 0.01, 
                            topGeneN = 5, col.type = "updown", back.col = "grey93", pSize = 0.75, 
                            aesCol = c("#0099CC", "#CC3333"), legend.position = c(0.7, 0.9), 
                            base_size = 14, tile.col = NULL, cluster.order = NULL, polar = FALSE, 
                            expand = c(-1, 1), flip = FALSE, celltypeSize = 3, ...) {
  

  n_groups <- length(unique(diffData$cluster))

  if (is.null(tile.col)) {
    if (n_groups <= 9) {
      tile.col <- jjAnno::useMyCol("paired", n = n_groups)
    } else {
      tile.col <- scales::hue_pal()(n_groups)
    }
  }
  
  
  if (length(tile.col) < n_groups) {
    warning("提供的颜色数量不足，使用默认扩展")
    tile.col <- scales::hue_pal()(n_groups)
  }
  

  diff.marker <- diffData %>% dplyr::filter(abs(avg_log2FC) >= 
                                              log2FC.cutoff & p_val < pvalue.cutoff)
  diff.marker <- diff.marker %>% dplyr::mutate(type = ifelse(avg_log2FC >= 
                                                               log2FC.cutoff, "sigUp", "sigDown")) %>% dplyr::mutate(type2 = ifelse(p_val_adj < 
                                                                                                                                      adjustP.cutoff, paste("adjust Pvalue < ", adjustP.cutoff, 
                                                                                                                                                            sep = ""), paste("adjust Pvalue >= ", adjustP.cutoff, 
                                                                                                                                                                             sep = "")))
  if (!is.null(cluster.order)) {
    diff.marker$cluster <- factor(diff.marker$cluster, levels = cluster.order)
  }
  back.data <- purrr::map_df(unique(diff.marker$cluster), function(x) {
    tmp <- diff.marker %>% dplyr::filter(cluster == x)
    new.tmp <- data.frame(cluster = x, min = min(tmp$avg_log2FC) - 
                            0.2, max = max(tmp$avg_log2FC) + 0.2)
    return(new.tmp)
  })
  top.marker.tmp <- diff.marker %>% dplyr::group_by(cluster)
  top.marker.max <- top.marker.tmp %>% dplyr::slice_max(n = topGeneN, 
                                                        order_by = get(order.by))
  top.marker.min <- top.marker.tmp %>% dplyr::slice_min(n = topGeneN, 
                                                        order_by = get(order.by))
  top.marker <- rbind(top.marker.max, top.marker.min)
  if (!is.null(myMarkers)) {
    top.marker <- diff.marker %>% dplyr::filter(gene %in% 
                                                  myMarkers)
  }
  else {
    top.marker <- top.marker
  }
  p1 <- ggplot2::ggplot(diff.marker, ggplot2::aes(x = cluster, 
                                                  y = avg_log2FC)) + ggplot2::geom_col(data = back.data, 
                                                                                       ggplot2::aes(x = cluster, y = min), fill = back.col) + 
    ggplot2::geom_col(data = back.data, ggplot2::aes(x = cluster, 
                                                     y = max), fill = back.col)
  if (col.type == "updown") {
    p2 <- p1 + ggplot2::geom_jitter(ggplot2::aes(color = type), 
                                    size = pSize) + ggplot2::scale_color_manual(values = c(sigDown = aesCol[1], 
                                                                                           sigUp = aesCol[2]))
  }
  else if (col.type == "adjustP") {
    p2 <- p1 + ggplot2::geom_jitter(ggplot2::aes(color = type2), 
                                    size = pSize) + ggplot2::scale_color_manual(values = c(aesCol[2], 
                                                                                           aesCol[1]))
  }
  p3 <- p2 + ggplot2::scale_y_continuous(n.breaks = 6) + ggplot2::theme_classic(base_size = base_size) + 
    ggplot2::theme(panel.grid = ggplot2::element_blank(), 
                   legend.position = "right", legend.title = ggplot2::element_blank(), 
                   legend.background = ggplot2::element_blank()) + ggplot2::xlab("Clusters") + 
    ggplot2::ylab("Average log2FoldChange") + ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 5)))
  p4 <- p3 + ggplot2::geom_tile(ggplot2::aes(x = cluster, y = 0, 
                                             fill = cluster), color = "black", height = log2FC.cutoff * 
                                  2, alpha = 0.3, show.legend = FALSE) + ggplot2::scale_fill_manual(values = tile.col) + 
    ggrepel::geom_text_repel(data = top.marker, ggplot2::aes(x = cluster, 
                                                             y = avg_log2FC, label = gene), max.overlaps = 50, 
                             ...)
  if (polar == TRUE) {
    p5 <- p4 + geomtextpath::geom_textpath(ggplot2::aes(x = cluster, 
                                                        y = 0, label = cluster)) + ggplot2::scale_y_continuous(n.breaks = 6, 
                                                                                                               expand = ggplot2::expansion(mult = expand)) + ggplot2::theme_void(base_size = base_size) + 
      ggplot2::theme(legend.position = legend.position, 
                     legend.title = ggplot2::element_blank()) + ggplot2::coord_polar(clip = "off", 
                                                                                     theta = "x")
  }
  else {
    if (flip == TRUE) {
      p5 <- p4 + ggplot2::scale_y_continuous(n.breaks = 6) + 
        ggplot2::geom_label(ggplot2::aes(x = cluster, 
                                         y = 0, label = cluster), size = celltypeSize) + 
        ggplot2::theme(axis.line.y = ggplot2::element_blank(), 
                       axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank()) + 
        ggplot2::coord_flip()
    }
    else {
      p5 <- p4 + ggplot2::scale_y_continuous(n.breaks = 6) + 
        ggplot2::geom_text(ggplot2::aes(x = cluster, 
                                        y = 0, label = cluster), size = celltypeSize) + 
        ggplot2::theme(axis.line.x = ggplot2::element_blank(), 
                       axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
    }
  }
  return(p5)
}

volcanoPlot <- fixed_jjVolcano


p1 <- volcanoPlot(diffData = markers)


p1


p1=jjVolcano(diffData = markers)



{
  p2=volcanoPlot(diffData = markers,
                 myMarkers = mygene)
}
p2
############
{
  p2=jjVolcano(diffData = markers,
               myMarkers = mygene)
}
p2

p3=volcanoPlot(diffData = markers,
               aesCol = c('aquamarine3','lightgoldenrod3'))

p3


p3=jjVolcano(diffData = markers,
             aesCol = c('aquamarine3','lightgoldenrod3'))



{
  p4=markerVolcano(markers = markers,
                   topn = 5,
                   labelCol = ggsci::pal_npg()(14))
}

p4


rm(list=ls())
dir.create("1-monocle")
setwd('1-monocle/')
library(tidyverse)
library(tinyarray)
library(data.table) 
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)

load("~/单细胞SQ/GSE282122衰老/9.1-亚群注释/Macrophage20251203.rda")
selected_group3 <- "CD"

sce <- subset(Macrophage, subset = group == selected_group3)#
sce
Idents(sce)
colnames(sce@meta.data)[colnames(sce@meta.data) == "newType"] <- "celltype"
table(sce$celltype)

Idents(sce) = sce$celltype


allCells=names(Idents(sce))
allType = levels(Idents(sce))

choose_Cells = unlist(lapply(allType, function(x){
  cgCells = allCells[Idents(sce)== x ]
  cg=sample(cgCells,500)
  cg
}))

cg_sce = sce[, allCells %in% choose_Cells]
#cg_sce = sce
table(Idents(cg_sce))

library(monocle)
packageVersion("monocle")

Mono_tj<-cg_sce

Mono_matrix<-as(as.matrix(GetAssayData(Mono_tj,slot = "counts")), 'sparseMatrix')

feature_ann<-data.frame(gene_id=rownames(Mono_matrix),gene_short_name=rownames(Mono_matrix))
rownames(feature_ann)<-rownames(Mono_matrix)
Mono_fd<-new("AnnotatedDataFrame", data = feature_ann)

sample_ann<-Mono_tj@meta.data
#rownames(sample_ann)<-colnames(Mono_matrix)

Mono_pd<-new("AnnotatedDataFrame", data =sample_ann)

Mono.cds<-newCellDataSet(Mono_matrix,phenoData =Mono_pd,featureData =Mono_fd,expressionFamily=negbinomial.size())


head(pData(Mono.cds))
head(fData(Mono.cds))

Mono.cds <- estimateSizeFactors(Mono.cds)
Mono.cds <- estimateDispersions(Mono.cds)

disp_table <- dispersionTable(Mono.cds)

unsup_clustering_genes <- subset(disp_table, mean_expression >= 0.1)

Mono.cds <- setOrderingFilter(Mono.cds, unsup_clustering_genes$gene_id)

Mono.cds <- reduceDimension(
  Mono.cds,
  max_components = 2,
  method = 'DDRTree')

Mono.cds <- orderCells(Mono.cds)
head(pData(Mono.cds))
save(Mono.cds,file = "Mono.rda")
load("Mono.rda")




install.packages(
  local_igraph, 
  repos = NULL, 
  type = "source",
  lib = "/home/data/t140651/R/x86_64-pc-linux-gnu-library/4.4"
)

if ("igraph" %in% (.packages())) {
  detach("package:igraph", unload = TRUE)
}


library(igraph)

packageVersion("igraph")  
find.package("igraph")    



plot_cell_trajectory(Mono.cds,cell_size = 1)

p1 = plot_cell_trajectory(Mono.cds,color_by="celltype", size=1,show_backbone=TRUE)

p2 = plot_cell_trajectory(Mono.cds,color_by="Pseudotime", size=1,show_backbone=TRUE) 

p1+p2
ggsave('monocle.pdf',width = 12,height = 8)

plot_cell_trajectory(Mono.cds, color_by = "seurat_clusters")
plot_cell_trajectory(Mono.cds, color_by = "State")

plot_cell_trajectory(Mono.cds, color_by = "celltype") +
  facet_wrap(~celltype, nrow = 2)
ggsave('monocle_sample.pdf',width = 8,height = 8)



cds <- orderCells(Mono.cds, root_state = 3) 
head(pData(cds))
pData(cds)$TGFBR2 = log2( exprs(cds) ['TGFBR2',]+1)
plot_cell_trajectory(cds,cell_size = 1)

p1 = plot_cell_trajectory(cds,color_by="celltype", size=1,show_backbone=TRUE)

p2 = plot_cell_trajectory(cds,color_by="Pseudotime", size=1,show_backbone=TRUE) 

p1+p2
ggsave('monocle2.pdf',width = 12,height = 8)




HSMM=Mono.cds
blast_genes <- row.names(subset(fData(HSMM),         
                                gene_short_name %in% c("IGFBP5", "WNT5A", "CXCL1", "MMP3")))
plot_genes_jitter(HSMM[blast_genes,],
                  grouping = "celltype",
                  min_expr = 0.1)

num_cells_expressed <- apply(exprs(HSMM), 1, function(x) sum(x > 0))


fData(HSMM)$num_cells_expressed <- num_cells_expressed

{
  HSMM_expressed_genes <-  row.names(subset(fData(HSMM),
                                            num_cells_expressed >= 10))
  HSMM_filtered <- HSMM[HSMM_expressed_genes,] 
  
}

my_genes <- row.names(subset(fData(HSMM_filtered), #c("IGFBP5", "WNT5A", "CXCL1", "MMP3")
                             gene_short_name %in% c("IGFBP5", "WNT5A", "CXCL1", "MMP3")))
cds_subset <- HSMM_filtered[my_genes,]

plot_genes_in_pseudotime(cds_subset, color_by = "seurat_clusters")

plot_genes_in_pseudotime(cds_subset, color_by =  "State")
plot_genes_in_pseudotime(cds_subset, color_by =  "celltype")



genes <- c("IGFBP5", "WNT5A", "CXCL1", "MMP3")
plot_genes_violin(HSMM[genes,], grouping = "celltype", color_by = "celltype")




