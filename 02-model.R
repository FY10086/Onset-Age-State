seu_lum = qs::qread("output/lum.qs")
library(dplyr)
library(tidyr)
library(glmnet)
library(ggplot2)

## 早发高危特征
## Lasso
library(Seurat)
seu_lum$state1 = ifelse(seu_lum$state=="Early_high_risk","Early_high_risk","Others")
Idents(seu_lum) <- "state1"
diffgenes <- FindMarkers(seu_lum, 
                         ident.1 = "Early_high_risk",
                         ident.2 = "Others", 
                         logfc.threshold = 0)
markers <- diffgenes[diffgenes$p_val_adj < 0.01 & !grepl("^MT", rownames(diffgenes)) & !grepl("^ENSG", rownames(diffgenes))  & !grepl("^LINC", rownames(diffgenes))& !grepl("^MIR", rownames(diffgenes)) &diffgenes$avg_log2FC > 0 , ]

expr_genes_matched <- rownames(markers)
expr_data <- GetAssayData(seu_lum, slot = "data", assay = "RNA")
expr_data <- as.matrix(expr_data)
expr_data = expr_data[expr_genes_matched,]
expr_data = as.data.frame(t(expr_data))

## x和y行名已经对齐
y <- ifelse(seu_lum@meta.data$state1 == "Early_high_risk", 1, 0)
X <- expr_data[rownames(seu_lum@meta.data), ]

## 标准化
scaled_X <- scale(X)

## Lasson
set.seed(123)
cvfit <- cv.glmnet(x = as.matrix(scaled_X), y = y, alpha = 1, nfolds = 10,standardize = F)
plot(cvfit)

lasso_model <- glmnet(x = as.matrix(scaled_X), y = y, alpha = 1,standardize = F)
plot(lasso_model, xvar = "lambda", label = F)
abline(v = log(cvfit$lambda.min), col = "red", lty = 2, lwd = 2)
abline(v = log(cvfit$lambda.1se), col = "red", lty = 1, lwd = 2)

## lambda.1se：特征数量更少，不容易过拟合 lambda.min：准确性更高，纳入的变量更多
coef_1se <- coef(cvfit, s = "lambda.1se")
# coef_1se <- coef(cvfit, s = "lambda.min")

coef_df <- as.data.frame(as.matrix(coef_1se))
colnames(coef_df) <- "coefficient"
coef_df$feature <- rownames(coef_df)
coef_df <- coef_df %>% filter(feature != "(Intercept)")

selected_genes <- coef_df %>% filter(coefficient != 0) %>% arrange(desc(abs(coefficient)))
selected_genes_list <- selected_genes$feature
coef_vis <- selected_genes %>%
  mutate(feature = factor(feature, levels = feature[order(coefficient)]))

ggplot(coef_vis, aes(x = feature, y = coefficient)) +
  geom_col(fill = "black") + 
  coord_flip() +
  theme_classic(base_size = 12) +
  labs(x = NULL, y = "LASSO coefficient (lambda.1se)",
       title = paste0("LASSO selected features (n=", nrow(coef_vis), ")")) +
  theme(axis.text = element_text(color="black"))

genelist = coef_vis[,2,drop = F]
write.csv(genelist,"output/Early_high_risk_genelist.csv")

expr_data <- GetAssayData(seu_lum, slot = "data", assay = "RNA")
expr_data <- as.matrix(expr_data)
expr_data = expr_data[selected_genes_list,]
expr_data = as.data.frame(t(expr_data))
library(plyr)
metadata = seu_lum@meta.data
expr_data$group = mapvalues(x = rownames(expr_data),from = rownames(metadata),to = metadata$state1)
write.csv(expr_data,"output/Early_high_risk_Lasso_gene_expression.csv")

## 晚发高危特征
## Lasso
seu_lum$state1 = ifelse(seu_lum$state=="Late_high_risk","Late_high_risk","Others")
Idents(seu_lum) <- "state1"
diffgenes <- FindMarkers(seu_lum, 
                         ident.1 = "Late_high_risk",
                         ident.2 = "Others", 
                         logfc.threshold = 0)
markers <- diffgenes[diffgenes$p_val_adj < 0.01 & !grepl("^MT", rownames(diffgenes)) & !grepl("^ENSG", rownames(diffgenes))  & !grepl("^LINC", rownames(diffgenes))& !grepl("^MIR", rownames(diffgenes)) &diffgenes$avg_log2FC > 0 , ]

expr_genes_matched <- rownames(markers)
expr_data <- GetAssayData(seu_lum, slot = "data", assay = "RNA")
expr_data <- as.matrix(expr_data)
expr_data = expr_data[expr_genes_matched,]
expr_data = as.data.frame(t(expr_data))

## x和y行名已经对齐
y <- ifelse(seu_lum@meta.data$state1 == "Late_high_risk", 1, 0)
X <- expr_data[rownames(seu_lum@meta.data), ]

## 标准化
scaled_X <- scale(X)

## Lasson
set.seed(123)
cvfit <- cv.glmnet(x = as.matrix(scaled_X), y = y, alpha = 1, nfolds = 10,standardize = F)
plot(cvfit)

lasso_model <- glmnet(x = as.matrix(scaled_X), y = y, alpha = 1,standardize = F)
plot(lasso_model, xvar = "lambda", label = F)
abline(v = log(cvfit$lambda.min), col = "red", lty = 2, lwd = 2)
abline(v = log(cvfit$lambda.1se), col = "red", lty = 1, lwd = 2)

## lambda.1se：特征数量更少，不容易过拟合 lambda.min：准确性更高，纳入的变量更多
coef_1se <- coef(cvfit, s = "lambda.1se")
# coef_1se <- coef(cvfit, s = "lambda.min")

coef_df <- as.data.frame(as.matrix(coef_1se))
colnames(coef_df) <- "coefficient"
coef_df$feature <- rownames(coef_df)
coef_df <- coef_df %>% filter(feature != "(Intercept)")

selected_genes <- coef_df %>% filter(coefficient != 0) %>% arrange(desc(abs(coefficient)))
selected_genes_list <- selected_genes$feature
coef_vis <- selected_genes %>%
  mutate(feature = factor(feature, levels = feature[order(coefficient)]))

ggplot(coef_vis, aes(x = feature, y = coefficient)) +
  geom_col(fill = "black") + 
  coord_flip() +
  theme_classic(base_size = 12) +
  labs(x = NULL, y = "LASSO coefficient (lambda.1se)",
       title = paste0("LASSO selected features (n=", nrow(coef_vis), ")")) +
  theme(axis.text = element_text(color="black"))

genelist = coef_vis[,2,drop = F]
write.csv(genelist,"output/Late_high_risk_genelist.csv")

expr_data <- GetAssayData(seu_lum, slot = "data", assay = "RNA")
expr_data <- as.matrix(expr_data)
expr_data = expr_data[selected_genes_list,]
expr_data = as.data.frame(t(expr_data))
library(plyr)
metadata = seu_lum@meta.data
expr_data$group = mapvalues(x = rownames(expr_data),from = rownames(metadata),to = metadata$state1)
write.csv(expr_data,"output/Late_high_risk_Lasso_gene_expression.csv")
