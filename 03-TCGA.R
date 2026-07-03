rm(list = ls())
library(dplyr)
library(tidyr)
library(GSVA)
library(tibble)

## NA结果在TCGA的验证
module = data.table::fread("resource/module.csv",data.table = F)
sig = module[-1,]

load(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/TCGA_PRAD_TPM_CancerOnly.Rdata")
data <- as.matrix(as.data.frame(t(data)))

NA_data = data.frame(row.names = colnames(data))

for (i in 1:6) {
  print(i)
  sig1 = filter(sig,V1 == names(table(sig$V1))[i])
  sig1 <- list(sig1$V2)
  names(sig1) <- names(table(sig$V1))[i]
  gsva_data <- gsva(data,sig1, method = "ssgsea")
  gsva_data <- as.data.frame(t(gsva_data))
  if (identical(rownames(NA_data),rownames(gsva_data))==F) {
    gsva_data = gsva_data[rownames(NA_data),]
  }
  NA_data = cbind(NA_data,gsva_data)
}

## Late_high_risk
module = data.table::fread("output/Late_high_risk_genelist.csv",data.table = F)
sig = module[-1,]
sig1 <- list(sig$V2)
names(sig1) <- "Late_high_risk"

load(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/TCGA_PRAD_TPM_CancerOnly.Rdata")
data <- as.matrix(as.data.frame(t(data)))
gsva_data <- gsva(data,sig1, method = "ssgsea")
gsva_data <- as.data.frame(t(gsva_data))
gsva_data = gsva_data[rownames(NA_data),,drop=F]
NA_data = cbind(NA_data,gsva_data)

## Early_high_risk
module = data.table::fread("output/Early_High_risk_genelist.csv",data.table = F)
sig = module[-1,]
sig1 <- list(sig$V1)
names(sig1) <- "Early_high_risk"

load(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/TCGA_PRAD_TPM_CancerOnly.Rdata")
data <- as.matrix(as.data.frame(t(data)))
gsva_data <- gsva(data,sig1, method = "ssgsea")
gsva_data <- as.data.frame(t(gsva_data))
gsva_data = gsva_data[rownames(NA_data),,drop=F]
NA_data = cbind(NA_data,gsva_data)

## clean data & classfication
load(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/TCGA-PRAD_clinical.Rdata")
clinical$age_at_diagnosis = floor(clinical$age_at_diagnosis / 365)
## 早发以及高危的定义：早发(<66)，晚发(>75)，高危：PSA>20/PT>PT3/Gleason>=4+4
clinical = select(clinical,c("age_at_diagnosis","submitter_id","primary_gleason_grade","secondary_gleason_grade","ajcc_pathologic_t"))
clinical$primary_gleason_grade = gsub("[a-zA-Z\\s]+","",clinical$primary_gleason_grade)
clinical$secondary_gleason_grade = gsub("[a-zA-Z\\s]+","",clinical$secondary_gleason_grade)
clinical$Gleason = paste0(clinical$primary_gleason_grade,"+",clinical$secondary_gleason_grade)
clinical$Gleason = gsub("\\s","",clinical$Gleason)

library(plyr)
NA_data$submitter_id = substr(rownames(NA_data),1,12)
NA_data$age = mapvalues(x = NA_data$submitter_id,
                        from = clinical$submitter_id,
                        to = clinical$age_at_diagnosis)
NA_data$Gleason = mapvalues(x = NA_data$submitter_id,
                        from = clinical$submitter_id,
                        to = clinical$Gleason)
NA_data$stage = mapvalues(x = NA_data$submitter_id,
                            from = clinical$submitter_id,
                            to = clinical$ajcc_pathologic_t)

NA_data <- filter(NA_data, !is.na(age))
NA_data$submitter_id <- make.unique(NA_data$submitter_id, sep = "_")
NA_data$age_state = ifelse(NA_data$age>66,"Late","Early")
NA_data$risk_state = ifelse(NA_data$Gleason %in% c("4+4","4+5","5+4","3+5","5+3","5+5")|NA_data$stage %in% c("T3a","T3b","T4"),"high_risk","low_risk")
NA_data$state = paste(NA_data$age_state,NA_data$risk_state,sep = "_")
NA_data$risk_state = ifelse(NA_data$Gleason %in% c("4+4","4+5","5+4","3+5","5+3","5+5")|NA_data$stage %in% c("T3a","T3b","T4"),"High_risk","Low_risk")

##NA结果
## age_state
data = select(NA_data,c("age_state",names(table(sig$V1))))
colnames(data)[1] <- "group"
data <- data %>% 
  pivot_longer(cols=-1,
               names_to= "module",
               values_to = "expression")
my_comparisons <- list(
  c("Early", "Late"))

library(ggpubr)
ggplot(data = data, aes(x = group, y = expression, fill = group)) +
  # 箱型图 - 移除中位数线，调整外观
  geom_boxplot(
    fatten = NULL,          # 完全移除中位数线
    width = 0.6,            # 调整箱型图宽度
    alpha = 0.8,            # 半透明效果
    outlier.shape = 16,     # 离群点形状
    outlier.size = 1.5,     # 离群点大小
    outlier.alpha = 0.6,    # 离群点透明度
    color = "gray30"        # 边框颜色
  ) +
  
  # 数据点 - 调整美观度
  geom_jitter(
    size = 1.2,             # 稍大的点
    width = 0.15,           # 减少横向扩散
    alpha = 0.5,            # 半透明
    color = "black"         # 统一颜色
  ) +
  
  # 平均值标记 - 更突出
  stat_summary(
    fun = mean, 
    geom = "point", 
    shape = 18,             # 菱形形状
    size = 4,               # 更大的标记
    color = "red",          # 醒目颜色
    fill = "red",           # 填充色
    stroke = 1              # 边框粗细
  ) +
  
  # 显著性检验
  stat_compare_means(
    comparisons = my_comparisons, 
    label = "p.signif", 
    method = "t.test",
    size = 3,               # 调整标签大小
    vjust = 0.5             # 垂直位置微调
  ) +
  
  # 分面
  facet_grid(. ~ module) +
  
  # 主题美化
  theme_bw(base_size = 11) +  # 基础字体大小
  theme(
    axis.text = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 10, face = "bold"),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    strip.background = element_rect(fill = "gray95"),
    strip.text = element_text(size = 9, face = "bold"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  
  # 颜色方案
  scale_fill_brewer(palette = "Pastel1") +  # 柔和的配色
  
  # 标签
  labs(
    x = "Group",
    y = "Expression",
    fill = "Group"
  )+ggsci::scale_fill_d3("category20") 

## state分组
data = select(NA_data,c("state",names(table(sig$V1))))
colnames(data)[1] <- "group"
data <- data %>% 
  pivot_longer(cols=-1,
               names_to= "module",
               values_to = "expression")
my_comparisons <- list(
  c("Early_high_risk", "Early_low_risk"),c("Early_high_risk","Late_high_risk"),c("Early_high_risk","Late_low_risk"),c("Early_low_risk","Late_high_risk"),
  c("Early_low_risk","Late_low_risk"),c("Late_high_risk","Late_low_risk"))

library(ggpubr)
ggplot(data = data, aes(x = group, y = expression, fill = group)) +
  # 箱型图 - 移除中位数线，调整外观
  geom_boxplot(
    fatten = NULL,          # 完全移除中位数线
    width = 0.6,            # 调整箱型图宽度
    alpha = 0.8,            # 半透明效果
    outlier.shape = 16,     # 离群点形状
    outlier.size = 1.5,     # 离群点大小
    outlier.alpha = 0.6,    # 离群点透明度
    color = "gray30"        # 边框颜色
  ) +
  
  # 数据点 - 调整美观度
  geom_jitter(
    size = 1.2,             # 稍大的点
    width = 0.15,           # 减少横向扩散
    alpha = 0.5,            # 半透明
    color = "black"         # 统一颜色
  ) +
  
  # 平均值标记 - 更突出
  stat_summary(
    fun = mean, 
    geom = "point", 
    shape = 18,             # 菱形形状
    size = 4,               # 更大的标记
    color = "red",          # 醒目颜色
    fill = "red",           # 填充色
    stroke = 1              # 边框粗细
  ) +
  
  # 显著性检验
  stat_compare_means(
    comparisons = my_comparisons, 
    label = "p.signif", 
    method = "t.test",
    size = 3,               # 调整标签大小
    vjust = 0.5             # 垂直位置微调
  ) +
  
  # 分面
  facet_grid(. ~ module) +
  
  # 主题美化
  theme_bw(base_size = 11) +  # 基础字体大小
  theme(
    axis.text = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 10, face = "bold"),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    strip.background = element_rect(fill = "gray95"),
    strip.text = element_text(size = 9, face = "bold"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  
  # 颜色方案
  scale_fill_brewer(palette = "Pastel1") +  # 柔和的配色
  
  # 标签
  labs(
    x = "Group",
    y = "Expression",
    fill = "Group"
  )+ggsci::scale_fill_d3("category20") 

## Early_high_risk
## age_state
data = select(NA_data,c("age_state","Early_high_risk"))
colnames(data)[1] <- "group"
data <- data %>% 
  pivot_longer(cols=-1,
               names_to= "module",
               values_to = "expression")

my_comparisons <- list(
  c("Early", "Late"))

library(ggpubr)
ggplot(data = data, aes(x = group, y = expression, fill = group)) +
  # 箱型图 - 移除中位数线，调整外观
  geom_boxplot(
    fatten = NULL,          # 完全移除中位数线
    width = 0.6,            # 调整箱型图宽度
    alpha = 0.8,            # 半透明效果
    outlier.shape = 16,     # 离群点形状
    outlier.size = 1.5,     # 离群点大小
    outlier.alpha = 0.6,    # 离群点透明度
    color = "gray30"        # 边框颜色
  ) +
  
  # 数据点 - 调整美观度
  geom_jitter(
    size = 1.2,             # 稍大的点
    width = 0.15,           # 减少横向扩散
    alpha = 0.5,            # 半透明
    color = "black"         # 统一颜色
  ) +
  
  # 平均值标记 - 更突出
  stat_summary(
    fun = mean, 
    geom = "point", 
    shape = 18,             # 菱形形状
    size = 4,               # 更大的标记
    color = "red",          # 醒目颜色
    fill = "red",           # 填充色
    stroke = 1              # 边框粗细
  ) +
  
  # 显著性检验
  stat_compare_means(
    comparisons = my_comparisons, 
    label = "p.signif", 
    method = "t.test",
    size = 3,               # 调整标签大小
    vjust = 0.5             # 垂直位置微调
  ) +
  
  # 分面
  facet_grid(. ~ module) +
  
  # 主题美化
  theme_bw(base_size = 11) +  # 基础字体大小
  theme(
    axis.text = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 10, face = "bold"),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    strip.background = element_rect(fill = "gray95"),
    strip.text = element_text(size = 9, face = "bold"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  
  # 颜色方案
  scale_fill_brewer(palette = "Pastel1") +  # 柔和的配色
  
  # 标签
  labs(
    x = "Group",
    y = "Expression",
    fill = "Group"
  )+ggsci::scale_fill_d3("category20") 

## state
data = select(NA_data,c("state","Early_high_risk"))
colnames(data)[1] <- "group"
data <- data %>% 
  pivot_longer(cols=-1,
               names_to= "module",
               values_to = "expression")

my_comparisons <- list(
  c("Early_high_risk", "Early_low_risk"),c("Early_high_risk","Late_high_risk"),c("Early_high_risk","Late_low_risk"),c("Early_low_risk","Late_high_risk"),
  c("Early_low_risk","Late_low_risk"),c("Late_high_risk","Late_low_risk"))

ggplot(data = data, aes(x = group, y = expression, fill = group)) +
  # 箱型图 - 移除中位数线，调整外观
  geom_boxplot(
    fatten = NULL,          # 完全移除中位数线
    width = 0.6,            # 调整箱型图宽度
    alpha = 0.8,            # 半透明效果
    outlier.shape = 16,     # 离群点形状
    outlier.size = 1.5,     # 离群点大小
    outlier.alpha = 0.6,    # 离群点透明度
    color = "gray30"        # 边框颜色
  ) +
  
  # 数据点 - 调整美观度
  geom_jitter(
    size = 1.2,             # 稍大的点
    width = 0.15,           # 减少横向扩散
    alpha = 0.5,            # 半透明
    color = "black"         # 统一颜色
  ) +
  
  # 平均值标记 - 更突出
  stat_summary(
    fun = mean, 
    geom = "point", 
    shape = 18,             # 菱形形状
    size = 4,               # 更大的标记
    color = "red",          # 醒目颜色
    fill = "red",           # 填充色
    stroke = 1              # 边框粗细
  ) +
  
  # 显著性检验
  stat_compare_means(
    comparisons = my_comparisons, 
    label = "p.signif", 
    method = "t.test",
    size = 3,               # 调整标签大小
    vjust = 0.5             # 垂直位置微调
  ) +
  
  # 分面
  facet_grid(. ~ module) +
  
  # 主题美化
  theme_bw(base_size = 11) +  # 基础字体大小
  theme(
    axis.text = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 10, face = "bold"),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    strip.background = element_rect(fill = "gray95"),
    strip.text = element_text(size = 9, face = "bold"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  
  # 颜色方案
  scale_fill_brewer(palette = "Pastel1") +  # 柔和的配色
  
  # 标签
  labs(
    x = "Group",
    y = "Expression",
    fill = "Group"
  )+ggsci::scale_fill_d3("category20") 

## Late_high_risk
## age_state
data = select(NA_data,c("age_state","Late_high_risk"))
colnames(data)[1] <- "group"
data <- data %>% 
  pivot_longer(cols=-1,
               names_to= "module",
               values_to = "expression")

my_comparisons <- list(
  c("Early", "Late"))

ggplot(data = data, aes(x = group, y = expression, fill = group)) +
  # 箱型图 - 移除中位数线，调整外观
  geom_boxplot(
    fatten = NULL,          # 完全移除中位数线
    width = 0.6,            # 调整箱型图宽度
    alpha = 0.8,            # 半透明效果
    outlier.shape = 16,     # 离群点形状
    outlier.size = 1.5,     # 离群点大小
    outlier.alpha = 0.6,    # 离群点透明度
    color = "gray30"        # 边框颜色
  ) +
  
  # 数据点 - 调整美观度
  geom_jitter(
    size = 1.2,             # 稍大的点
    width = 0.15,           # 减少横向扩散
    alpha = 0.5,            # 半透明
    color = "black"         # 统一颜色
  ) +
  
  # 平均值标记 - 更突出
  stat_summary(
    fun = mean, 
    geom = "point", 
    shape = 18,             # 菱形形状
    size = 4,               # 更大的标记
    color = "red",          # 醒目颜色
    fill = "red",           # 填充色
    stroke = 1              # 边框粗细
  ) +
  
  # 显著性检验
  stat_compare_means(
    comparisons = my_comparisons, 
    label = "p.signif", 
    method = "t.test",
    size = 3,               # 调整标签大小
    vjust = 0.5             # 垂直位置微调
  ) +
  
  # 分面
  facet_grid(. ~ module) +
  
  # 主题美化
  theme_bw(base_size = 11) +  # 基础字体大小
  theme(
    axis.text = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 10, face = "bold"),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    strip.background = element_rect(fill = "gray95"),
    strip.text = element_text(size = 9, face = "bold"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  
  # 颜色方案
  scale_fill_brewer(palette = "Pastel1") +  # 柔和的配色
  
  # 标签
  labs(
    x = "Group",
    y = "Expression",
    fill = "Group"
  )+ggsci::scale_fill_d3("category20") 

## state
data = select(NA_data,c("state","Late_high_risk"))
colnames(data)[1] <- "group"
data <- data %>% 
  pivot_longer(cols=-1,
               names_to= "module",
               values_to = "expression")

my_comparisons <- list(
  c("Early_high_risk", "Early_low_risk"),c("Early_high_risk","Late_high_risk"),c("Early_high_risk","Late_low_risk"),c("Early_low_risk","Late_high_risk"),
  c("Early_low_risk","Late_low_risk"),c("Late_high_risk","Late_low_risk"))

ggplot(data = data, aes(x = group, y = expression, fill = group)) +
  # 箱型图 - 移除中位数线，调整外观
  geom_boxplot(
    fatten = NULL,          # 完全移除中位数线
    width = 0.6,            # 调整箱型图宽度
    alpha = 0.8,            # 半透明效果
    outlier.shape = 16,     # 离群点形状
    outlier.size = 1.5,     # 离群点大小
    outlier.alpha = 0.6,    # 离群点透明度
    color = "gray30"        # 边框颜色
  ) +
  
  # 数据点 - 调整美观度
  geom_jitter(
    size = 1.2,             # 稍大的点
    width = 0.15,           # 减少横向扩散
    alpha = 0.5,            # 半透明
    color = "black"         # 统一颜色
  ) +
  
  # 平均值标记 - 更突出
  stat_summary(
    fun = mean, 
    geom = "point", 
    shape = 18,             # 菱形形状
    size = 4,               # 更大的标记
    color = "red",          # 醒目颜色
    fill = "red",           # 填充色
    stroke = 1              # 边框粗细
  ) +
  
  # 显著性检验
  stat_compare_means(
    comparisons = my_comparisons, 
    label = "p.signif", 
    method = "t.test",
    size = 3,               # 调整标签大小
    vjust = 0.5             # 垂直位置微调
  ) +
  
  # 分面
  facet_grid(. ~ module) +
  
  # 主题美化
  theme_bw(base_size = 11) +  # 基础字体大小
  theme(
    axis.text = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 10, face = "bold"),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    strip.background = element_rect(fill = "gray95"),
    strip.text = element_text(size = 9, face = "bold"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  
  # 颜色方案
  scale_fill_brewer(palette = "Pastel1") +  # 柔和的配色
  
  # 标签
  labs(
    x = "Group",
    y = "Expression",
    fill = "Group"
  )+ggsci::scale_fill_d3("category20") 

## 生存
library(ggstatsplot)
library(survival)
library(survminer)
library(glue)
library(gridExtra)
clinical <- data.table::fread(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/survival_PRAD_survival.txt",data.table = F)
clinical$num <- ifelse(substr(clinical$sample,14,15)=="01","Tum","Nor")

NA_data$sample = substr(rownames(NA_data),1,15)
clinical <- merge(NA_data,clinical,by="sample")

## age_state
df_clean <- clinical %>%
  filter(!is.na(PFI))
group <- clinical$age_state
sfit_pfs <- survfit(Surv(PFI.time, PFI)~group, data=df_clean)

ggsurvplot(
  sfit_pfs,
  conf.int = FALSE,
  pval = TRUE,
  title = "age_state",
  palette = "jco", 
  ggtheme = theme_classic() + 
    theme(plot.title = element_text(hjust = 0.5))
)

## state
df_clean <- clinical %>%
  filter(!is.na(PFI)) %>%
  mutate(
    group = factor(
      state, 
      levels = c("Early_high_risk", "Early_low_risk", "Late_high_risk", "Late_low_risk")
    )
  )

sfit_pfs <- survfit(Surv(PFI.time, PFI) ~ group, data = df_clean)

pw <- pairwise_survdiff(Surv(PFI.time, PFI) ~ group, data = df_clean, p.adjust.method = "BH")

format_p <- function(p) {
  ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
}

pw_res <- as.data.frame(as.table(pw$p.value)) %>%
  filter(!is.na(Freq)) %>%
  mutate(label = paste0(Var1, " vs ", Var2, ": ", format_p(Freq)))
pairwise_txt <- paste(pw_res$label, collapse = "\n")

ggsurvplot(
  sfit_pfs,
  conf.int = FALSE,
  pval = pairwise_txt,       # 核心修改：只传入两两比较的文本
  pval.size = 3.5,           # 文字较多，稍微调小字号避免重叠
  pval.coord = c(0, 0.1),   # 调整位置 (x, y)，确保在左下角起步
  title = "state",
  palette = "jco", 
  legend.labs = c("Early_high_risk", "Early_low_risk", "Late_high_risk", "Late_low_risk"),
  ggtheme = theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
)

## 差异分析
load(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/TCGA_PRAD_count.Rdata")
library(tibble)
expr_df <- count_matrix
expr_df <- as.data.frame(expr_df)
expr_df <- rownames_to_column(expr_df,"gene_id")

####去掉点
expr_df_nopoint <- expr_df %>%
  tidyr::separate(gene_id,into = c("gene_id"),sep="\\.")

####ID转换
load(file = "C:/Users/Administrator/Desktop/R_Date/resource/gtf_df.Rda")
mRNA_exprSet <- gtf_df %>%
  dplyr::filter(type=="gene",gene_biotype=="protein_coding") %>% #筛选gene,和编码指标
  dplyr::select(gene_name,gene_id) %>%
  dplyr::inner_join(expr_df_nopoint,by ="gene_id") %>% 
  select(-gene_id)

###重复基因名
mRNA_exprSet <- mRNA_exprSet %>% mutate(AEV=rowMeans(.[,-1])) %>% 
  arrange(desc(AEV)) %>% 
  distinct(gene_name,.keep_all = T) %>% 
  select(-"AEV") 
mRNA_exprSet <- mRNA_exprSet[rowSums(is.na(mRNA_exprSet)) == 0, ]

##metadata创建+数据筛选
metadata <- data.frame(TCGA_id =colnames(mRNA_exprSet)[-1])
metadata$group <- mapvalues(metadata$TCGA_id,from = rownames(NA_data),to =NA_data$age_state)
metadata = filter(metadata,group %in% c("Early","Late"))
tmp = select(mRNA_exprSet,c("gene_name",metadata$TCGA_id))

library(DESeq2)
mycounts <- tmp
dds <-DESeqDataSetFromMatrix(countData=mycounts,
                             colData=metadata,
                             design=~group,
                             tidy=TRUE)
dds <- DESeq(dds)
nrow(dds)

dds <- dds[rowSums(counts(dds))>1,]
nrow(dds)

vsd <- vst(dds, blind = FALSE)
plotPCA(vsd,"group")
exprSet_vst <- as.data.frame(assay(vsd))
dds <- DESeq(dds)
### 依次是，1.分组信息(metadata中的列) 2.处理组，3.对照组
contrast=c("group", "Early", "Late")
dd1 <- results(dds, contrast=contrast, alpha = 0.05)
plotMA(dd1, ylim=c(-5,5))
dd2 <- lfcShrink(dds,contrast=contrast, res=dd1,type="ashr")
plotMA(dd2, ylim=c(-5,5))
res <- dd2 %>% 
  as.data.frame() %>% 
  rownames_to_column("gene_id") 
colnames(res) <- c("gene_id","AveExpr","logFC","lfcSE","P.Value","adj.P.Val")

library(clusterProfiler)
diffgenes = res
diffgenes$gene <- diffgenes$gene_id
gid <- bitr(unique(diffgenes$gene), 'SYMBOL', 'ENTREZID', OrgDb= 'org.Hs.eg.db')
colnames(gid)[1] <- "gene"
diffgenes <- merge(diffgenes, gid, by='gene')

gene_df <- diffgenes
geneList <- gene_df$logFC
names(geneList) =  gene_df$gene
geneList = sort(geneList, decreasing = TRUE)
head(geneList)
genesets <- read.gmt("resource/h.all.v2022.1.Hs.symbols.gmt")
genesets  <- read.gmt("resource/c2.cp.kegg.v2022.1.Hs.symbols.gmt")
genesets  <- read.gmt("resource/c5.go.bp.v2024.1.Hs.symbols.gmt")

y <- GSEA(geneList,TERM2GENE = genesets)
yd <- as.data.frame(y)

##炫酷一点
ggplot(y, showCategory = 30, aes(NES, forcats::fct_reorder(Description, NES))) + 
  geom_segment(aes(xend=0, yend = Description)) +
  geom_point(aes(color=p.adjust, size = Count)) +
  scale_color_viridis_c(guide=guide_colorbar(reverse=TRUE)) +
  ##scale_color_continuous(low='red', high='blue', guide=guide_colorbar(reverse=TRUE))+
  scale_size_continuous(range=c(2, 10)) +
  theme_bw() + 
  xlab("Normalized Enrichment Score") +
  ylab(NULL)+
  ggtitle("CRPC Like Cancer Cell vs other Cancer Cell")+
  theme(plot.title = element_text(hjust = 0.5))
