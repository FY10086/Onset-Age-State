## RAPGEF6 在TCGA的验证
library(Seurat)
library(dplyr)
library(tidyr)
library(Nebulosa)
library(glue)

## Single cell
seu_lum = qs::qread("output/lum.qs")
gene = "RAPGEF6"
FeaturePlot(seu_lum,features = gene,reduction = "umap.harmony") + plot_density(seu_lum,features = gene,reduction = "umap.harmony")

tmp = FetchData(seu_lum,c("state",gene))
colnames(tmp)[1] = "group"
tmp <- tmp %>% 
  pivot_longer(cols=-1,
               names_to= "gene",
               values_to = "expression")
my_comparisons <- list(
  c("Early_high_risk", "Early_low_risk"),c("Early_high_risk","Late_high_risk"),c("Early_high_risk","Late_low_risk"),c("Early_low_risk","Late_high_risk"),
  c("Early_low_risk","Late_low_risk"),c("Late_high_risk","Late_low_risk"))

library(ggpubr)
ggplot(data = plot_data, aes(x = group, y = expression, fill = group)) +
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
  facet_grid(. ~ gene) +
  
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

## TCGA中单基因验证
## clean data & classfication
load(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/TCGA-PRAD_clinical.Rdata")
clinical$age_at_diagnosis = floor(clinical$age_at_diagnosis / 365)
## 早发以及高危的定义：早发(<66)，晚发(>75)，高危：PSA>20/PT>PT3/Gleason>=4+4
clinical = select(clinical,c("age_at_diagnosis","submitter_id","primary_gleason_grade","secondary_gleason_grade","ajcc_pathologic_t"))
clinical$primary_gleason_grade = gsub("[a-zA-Z\\s]+","",clinical$primary_gleason_grade)
clinical$secondary_gleason_grade = gsub("[a-zA-Z\\s]+","",clinical$secondary_gleason_grade)
clinical$Gleason = paste0(clinical$primary_gleason_grade,"+",clinical$secondary_gleason_grade)
clinical$Gleason = gsub("\\s","",clinical$Gleason)

clinical <- filter(clinical, !is.na(age_at_diagnosis))
clinical$submitter_id <- make.unique(clinical$submitter_id, sep = "_")
clinical$age_state = ifelse(clinical$age_at_diagnosis>66,"Late","Early")
clinical$risk_state = ifelse(clinical$Gleason %in% c("4+4","4+5","5+4","3+5","5+3","5+5")|clinical$ajcc_pathologic_t %in% c("T3a","T3b","T4"),"high_risk","low_risk")
clinical$state = paste(clinical$age_state,clinical$risk_state,sep = "_")
clinical$risk_state = ifelse(clinical$Gleason %in% c("4+4","4+5","5+4","3+5","5+3","5+5")|clinical$ajcc_pathologic_t %in% c("T3a","T3b","T4"),"High_risk","Low_risk")

load(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/TCGA_PRAD_count.Rdata")
data <- count_matrix
data = as.data.frame(t(data))
data$submitter_id = substr(rownames(data),1,12)
data$state_tum = ifelse(substr(rownames(data),14,15)=="01","Tum","Nor")
index = intersect(data$submitter_id,clinical$submitter_id)
data = filter(data,submitter_id %in% index)
data = dplyr::select(data,c("submitter_id","state_tum"))
clinical = filter(clinical,submitter_id %in% index)

library(plyr)
data$risk_state = mapvalues(x = data$submitter_id,
                     from = clinical$submitter_id,
                     to = clinical$risk_state)
data$state = mapvalues(x = data$submitter_id,
                            from = clinical$submitter_id,
                            to = clinical$state)
data$age_state = mapvalues(x = data$submitter_id,
                       from = clinical$submitter_id,
                       to = clinical$age_state)
data1 = data

## 肿瘤中EOPC和LOPC对比
load(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/TCGA_PRAD_TPM_CancerOnly.Rdata")
tmp = filter(data1,state_tum == "Tum")
data = data[rownames(tmp),]
data$group = mapvalues(x = rownames(data),
                       from = rownames(tmp),
                       to = tmp$state)
plot_data = select(data,c("group",gene))

plot_data <- plot_data %>% 
  pivot_longer(cols=-1,
               names_to= "gene",
               values_to = "expression")
my_comparisons <- list(
  c("Early_high_risk", "Early_low_risk"),c("Early_high_risk","Late_high_risk"),c("Early_high_risk","Late_low_risk"),c("Early_low_risk","Late_high_risk"),
  c("Early_low_risk","Late_low_risk"),c("Late_high_risk","Late_low_risk"))

library(ggpubr)
ggplot(data = plot_data, aes(x = group, y = expression, fill = group)) +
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
  facet_grid(. ~ gene) +
  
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

## 所有肿瘤癌和癌旁
load(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/TCGA_PRAD_TPM_Allgroup.RData")
mRNA_exprSet = mRNA_exprSet[rownames(data1),]
mRNA_exprSet$group = mapvalues(x = rownames(mRNA_exprSet),
                               from = rownames(data1),
                               to = data1$state_tum)
plot_data = select(mRNA_exprSet,c("group",gene))

plot_data <- plot_data %>% 
  pivot_longer(cols=-1,
               names_to= "gene",
               values_to = "expression")
my_comparisons <- list(
  c("Tum", "Nor"))

library(ggpubr)
ggplot(data = plot_data, aes(x = group, y = expression, fill = group)) +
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
  facet_grid(. ~ gene) +
  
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

## EOPC中癌和癌旁对比
tmp = filter(data1,state == "Late_high_risk")
mRNA_exprSet = mRNA_exprSet[rownames(tmp),]
mRNA_exprSet$group = mapvalues(x = rownames(mRNA_exprSet),
                               from = rownames(tmp),
                               to = tmp$state_tum)
plot_data = select(mRNA_exprSet,c("group",gene))
plot_data <- plot_data %>% 
  pivot_longer(cols=-1,
               names_to= "gene",
               values_to = "expression")
ggplot(data = plot_data, aes(x = group, y = expression, fill = group)) +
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
  facet_grid(. ~ gene) +
  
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
rm(list = setdiff(ls(),"gene"))
clinical <- data.table::fread(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/survival_PRAD_survival.txt",data.table = F)
clinical$num <- ifelse(substr(clinical$sample,14,15)=="01","Tum","Nor")

load(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/TCGA_PRAD_TPM_CancerOnly.Rdata")
data <-  data[,gene,drop=F]
data$sample <- substr(rownames(data),1,15)
clinical <- merge(data,clinical,by="sample")

library(survival)
library(survminer)
library(glue)
df_clean <- clinical %>%
  filter(!is.na(PFI))
group_pfs <- ifelse(df_clean$RAPGEF6>median(df_clean$RAPGEF6),'high','low')
sfit_pfs <- survfit(Surv(PFI.time, PFI)~group_pfs, data=df_clean)

ggsurvplot(
  sfit_pfs,
  conf.int = FALSE,
  pval = TRUE,
  title = "RAPGEF6",
  palette = "jco", 
  ggtheme = theme_classic() + 
    theme(plot.title = element_text(hjust = 0.5))
)

