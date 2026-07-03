### SMR格式转换
########################################### openGWAS
rm(list=ls())
library(dplyr)
library(tidyr)
library(data.table)
library(gwasglue)
library(TwoSampleMR)
library(VariantAnnotation)
library(gwasglue)

# 输入文件
infile="raw/prostate_cancer/ieu-b-4809.vcf.gz"                     # 这里定义了输入的VCF格式文件
diseaseName="Prostate cancer"               #疾病名称
outputname = gsub(".vcf.gz",".csv",infile)

# 读取输入文件,并进行格式转换
out_data_MR <- readVcf(infile) %>% 
  gwasvcf_to_TwoSampleMR(type = "outcome")
head(out_data_MR)
out_data_MR$samplesize.outcome = 191757    ## 自己记录一下sample数目
# 数据写入CSV文件
fwrite(out_data_MR, outputname) # 将过滤后的结果写入CSV文件

library(data.table)
biofsci=fread(outputname)
biofsci1=data.frame(SNP=biofsci$SNP,
                    A1=biofsci$effect_allele.outcome,
                    A2=biofsci$other_allele.outcome,
                    freq=biofsci$eaf.outcome,
                    b=biofsci$beta.outcome,
                    se=biofsci$se.outcome,
                    p=biofsci$pval.outcome,
                    n=biofsci$samplesize.outcome)

# 删除所有含NA的行
biofsci1 = na.omit(biofsci1)
# 删除SNP列为空的行
biofsci1 <- biofsci1[!is.na(biofsci1$SNP) & biofsci1$SNP != "", ]
biofsci1 <- as.data.table(biofsci1)

# 找到包含多个 SNP ID 的行
split_snp_rows <- biofsci1[grep(",", SNP), ]

# 拆分 SNP ID 并展开为长格式
# 列出除 SNP 列以外的所有列名
other_columns <- setdiff(names(biofsci1), "SNP")

## 不一定有
expanded_data <- split_snp_rows[, .(SNP = unlist(strsplit(SNP, ","))), by = other_columns]

# 合并未拆分的行和拆分后的行
# 没有expanded_data
final_data <- biofsci1[!grep(",", SNP), ]
# 有expanded_data
final_data <- rbindlist(list(biofsci1[!grep(",", SNP), ], expanded_data), use.names = TRUE)

# 1. 标记重复 SNP
duplicated_snps <- final_data[duplicated(SNP) | duplicated(SNP, fromLast = TRUE), ]

# 2. 检查并处理常见碱基的 SNP
common_snps <- duplicated_snps[A1 %in% c("A", "C", "G", "T") & A2 %in% c("A", "C", "G", "T")]

# 按 p 值排序，保留 p 值最小的记录
final_data <- final_data[order(SNP, p)]
final_data <- final_data[!duplicated(SNP)]

# 3. 处理插入/缺失（Indel）
indels <- duplicated_snps[!A1 %in% c("A", "C", "G", "T") | !A2 %in% c("A", "C", "G", "T")]

# 对插入/缺失 SNP 进行单独保留或筛选
final_data <- rbind(final_data, indels)

# 4. 检查 SNP 的频率和效应值差异，并保留 A1 和 A2
final_data <- final_data[, .(
  A1 = A1[1],        # 保留第一个出现的 A1
  A2 = A2[1],        # 保留第一个出现的 A2
  freq = mean(freq), # 计算频率的均值
  b = mean(b),       # 计算效应值的均值
  se = mean(se),     # 计算标准误的均值
  p = min(p),        # 保留最小的 p 值
  n = mean(n)        # 计算样本量的均值
), by = SNP]

fwrite(biofsci1,"SMR_out_gwas.ma",sep = "\t",quote = F,row.names = F)

############################################# SMR

## 先运行SMR，获得multiple.smr

library(data.table)
biofsci=fread("C:/Users/Administrator/Desktop/R_Date/GWAS/SMR/multiple.smr")

## p_SMR<0.05,p_HEIDI>0.05
biofsci$or=exp(biofsci$b_SMR)
biofsci$lci=exp(biofsci$b_SMR-1.96*biofsci$se_SMR)

biofsci$uci=exp(biofsci$b_SMR+1.96*biofsci$se_SMR)

fwrite(biofsci,"SMR_multiple.csv")

## 可视化
# 森林图
library(ggplot2)
p_forest <- ggplot(biofsci, aes(x = or, y = reorder(Gene, or))) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
    geom_errorbarh(aes(xmin = lci, xmax = uci), height = 0.2, color = "#2c3e50") +
    geom_point(aes(color = p_SMR < 0.05), size = 3) +
    scale_color_manual(values = c("TRUE" = "#e74c3c", "FALSE" = "#3498db"),
                       labels = c("TRUE" = "p_SMR < 0.05 & p_HEIDI>0.05", "FALSE" = "Other"), name = "Significance") +
    labs(title = "SMR Analysis",
         x = "Odds Ratio (95% CI)", y = "Gene") +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      legend.position = "bottom"
    )
  
  print(p_forest)
