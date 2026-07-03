library(dplyr)
library(tidyr)
library(tibble)

## 数据清洗
sur = data.table::fread("clin/clin.csv",data.table = F)
sur$age_state = ifelse(sur$Late_onset == "0","Early","Late")
sur$state = case_when(sur$group == "1" ~ "Early_low_risk",
                      sur$group == "2" ~ "Late_low_risk",
                      sur$group == "3" ~ "Early_high_risk",
                      sur$group == "4" ~ "Late_high_risk")

## 生存
library(ggstatsplot)
library(survival)
library(survminer)
library(glue)
library(gridExtra)

## age_state
## OS
sfit_pfs <- survfit(Surv(OS.time, OS)~age_state, data=sur)

ggsurvplot(
  sfit_pfs,
  conf.int = FALSE,
  pval = TRUE,
  title = "age_state_OS",
  palette = "jco", 
  ggtheme = theme_classic() + 
    theme(plot.title = element_text(hjust = 0.5))
)

## CSS
sfit_pfs <- survfit(Surv(CSS.time, CSS)~age_state, data=sur)

ggsurvplot(
  sfit_pfs,
  conf.int = FALSE,
  pval = TRUE,
  title = "age_state_CSS",
  palette = "jco", 
  ggtheme = theme_classic() + 
    theme(plot.title = element_text(hjust = 0.5))
)

## BCR
sfit_pfs <- survfit(Surv(BCR.time, BCR)~age_state, data=sur)

ggsurvplot(
  sfit_pfs,
  conf.int = FALSE,
  pval = TRUE,
  title = "age_state_BCR",
  palette = "jco", 
  ggtheme = theme_classic() + 
    theme(plot.title = element_text(hjust = 0.5))
)

## CRPC
sfit_pfs <- survfit(Surv(CRPC.time, CRPC)~age_state, data=sur)

ggsurvplot(
  sfit_pfs,
  conf.int = FALSE,
  pval = TRUE,
  title = "age_state_CRPC",
  palette = "jco", 
  ggtheme = theme_classic() + 
    theme(plot.title = element_text(hjust = 0.5))
)


## state
## OS
df_clean <- sur %>%
  filter(!is.na(OS)) %>%
  mutate(
    group = factor(
      state, 
      levels = c("Early_high_risk", "Early_low_risk", "Late_high_risk", "Late_low_risk")
    )
  )

sfit_pfs <- survfit(Surv(OS.time, OS) ~ group, data = df_clean)

pw <- pairwise_survdiff(Surv(OS.time, OS) ~ group, data = df_clean, p.adjust.method = "BH")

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
  title = "state_OS",
  palette = "jco", 
  legend.labs = c("Early_high_risk", "Early_low_risk", "Late_high_risk", "Late_low_risk"),
  ggtheme = theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
)

## CSS
df_clean <- sur %>%
  filter(!is.na(CSS)) %>%
  mutate(
    group = factor(
      state, 
      levels = c("Early_high_risk", "Early_low_risk", "Late_high_risk", "Late_low_risk")
    )
  )

sfit_pfs <- survfit(Surv(CSS.time, CSS) ~ group, data = df_clean)

pw <- pairwise_survdiff(Surv(CSS.time, CSS) ~ group, data = df_clean, p.adjust.method = "BH")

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
  title = "state_CSS",
  palette = "jco", 
  legend.labs = c("Early_high_risk", "Early_low_risk", "Late_high_risk", "Late_low_risk"),
  ggtheme = theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
)

## BCR
df_clean <- sur %>%
  filter(!is.na(BCR)) %>%
  mutate(
    group = factor(
      state, 
      levels = c("Early_high_risk", "Early_low_risk", "Late_high_risk", "Late_low_risk")
    )
  )

sfit_pfs <- survfit(Surv(BCR.time, BCR) ~ group, data = df_clean)

pw <- pairwise_survdiff(Surv(BCR.time, BCR) ~ group, data = df_clean, p.adjust.method = "BH")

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
  title = "state_BCR",
  palette = "jco", 
  legend.labs = c("Early_high_risk", "Early_low_risk", "Late_high_risk", "Late_low_risk"),
  ggtheme = theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
)

## CRPC
df_clean <- sur %>%
  filter(!is.na(CRPC)) %>%
  mutate(
    group = factor(
      state, 
      levels = c("Early_high_risk", "Early_low_risk", "Late_high_risk", "Late_low_risk")
    )
  )

sfit_pfs <- survfit(Surv(CRPC.time, CRPC) ~ group, data = df_clean)

pw <- pairwise_survdiff(Surv(CRPC.time, CRPC) ~ group, data = df_clean, p.adjust.method = "BH")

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
  title = "state_CRPC",
  palette = "jco", 
  legend.labs = c("Early_high_risk", "Early_low_risk", "Late_high_risk", "Late_low_risk"),
  ggtheme = theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
)

## 单多因素
## "PT3","PNI","PSM","PSA","ISUP","age_state_num","state_num"
sur$PNI = as.numeric(as.character(sur$PNI))
sur$PSM = as.numeric(as.character(sur$PSM))
sur$PT3 = as.numeric(as.character(sur$PT3))
sur$ISUP = as.numeric(as.character(sur$ISUP))

## age_state 和state映射
## age_state:Early:0,Late:1  ,state:Early_low_risk:1,Early_high_risk:2,Late_low_risk:3,Late_high_risk:4
clin = sur
sur$age_state = ifelse(sur$age_state == "Early","0","1")
sur$age_state = as.numeric(as.character(sur$age_state))
sur$state = case_when(sur$state == "Early_low_risk" ~ "1",
                      sur$state == "Early_high_risk" ~ "2",
                      sur$state == "Late_low_risk" ~ "3",
                      sur$state == "Late_high_risk" ~ "4")
sur$state = as.numeric(as.character(sur$state))

## Total OS
##单因素
##注意分类变量
covariates <- c("PT3", "PNI", "PSM", "PSA","ISUP", "age_state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(OS.time, OS)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,10,15),  
           clip=c(0,15), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Total OS)")


##多因素
res.cox <- coxph(Surv(OS.time, OS) ~ PT3 + PNI + PSM + PSA + ISUP + age_state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,10,15),  
           clip=c(0,15),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title=" Multivariate analysis (Total OS)")

## Total CSS
##单因素
##注意分类变量
covariates <- c("PT3", "PNI", "PSM", "PSA","ISUP", "age_state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(CSS.time, CSS)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,50,160),  
           clip=c(0,160), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Total CSS)")


##多因素
res.cox <- coxph(Surv(CSS.time, CSS) ~ PT3 + PNI + PSM + PSA + ISUP + age_state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,20,50),  
           clip=c(0,50),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title=" Multivariate analysis (Total CSS)")

## Total BCR
##单因素
##注意分类变量
covariates <- c("PT3", "PNI", "PSM", "PSA","ISUP", "age_state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(BCR.time, BCR)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Total BCR)")


##多因素
res.cox <- coxph(Surv(BCR.time, BCR) ~ PT3 + PNI + PSM + PSA + ISUP + age_state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,2,5),  
           clip=c(0,5),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title=" Multivariate analysis (Total BCR)")

## Total CRPC
##单因素
##注意分类变量
covariates <- c("PT3", "PNI", "PSM", "PSA","ISUP", "age_state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(CRPC.time, CRPC)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,10,15),  
           clip=c(0,15), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Total CRPC)")


##多因素
res.cox <- coxph(Surv(CRPC.time, CRPC) ~ PT3 + PNI + PSM + PSA + ISUP + age_state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title=" Multivariate analysis (Total CRPC)")

## Total OS (state)
##单因素
##注意分类变量
covariates <- c( "PNI", "PSM", "state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(OS.time, OS)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Total OS)")


##多因素
res.cox <- coxph(Surv(OS.time, OS) ~ PNI + PSM  + state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title=" Multivariate analysis (Total OS)")

## Total CSS（state）
##单因素
##注意分类变量
covariates <- c("PNI", "PSM", "state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(CSS.time, CSS)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,20,50),  
           clip=c(0,50), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Total CSS)")


##多因素
res.cox <- coxph(Surv(CSS.time, CSS) ~  PNI + PSM  + state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,20,50),  
           clip=c(0,50),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title=" Multivariate analysis (Total CSS)")

## Total BCR（state）
##单因素
##注意分类变量
covariates <- c( "PNI", "PSM", "state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(BCR.time, BCR)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Total BCR)")


##多因素
res.cox <- coxph(Surv(BCR.time, BCR) ~ PNI + PSM + state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title=" Multivariate analysis (Total BCR)")

## Total CRPC（state）
##单因素
##注意分类变量
covariates <- c( "PNI", "PSM", "state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(CRPC.time, CRPC)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,10,15),  
           clip=c(0,15), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Total CRPC)")


##多因素
res.cox <- coxph(Surv(CRPC.time, CRPC) ~ PNI + PSM + state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,10,15),  
           clip=c(0,15),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title=" Multivariate analysis (Total CRPC)")

########################################################## 高危
sur1 = sur
sur = filter(sur,High_risk == "1")

## 高危 OS
##单因素
##注意分类变量
covariates <- c("PT3", "PNI", "PSM", "PSA","ISUP", "age_state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(OS.time, OS)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (High risk OS)")


##多因素
res.cox <- coxph(Surv(OS.time, OS) ~  PT3 + PNI + PSM + PSA + ISUP + age_state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,10,20),  
           clip=c(0,20),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (High risk OS)")

## 高危 CSS
##单因素
##注意分类变量
covariates <- c("PT3", "PNI", "PSM", "PSA","ISUP", "age_state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(CSS.time, CSS)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,20,50),  
           clip=c(0,50), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (High risk CSS)")


##多因素
res.cox <- coxph(Surv(CSS.time, CSS) ~ PT3 + PNI + PSM + PSA + ISUP + age_state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,20,50),  
           clip=c(0,50),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (High risk CSS)")

## 高危 BCR
##单因素
##注意分类变量
covariates <- c("PT3", "PNI", "PSM", "PSA","ISUP", "age_state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(BCR.time, BCR)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (High risk BCR)")


##多因素
res.cox <- coxph(Surv(BCR.time, BCR) ~ PT3 + PNI + PSM + PSA + ISUP + age_state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (High risk BCR)")

## 高危 CRPC
##单因素
##注意分类变量
covariates <- c("PT3", "PNI", "PSM", "PSA","ISUP", "age_state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(CRPC.time, CRPC)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (High risk CRPC)")


##多因素
res.cox <- coxph(Surv(CRPC.time, CRPC) ~  PT3 + PNI + PSM + PSA + ISUP + age_state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (High risk CRPC)")

######################################################################## 低危
sur = filter(sur1,High_risk == "0")

##  OS
##单因素
##注意分类变量
covariates <- c("PT3", "PNI", "PSM", "PSA","ISUP", "age_state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(OS.time, OS)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,30,60),  
           clip=c(0,60), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Low risk OS)")


##多因素
res.cox <- coxph(Surv(OS.time, OS) ~  PT3 + PNI + PSM + PSA + ISUP + age_state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,20,50),  
           clip=c(0,50),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (Low risk OS)")

##  CSS
##单因素
##注意分类变量
covariates <- c("PT3", "PNI", "PSM", "PSA","ISUP", "age_state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(CSS.time, CSS)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,20,50),  
           clip=c(0,50), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (High risk CSS)")


##多因素
res.cox <- coxph(Surv(CSS.time, CSS) ~ PT3 + PNI + PSM + PSA + ISUP + age_state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,20,50),  
           clip=c(0,50),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (High risk CSS)")

##  BCR
##单因素
##注意分类变量
covariates <- c("PT3", "PNI", "PSM", "PSA","ISUP", "age_state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(BCR.time, BCR)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,10,30),  
           clip=c(0,30), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Low risk BCR)")


##多因素
res.cox <- coxph(Surv(BCR.time, BCR) ~ PT3 + PNI + PSM + PSA + ISUP + age_state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,20,30),  
           clip=c(0,30),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (Low risk BCR)")

##  CRPC
##单因素
##注意分类变量
covariates <- c("PT3", "PNI", "PSM", "PSA","ISUP", "age_state")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(CRPC.time, CRPC)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,50,100),  
           clip=c(0,100), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Low risk CRPC)")


##多因素
res.cox <- coxph(Surv(CRPC.time, CRPC) ~  PT3 + PNI + PSM + PSA + ISUP + age_state, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,50,100),  
           clip=c(0,100),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (Low risk CRPC)")

############################################################### 晚发
colnames(sur1)[17] = "high_risk"
sur = filter(sur1,age_state == "1")

## 晚发 OS
##单因素
##注意分类变量
covariates <- c("PNI", "PSM", "high_risk")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(OS.time, OS)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,10,15),  
           clip=c(0,15), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Late onset OS)")


##多因素
res.cox <- coxph(Surv(OS.time, OS) ~   PNI + PSM  + high_risk, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,10,15),  
           clip=c(0,15),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (Late onset OS)")

## 晚发 CSS
##单因素
##注意分类变量
covariates <- c("PNI", "PSM", "high_risk")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(CSS.time, CSS)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,50,100),  
           clip=c(0,100), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Late onset CSS)")


##多因素
res.cox <- coxph(Surv(CSS.time, CSS) ~ PNI + PSM  + high_risk, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,50,100),  
           clip=c(0,100),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (Late onset CSS)")

## 晚发 BCR
##单因素
##注意分类变量
covariates <- c("PNI", "PSM", "high_risk")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(BCR.time, BCR)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,150,200),  
           clip=c(0,200), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Late onset BCR)")


##多因素
res.cox <- coxph(Surv(BCR.time, BCR) ~ PNI + PSM  + high_risk, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,150,200),  
           clip=c(0,200),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (Late onset BCR)")

## 晚发 CRPC
##单因素
##注意分类变量
covariates <- c("PNI", "PSM", "high_risk")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(CRPC.time, CRPC)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,100,150),  
           clip=c(0,150), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Late onset CRPC)")


##多因素
res.cox <- coxph(Surv(CRPC.time, CRPC) ~  PNI + PSM  + high_risk, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,100,150),  
           clip=c(0,150),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (Late onset CRPC)")

############################################################### 早发
sur = filter(sur1,age_state == "0")

## 早发 OS
##单因素
##注意分类变量
covariates <- c("PNI", "PSM", "high_risk")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(OS.time, OS)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,20,50),  
           clip=c(0,50), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Early onset OS)")


##多因素
res.cox <- coxph(Surv(OS.time, OS) ~   PNI + PSM  + high_risk, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,20,30),  
           clip=c(0,30),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (Early onset OS)")

## 早发 CSS
##单因素
##注意分类变量
covariates <- c("PNI", "PSM", "high_risk")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(CSS.time, CSS)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,200,300),  
           clip=c(0,300), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Early onset CSS)")


##多因素
res.cox <- coxph(Surv(CSS.time, CSS) ~ PNI + PSM  + high_risk, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,150,200),  
           clip=c(0,200),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (Early onset CSS)")

## 早发 BCR
##单因素
##注意分类变量
covariates <- c("PNI", "PSM", "high_risk")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(BCR.time, BCR)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Early onset BCR)")


##多因素
res.cox <- coxph(Surv(BCR.time, BCR) ~ PNI + PSM  + high_risk, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,5,10),  
           clip=c(0,10),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (Early onset BCR)")

## 早发 CRPC
##单因素
##注意分类变量
covariates <- c("PNI", "PSM", "high_risk")
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste('Surv(CRPC.time, CRPC)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = sur)})

# 提取结果
univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         # 获取第一行结果（对于连续变量）或所有行结果（对于分类变量）
                         p.value <- signif(x$waldtest["pvalue"], digits=2)
                         wald.test <- signif(x$waldtest["test"], digits=2)
                         beta <- signif(x$coefficients[1, "coef"], digits=2)
                         HR <- signif(exp(x$coefficients[1, "coef"]), digits=2)
                         HR.confint.lower <- signif(exp(x$coefficients[1, "coef"] - 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR.confint.upper <- signif(exp(x$coefficients[1, "coef"] + 1.96 * x$coefficients[1, "se(coef)"]), 2)
                         HR <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
                         res <- c(beta, HR, wald.test, p.value)
                         names(res) <- c("beta", "HR (95% CI for HR)", "wald.test", "p.value")
                         return(res)
                       })

# 转换结果为数据框
res <- do.call(rbind, univ_results)
res <- as.data.frame(res)
rownames(res) <- covariates

##准备森林图数据
m <- rownames_to_column(res,"Variables")

extract_numbers <- function(x) {
  # 移除括号并分割字符串
  nums <- strsplit(gsub("[\\(\\)]", "", x), "-|\\s+")[[1]]
  # 转换为数值
  nums <- as.numeric(nums[nums != ""])
  return(nums)
}

# 添加新列
m$HR <- NA
m$CI_lower <- NA
m$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(res)) {
  numbers <- extract_numbers(res$`HR (95% CI for HR)`[i])
  m$HR[i] <- numbers[1]
  m$CI_lower[i] <- numbers[2]
  m$CI_upper[i] <- numbers[3]
}

m <- rbind(colnames(m), m)
m[1,6:8] <- NA
m$HR       <- as.numeric(m$HR)
m$CI_lower <- as.numeric(m$CI_lower)
m$CI_upper <- as.numeric(m$CI_upper)

##森林图
library(forestplot)
forestplot(as.matrix(m[,c(1,3,5)]),
           m$HR,m$CI_lower,m$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,10,20),  
           clip=c(0,10), 
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Univariate analysis (Early onset CRPC)")


##多因素
res.cox <- coxph(Surv(CRPC.time, CRPC) ~  PNI + PSM  + high_risk, data =  sur)

# 提取结果
multi_result <- summary(res.cox)

# 创建结果列表
multi_res <- data.frame(
  beta = signif(multi_result$coefficients[, "coef"], 2),
  "HR (95% CI for HR)" = paste0(
    signif(exp(multi_result$coefficients[, "coef"]), 2), " (",
    signif(exp(multi_result$coefficients[, "coef"] - 1.96 * multi_result$coefficients[, "se(coef)"]), 2), "-",
    signif(exp(multi_result$coefficients[, "coef"] + 1.96 * multi_result$coefficients[, "se(coef)"]), 2), ")"
  ),
  wald.test = signif(multi_result$waldtest["test"], 2),
  p.value = signif(multi_result$coefficients[, "Pr(>|z|)"], 2)
)

colnames(multi_res)[2] <- "HR (95% CI for HR)"
# 设置行名
rownames(multi_res) <- names(coef(res.cox))

# 准备森林图数据
m_multi <- rownames_to_column(multi_res, "Variables")

# 提取HR和置信区间
m_multi$HR <- NA
m_multi$CI_lower <- NA
m_multi$CI_upper <- NA

# 循环提取数值
for(i in 1:nrow(multi_res)) {
  numbers <- extract_numbers(multi_res$`HR (95% CI for HR)`[i])
  m_multi$HR[i] <- numbers[1]
  m_multi$CI_lower[i] <- numbers[2]
  m_multi$CI_upper[i] <- numbers[3]
}

# 添加列名行
m_multi <- rbind(colnames(m_multi), m_multi)
m_multi[1,6:8] <- NA
m_multi$HR       <- as.numeric(m_multi$HR)
m_multi$CI_lower <- as.numeric(m_multi$CI_lower)
m_multi$CI_upper <- as.numeric(m_multi$CI_upper)

##森林图
forestplot(as.matrix(m_multi[,c(1,3,5)]),#引入矩阵1-3列信息
           m_multi$HR,m_multi$CI_lower,m_multi$CI_upper,#做森立图参数
           graph.pos=4,#图形位置，数字大在左，小在右
           boxsize=0.2,#箱子大小
           line.margin=unit(5,"mm"),
           lineheight=unit(8,"mm"),#线高
           colgap=unit(5,"mm"),#线宽
           zero=1,#竖线位置
           xticks=c(0,0.5,1,10,20),  
           clip=c(0,20),   
           col=fpColors(box='red',lines = '#7AC5CD',zero = 'grey'), 
           lwd.zero = 8,#竖线粗细 
           txt_gp = fpTxtGp(ticks = gpar(cex = 1), xlab = gpar(cex = 1.5), cex = 1.2),#文字大小，tick文本标签，xlab标注轴标签，cex整体
           title="Multivariate analysis (Early onset CRPC)")
