########### IHC

PARAMS <- list(
    input_csv      = "/mnt/f/task/Age&Risk/clin/IHC.csv",
    value_col      = "H.score",
    group_col      = "LOPC",
    target_group   = "1",               ## LOPC=1 → LOPC
    rest_label     = "Non-LOPC",        ## LOPC=0 → Non-LOPC
    test_method    = "wilcox.test",
    palette        = c(target = "#BC3C29", rest = "#0072B5"),
    ylab           = NULL               ## NULL 则自动推断
)

## ---------------------------------------------------------------------
suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(tibble)
    library(scales)
})

## 1. 读入数据 & 清理分组 -----------------------------------------------
raw <- read.csv(PARAMS$input_csv, stringsAsFactors = FALSE)
stopifnot(all(c(PARAMS$value_col, PARAMS$group_col) %in% colnames(raw)))

df <- tibble(
    expr  = as.numeric(raw[[PARAMS$value_col]]),
    group = as.character(raw[[PARAMS$group_col]])
) %>%
    dplyr::filter(!is.na(group), !is.na(expr)) %>%
    mutate(
        group = ifelse(group == PARAMS$target_group,
                       PARAMS$target_group, PARAMS$rest_label),
        group = factor(group, levels = c(PARAMS$target_group, PARAMS$rest_label))
    )

n_tar <- sum(df$group == PARAMS$target_group)
n_res <- sum(df$group == PARAMS$rest_label)

## 2. 统计检验 + 描述统计 ------------------------------------------------
test_fun <- match.fun(PARAMS$test_method)
p_val    <- test_fun(expr ~ group, data = df)$p.value

stats_df <- df %>%
    group_by(group) %>%
    summarise(
        n         = dplyr::n(),
        mean_expr = mean(expr),
        median_expr = median(expr),
        sd_expr   = sd(expr),
        pct_pos   = mean(expr > 0) * 100,
        .groups   = "drop"
    )

log2fc <- log2((stats_df$mean_expr[1] + 1e-6) /
               (stats_df$mean_expr[2] + 1e-6))

cat("========================================\n")
cat("  IHC H-score: LOPC vs Non-LOPC\n")
cat("========================================\n")
cat(sprintf("  %s (LOPC)     : n = %s, mean = %.4f, median = %.4f, SD = %.4f, %%+ = %.2f%%\n",
            PARAMS$target_group, comma(n_tar),
            stats_df$mean_expr[1], stats_df$median_expr[1],
            stats_df$sd_expr[1], stats_df$pct_pos[1]))
cat(sprintf("  %s : n = %s, mean = %.4f, median = %.4f, SD = %.4f, %%+ = %.2f%%\n",
            PARAMS$rest_label,   comma(n_res),
            stats_df$mean_expr[2], stats_df$median_expr[2],
            stats_df$sd_expr[2], stats_df$pct_pos[2]))
cat(sprintf("  log2 FC (%s/%s) = %.3f\n",
            PARAMS$target_group, PARAMS$rest_label, log2fc))
cat(sprintf("  %s p-value = %.3g\n", PARAMS$test_method, p_val))

## 3. p 值格式化 ---------------------------------------------------------
fmt_p <- function(p) {
    if (is.na(p))                       return('italic(P) ~ "= NA"')
    if (p < .Machine$double.eps)        return('italic(P) ~ "< 2.2" %*% 10^"-16"')
    if (p < 1e-4) {
        s    <- strsplit(format(p, scientific = TRUE, digits = 2), "e")[[1]]
        expn <- as.integer(s[2])
        sgn  <- if (expn < 0) "-" else ""
        return(sprintf('italic(P) ~ "=" ~ %s %%*%% 10^"%s%d"',
                       s[1], sgn, abs(expn)))
    }
    sprintf('italic(P) ~ "=" ~ "%.3g"', p)
}
p_label <- fmt_p(p_val)

## 4. 几何参数 ------------------------------------------------------------
fill_cols <- setNames(c(PARAMS$palette[["target"]], PARAMS$palette[["rest"]]),
                      c(PARAMS$target_group, PARAMS$rest_label))

ymax  <- max(df$expr, na.rm = TRUE)
ystar <- ymax * 1.20      ## 显著性横线上移
yend  <- ymax * 1.30      ## 给文本留空间

## x 轴标签：组名 / n / mean ± SD
x_labs <- setNames(
    c(sprintf("LOPC\nn = %s\nmean = %.2f ± %.2f",
              comma(n_tar), stats_df$mean_expr[1], stats_df$sd_expr[1]),
      sprintf("%s\nn = %s\nmean = %.2f ± %.2f",
              PARAMS$rest_label, comma(n_res),
              stats_df$mean_expr[2], stats_df$sd_expr[2])),
    c(PARAMS$target_group, PARAMS$rest_label)
)

## y 轴 label
ylab_final <- if (is.null(PARAMS$ylab)) {
    "IHC H-score"
} else {
    PARAMS$ylab
}

## 5. 绘图 ----------------------------------------------------------------
p <- ggplot(df, aes(x = group, y = expr, fill = group)) +
    geom_violin(width = 0.85, scale = "width", trim = TRUE,
                color = NA, alpha = 0.85) +
    geom_jitter(aes(color = group),
                width = 0.18, height = 0,
                size = 0.8, alpha = 0.6,
                show.legend = FALSE) +
    geom_boxplot(width = 0.16, outlier.shape = NA,
                 color = "black", fill = "white",
                 alpha = 0.95, linewidth = 0.4) +
    ## 显著性括号 + p
    annotate("segment",
             x = 1, xend = 2, y = ystar, yend = ystar,
             color = "black", linewidth = 0.4) +
    annotate("segment",
             x = c(1, 2), xend = c(1, 2),
             y = ystar, yend = ystar - (yend - ystar) * 0.18,
             color = "black", linewidth = 0.4) +
    annotate("text",
             x = 1.5, y = ystar + (yend - ystar) * 0.32,
             label = p_label, parse = TRUE,
             size = 4.4, family = "Helvetica", color = "black") +
    scale_fill_manual (values = fill_cols, guide = "none") +
    scale_color_manual(values = fill_cols, guide = "none") +
    scale_x_discrete(labels = x_labs,
                     expand = expansion(add = c(0.5, 0.5))) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.02))) +
    coord_cartesian(ylim = c(min(df$expr, na.rm = TRUE), yend), clip = "off") +
    labs(
        x     = NULL,
        y     = ylab_final,
        title = "IHC H-score: LOPC vs Non-LOPC"
    ) +
    theme_classic(base_size = 12, base_family = "Helvetica") +
    theme(
        plot.title        = element_text(face = "bold", size = 18, hjust = 0.5,
                                         margin = margin(b = 6)),
        axis.title.y      = element_text(size = 13, color = "black"),
        axis.text.x       = element_text(size = 11, color = "black",
                                         lineheight = 1.15),
        axis.text.y       = element_text(size = 10, color = "black"),
        axis.line         = element_line(color = "black", linewidth = 0.5),
        axis.ticks        = element_line(color = "black", linewidth = 0.5),
        axis.ticks.length = unit(2.5, "pt"),
        plot.margin       = margin(10, 18, 8, 12)
    )

print(p)
cat("  Done.\n")


########### WB
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(rstatix)
})

## 1. Read & prepare data ---------------------------------------------------
df <- read.csv("/mnt/f/task/Age&Risk/output/WB.csv", stringsAsFactors = FALSE)

feature_order <- unique(df$Feature)
df$Feature    <- factor(df$Feature, levels = feature_order)
df$sample     <- factor(df$sample, levels = c("Ctrl", "OE", "SH"))

## 2. Summary statistics ----------------------------------------------------
df_sum <- df %>%
  group_by(Feature, sample) %>%
  summarise(
    n      = n(),
    mean_v = mean(Value),
    sd_v   = sd(Value),
    .groups = "drop"
  )

## 3. Pairwise tests ---------------------------------------------------------
df_test <- df %>%
  group_by(Feature) %>%
  rstatix::t_test(
    Value ~ sample,
    ref.group      = "Ctrl",
    p.adjust.method = "none"
  ) %>%
  dplyr::filter(group2 %in% c("OE", "SH")) %>%
  ungroup()

## 4. Bracket positions ------------------------------------------------------
feat_ymax <- df_sum %>%
  group_by(Feature) %>%
  summarise(y_max = max(mean_v + sd_v, na.rm = TRUE), .groups = "drop")

dodge_w <- 0.27

df_test <- df_test %>%
  mutate(feat_num = as.numeric(factor(Feature, levels = feature_order))) %>%
  left_join(feat_ymax, by = "Feature") %>%
  mutate(
    xmin = feat_num - dodge_w,
    xmax = case_when(
      group2 == "SH" ~ feat_num + dodge_w,
      group2 == "OE" ~ feat_num,
      TRUE           ~ feat_num
    )
  ) %>%
  group_by(Feature) %>%
  mutate(
    y.position = y_max[1] * 1.08 +
      if (n() > 1) seq(0, y_max[1] * 0.12, length.out = n()) else 0
  ) %>%
  ungroup()

## 5. P-value formatting -----------------------------------------------------
df_test$p_label <- sapply(df_test$p, function(p) {
  if (is.na(p))                return("P = NA")
  if (p < 2.2e-16)             return("P < 2.2e-16")
  if (p < 0.0001)              return(sprintf("P = %.2e", p))
  if (p < 0.001)               return(sprintf("P = %.4f", p))
  if (p < 0.01)                return(sprintf("P = %.3f", p))
  sprintf("P = %.2f", p)
})

## 6. Pre-compute constants --------------------------------------------------
pal <- c(
  "Ctrl" = "#7C7C7C",
  "OE"   = "#BC3C29",
  "SH"   = "#0072B5"
)

dodge    <- position_dodge(width = 0.75)
y_range  <- max(df$Value, na.rm = TRUE) - min(df$Value, na.rm = TRUE)
y_tip    <- y_range * 0.015
y_text   <- y_range * 0.025

## 7. Plot -------------------------------------------------------------------
p <- ggplot(df_sum, aes(x = Feature, y = mean_v, fill = sample)) +
  
  geom_col(position = dodge, width = 0.65, colour = NA, alpha = 0.92) +
  
  geom_errorbar(
    aes(ymin = mean_v - sd_v, ymax = mean_v + sd_v),
    position = dodge,
    width = 0.18, linewidth = 0.55, colour = "grey30"
  ) +
  
  geom_point(
    data = df,
    aes(x = Feature, y = Value, fill = sample),
    inherit.aes = FALSE,
    shape = 21, size = 2.2, stroke = 0.5,
    colour = "grey20", alpha = 0.85,
    position = position_jitterdodge(
      jitter.width = 0.12, dodge.width = 0.75, seed = 1
    )
  ) +
  
  geom_segment(
    data    = df_test,
    mapping = aes(x = xmin, xend = xmax, y = y.position, yend = y.position),
    inherit.aes = FALSE,
    linewidth   = 0.45, colour = "black"
  ) +
  geom_segment(
    data    = df_test,
    mapping = aes(x = xmin, xend = xmin,
                  y = y.position, yend = y.position - y_tip),
    inherit.aes = FALSE,
    linewidth   = 0.45, colour = "black"
  ) +
  geom_segment(
    data    = df_test,
    mapping = aes(x = xmax, xend = xmax,
                  y = y.position, yend = y.position - y_tip),
    inherit.aes = FALSE,
    linewidth   = 0.45, colour = "black"
  ) +
  geom_text(
    data    = df_test,
    mapping = aes(x = (xmin + xmax) / 2,
                  y = y.position + y_text,
                  label = p_label),
    inherit.aes = FALSE,
    size = 3.6, family = "Helvetica", colour = "black"
  ) +
  
  scale_fill_manual(values = pal, name = NULL) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.18)),
    name   = "Relative protein expression (a.u.)"
  ) +
  scale_x_discrete(name = NULL) +
  
  coord_cartesian(clip = "off") +
  
  theme_classic(base_size = 13, base_family = "Helvetica") +
  theme(
    axis.line         = element_line(colour = "black", linewidth = 0.5),
    axis.ticks        = element_line(colour = "black", linewidth = 0.5),
    axis.ticks.length = unit(2.5, "pt"),
    axis.text.x       = element_text(
      size = 13, colour = "black", face = "bold.italic",
      margin = margin(t = 6)
    ),
    axis.text.y       = element_text(size = 10, colour = "black"),
    axis.title.y      = element_text(size = 13, colour = "black",
                                     margin = margin(r = 6)),
    legend.position   = "top",
    legend.text       = element_text(size = 12, colour = "black", face = "bold"),
    legend.key.size   = unit(5, "mm"),
    panel.grid        = element_blank(),
    panel.border      = element_blank(),
    plot.margin       = margin(12, 20, 8, 12)
  )

## 8. Save PDF (traditional device, same as RStudio Export) ------------------
dir.create("F:/task/Age&Risk/fig/06-验证", recursive = TRUE, showWarnings = FALSE)

pdf("F:/task/Age&Risk/fig/06-验证/06-WB 量化.pdf",
    width = 10, height = 7, family = "Helvetica")
print(p)
dev.off()

## 9. On-screen display ------------------------------------------------------
print(p)

############### CCK8


suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(rstatix)
})

## 1. Read & prepare data ---------------------------------------------------
df <- read.csv("/mnt/f/task/Age&Risk/output/CCK8.csv", stringsAsFactors = FALSE)
df$sample <- factor(df$sample, levels = c("Ctrl", "OE", "SH"))

## 2. Summary statistics ----------------------------------------------------
df_sum <- df %>%
  group_by(sample) %>%
  summarise(
    n      = n(),
    mean_v = mean(Value),
    sd_v   = sd(Value),
    .groups = "drop"
  )

## 3. Pairwise tests: SH vs Ctrl  and  OE vs Ctrl  only ---------------------
df_test <- df %>%
  rstatix::t_test(
    Value ~ sample,
    ref.group      = "Ctrl",
    p.adjust.method = "none"
  ) %>%
  dplyr::filter(group2 %in% c("OE", "SH")) %>%
  ungroup()

## 4. Bracket positions ------------------------------------------------------
dodge_w <- 0.27

feat_ymax <- df_sum %>%
  summarise(y_max = max(mean_v + sd_v, na.rm = TRUE), .groups = "drop") %>%
  pull(y_max)

df_test <- df_test %>%
  mutate(
    xmin = case_when(
      group2 == "OE" ~ 1 - dodge_w,
      group2 == "SH" ~ 1 - dodge_w
    ),
    xmax = case_when(
      group2 == "OE" ~ 2,
      group2 == "SH" ~ 3
    ),
    y.position = feat_ymax * 1.08 +
      if (n() > 1) seq(0, feat_ymax * 0.12, length.out = n()) else 0
  )

## 5. P-value formatting -----------------------------------------------------
df_test$p_label <- sapply(df_test$p, function(p) {
  if (is.na(p))                return("P = NA")
  if (p < 2.2e-16)             return("P < 2.2e-16")
  if (p < 0.0001)              return(sprintf("P = %.2e", p))
  if (p < 0.001)               return(sprintf("P = %.4f", p))
  if (p < 0.01)                return(sprintf("P = %.3f", p))
  sprintf("P = %.2f", p)
})

## 6. Pre-compute constants --------------------------------------------------
pal <- c(
  "Ctrl" = "#7C7C7C",
  "OE"   = "#BC3C29",
  "SH"   = "#0072B5"
)

dodge    <- position_dodge(width = 0.75)
y_range  <- max(df$Value, na.rm = TRUE) - min(df$Value, na.rm = TRUE)
y_tip    <- y_range * 0.015
y_text   <- y_range * 0.025

## 7. Plot -------------------------------------------------------------------
p <- ggplot(df_sum, aes(x = sample, y = mean_v, fill = sample)) +
  
  geom_col(position = dodge, width = 0.65, colour = NA, alpha = 0.92) +
  
  geom_errorbar(
    aes(ymin = mean_v - sd_v, ymax = mean_v + sd_v),
    position = dodge,
    width = 0.18, linewidth = 0.55, colour = "grey30"
  ) +
  
  geom_point(
    data = df,
    aes(x = sample, y = Value, fill = sample),
    inherit.aes = FALSE,
    shape = 21, size = 2.2, stroke = 0.5,
    colour = "grey20", alpha = 0.85,
    position = position_jitterdodge(
      jitter.width = 0.12, dodge.width = 0.75, seed = 1
    )
  ) +
  
  geom_segment(
    data    = df_test,
    mapping = aes(x = xmin, xend = xmax, y = y.position, yend = y.position),
    inherit.aes = FALSE,
    linewidth   = 0.45, colour = "black"
  ) +
  geom_segment(
    data    = df_test,
    mapping = aes(x = xmin, xend = xmin,
                  y = y.position, yend = y.position - y_tip),
    inherit.aes = FALSE,
    linewidth   = 0.45, colour = "black"
  ) +
  geom_segment(
    data    = df_test,
    mapping = aes(x = xmax, xend = xmax,
                  y = y.position, yend = y.position - y_tip),
    inherit.aes = FALSE,
    linewidth   = 0.45, colour = "black"
  ) +
  geom_text(
    data    = df_test,
    mapping = aes(x = (xmin + xmax) / 2,
                  y = y.position + y_text,
                  label = p_label),
    inherit.aes = FALSE,
    size = 3.6, family = "Helvetica", colour = "black"
  ) +
  
  scale_fill_manual(values = pal, name = NULL) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.18)),
    name   = "Relative cell viability"
  ) +
  scale_x_discrete(name = NULL) +
  
  coord_cartesian(clip = "off") +
  
  theme_classic(base_size = 13, base_family = "Helvetica") +
  theme(
    axis.line         = element_line(colour = "black", linewidth = 0.5),
    axis.ticks        = element_line(colour = "black", linewidth = 0.5),
    axis.ticks.length = unit(2.5, "pt"),
    axis.text.x       = element_text(
      size = 13, colour = "black", face = "bold",
      margin = margin(t = 6)
    ),
    axis.text.y       = element_text(size = 10, colour = "black"),
    axis.title.y      = element_text(size = 13, colour = "black",
                                     margin = margin(r = 6)),
    legend.position   = "none",
    panel.grid        = element_blank(),
    panel.border      = element_blank(),
    plot.margin       = margin(12, 20, 8, 12)
  )

## 8. Save PDF -----------------------------------------------------------------
dir.create("F:/task/Age&Risk/fig/08-验证", recursive = TRUE, showWarnings = FALSE)

pdf("F:/task/Age&Risk/fig/08-验证/08-CCK8.pdf",
    width = 5, height = 7, family = "Helvetica")
print(p)
dev.off()

## 9. On-screen display ------------------------------------------------------
print(p)
