library(Seurat)
library(ggplot2)
library(dplyr)
library(scutilsR)
library(tidyverse)
library(celda)
library(sceasy)
library(enrichR)
library(Nebulosa)
library(glue)
library(qs)

counts_v4 <- qread("output/all_sample_counts.qs")
meta_v4 <- qread("output/all_sample_metadata.qs")
seu <- CreateSeuratObject(counts = counts_v4, meta.data = meta_v4)

## 选择既有年龄并且是正常前列腺癌不包括NEPC和CRPC的样本 :GSE181294,GSE193337
seu = subset(seu,subset = age != "NA")
seu = subset(seu,subset = type == "Naive_PC")

##早发以及高危的定义：早发(<66)，高危：PSA>20/PT>PT3/Gleason>=4+4
seu@meta.data$PSA = as.numeric(seu@meta.data$PSA)
seu@meta.data$risk_state = ifelse(seu@meta.data$PSA>=20 | seu@meta.data$stage %in% c("pT3a","pT3b") | seu@meta.data$Gleason %in% c("4+4","4+5","5+3","5+5","3+5"),"High_risk","Low_risk")
seu@meta.data$age_state = ifelse(seu@meta.data$age<=66,"Early","Late")
seu@meta.data$state = case_when((seu$age_state=="Early"& seu$risk_state=="High_risk")~"Early_high_risk",
                                (seu$age_state=="Early"& seu$risk_state=="Low_risk")~"Early_low_risk",
                                (seu$age_state=="Late"& seu$risk_state=="High_risk")~"Late_high_risk",
                                (seu$age_state=="Late"& seu$risk_state=="Low_risk")~"Late_low_risk")
base = select(seu@meta.data,c("sample.ID","GSE.ID","stage","age","PSA","Gleason","age_state","risk_state","state"))
base = distinct(base,sample.ID,.keep_all = T)
table(base$state) ## Early_high_risk  8 ；Early_low_risk  6；Late_high_risk 6；Late_low_risk 2
write.csv(base,file = "output/base_line.csv")

seu = NormalizeData(seu)
seu = FindVariableFeatures(seu, nfeatures = 2000)
seu = ScaleData(seu)
seu = RunPCA(seu)
seu = RunUMAP(seu, reduction = "pca", dims = 1:30)
library(harmony)
seu = RunHarmony(seu, group.by.vars = c("orig.ident"), reduction.use = "pca", dims.use = 1:50)
seu = RunUMAP(seu, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")

NA_color <- "grey"
DimPlot(seu, reduction = "umap.harmony", group.by = "celltype_article_H1",raster = F) + ggsci::scale_color_d3("category20")
DimPlot(seu, reduction = "umap.harmony", group.by = "final_state_GSE",raster = F) + ggsci::scale_color_d3("category20")

init.k = 15
init.res = 1
seu = FindNeighbors(seu, reduction = "harmony", dims = 1:30, k.param = init.k)
seu = FindClusters(seu, graph.name = "RNA_snn", resolution = init.res)
DimPlot(seu, reduction = "umap.harmony", group.by = "RNA_snn_res.1", label = T,raster = F) + ggsci::scale_color_igv("default")

## 每个群质控分布
metadata=seu@meta.data
iter_clusters.r1 = unique(metadata$RNA_snn_res.1)
qc_ratio = data.frame(cluster = character(), ratio = numeric())

for(i in iter_clusters.r1){
  print(i)
  tmp = filter(metadata, RNA_snn_res.1 == i)
  tmp_table = as.data.frame(table(tmp$final_state_GSE))
  
  # 确保所有类别都存在，不存在的填充0
  categories = c("Low", "Doubt", "High")
  for(cat in categories){
    if(!(cat %in% tmp_table$Var1)){
      tmp_table = rbind(tmp_table, data.frame(Var1 = cat, Freq = 0))
    }
  }
  
  # 获取各类别频率
  low_freq = tmp_table$Freq[tmp_table$Var1 == "Low"]
  high_freq = tmp_table$Freq[tmp_table$Var1 == "High"]
  doubt_freq = tmp_table$Freq[tmp_table$Var1 == "Doubt"]
  
  # 根据你的逻辑计算ratio
  if(low_freq == 0){
    ratio = 1
  } else if(high_freq + doubt_freq == 0){
    ratio = 0
  } else {
    total_freq = low_freq + high_freq + doubt_freq
    ratio = high_freq / total_freq
  }
  
  qc_ratio = rbind(qc_ratio, data.frame(cluster = i, ratio = ratio))
}

qc_ratio_sorted <- qc_ratio %>% 
  arrange(ratio)
ggplot(qc_ratio_sorted, aes(x = factor(cluster, levels = cluster), y = ratio, fill = ratio)) +
  geom_bar(stat = "identity") +
  scale_fill_gradient2(
    low = "blue",      
    mid = "white",     
    high = "red",      
    midpoint = 0.5     
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),  
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5,size = 18)  
  ) +
  labs(title = "High Quality Ratio",
       x = "Cluster",
       y = "Ratio")

## 第一次过滤 umap图不合理的分布+高质量细胞占比<50%
## 24 22 21 25 19 18 23 26
DimPlot(seu, cells.highlight = rownames(seu@meta.data[seu@meta.data$RNA_snn_res.1 =="26",]),reduction = "umap.harmony",raster = F)

FindDEGs = function(seu, nn.idents, assay=NULL) {
  if (is.null(assay)) {
    assay = DefaultAssay(seu)
  }
  cells.use = CellsByIdentities(seu, idents = nn.idents)
  cells.1 = cells.use[[nn.idents[1]]]
  cells.2 = cells.use[[nn.idents[2]]]
  if(length(cells.1) < 3 || length(cells.2) < 3) {
    return(NULL)
  }
  subsample.cells = function(cells, size=1000) {
    if (length(cells) > size) {
      cells = sample(cells, size = size)
    }
    return(cells)
  }
  cells.1 = subsample.cells(cells.1)
  cells.2 = subsample.cells(cells.2)
  markers = FindMarkers(seu[[assay]], cells.1 = cells.1, cells.2 = cells.2, test.use = "wilcox")
  if (nrow(markers) == 0) {
    return(NULL)
  }
  markers = markers %>% 
    mutate(pct.fg = abs(pct.1 - pct.2) / ifelse(pct.1 > pct.2, pct.1, pct.2)) %>% 
    filter(abs(avg_log2FC) > 1, p_val_adj < 1e-5, pct.fg > 0.5, pct.1 > 0.3 | pct.2 > 0.3)
  return(markers)
}

seu$major.celltype = "0"
seu$major.celltype[seu$RNA_snn_res.1 %in% 18] = "1"
Idents(seu) = "major.celltype"
degs = FindDEGs(seu, nn.idents = c("1", "0"))
degs = degs %>% 
  arrange(desc(avg_log2FC))
top_genes <- head(rownames(degs), 20)
marker=paste(dput(top_genes), collapse = ",")

##prompt:
glue("我现在正在做前列腺癌以及正常前列腺微环境的单细胞细胞注释，我将给你提供一个群的差异基因，目前我还没有做质控，帮我判断他是否属于低质量细胞，输出结果包括 
有无明显细胞类型标志物：（只需要有或者没有，在这里进行判断不要出现中等这类模棱两可的，另外细胞标志物是要经典的，例如CD3对于T细胞这种，如果标志物不够典型可以认为是低质量细胞，虽然做了质控但不一定质控完全）；注释依据：使用的marker是什么；推测的细胞类型(这里需要一定颗粒度的区分，【例如B cell， Basal cell ，CD4 T cell，CD8 T cell，Ciliated cell，Club cell，Dendritic cell，Endothelial cell，Fibroblast，Hillock cell，Luminal cell，Macrophage，Mast cell，Monocyte，Natural killer cell，Neuroendocrine cell，Neurons，Smooth muscle cell，Pericyte】
该群的marker列表: {marker}")

##第一次结合qc指标和umap定位过滤
low_qc = c(24, 22, 21, 25, 19, 18, 23, 26)
high_qc = setdiff(unique(seu@meta.data$RNA_snn_res.1),low_qc)

seu_filter = subset(seu,RNA_snn_res.1 %in% high_qc)
seu_filter <- NormalizeData(seu_filter)
seu_filter <- FindVariableFeatures(seu_filter, nfeatures = 2000)
seu_filter <- ScaleData(seu_filter)
seu_filter <- RunPCA(seu_filter)
seu_filter <- RunHarmony(seu_filter, group.by.vars = c("orig.ident"), reduction.use = "pca", dims.use = 1:50)
seu_filter = FindNeighbors(seu_filter, reduction = "harmony", dims = 1:30, k.param = init.k)
seu_filter = FindClusters(seu_filter, graph.name = "RNA_snn", resolution = 0.8)
seu_filter = RunUMAP(seu_filter, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")

DimPlot(seu_filter, reduction = "umap.harmony", group.by = "final_state_GSE",raster = F) 
DimPlot(seu_filter, reduction = "umap.harmony", group.by = "celltype_article_H2",raster = F, label = T) 
DimPlot(seu_filter, reduction = "umap.harmony", group.by = "RNA_snn_res.0.8",raster = F, label = T) 

seu_filter$major.celltype = "0"
seu_filter$major.celltype[seu_filter$RNA_snn_res.0.8 %in% 16] = "1"
Idents(seu_filter) = "major.celltype"
degs = FindDEGs(seu_filter, nn.idents = c("1", "0"))
degs = degs %>% 
  arrange(desc(avg_log2FC))
top_genes <- head(rownames(degs), 30)
marker=paste(dput(top_genes), collapse = ",")

##prompt:
library(glue)
glue("我现在正在做前列腺癌以及正常前列腺微环境的单细胞细胞注释，目前已经做完了初步的质控，过滤了很明显的低质量细胞，我将给你提供一个群的差异基因，帮我判断他是属于什么细胞类型并聚焦在什么功能状态上，输出结果包括 
有无明显细胞类型标志物：（只需要有或者没有，在这里进行判断不要出现中等这类模棱两可的，另外细胞标志物是要经典的，例如CD3对于T细胞这种，如果标志物不够典型可以认为是低质量细胞，虽然做了质控但不一定质控完全）；注释依据：使用的marker是什么；推测的细胞类型(这里需要一定颗粒度的区分，【例如B cell， Basal cell ，CD4 T cell，CD8 T cell，Ciliated cell，Club cell，Dendritic cell，Endothelial cell，Fibroblast，Hillock cell，Luminal cell，Macrophage，Mast cell，Monocyte，Natural killer cell，Neuroendocrine cell，Neurons，Smooth muscle cell，Pericyte】以及功能状态【用1-2个词进行概括，比如：炎症、免疫抑制、氧化应激】)
该群的marker列表: {marker}")

FeaturePlot(seu_filter, features = c("CD14", "FCGR3A", "LYZ","FCN1","S100A8"),reduction = "umap.harmony",raster = F, order = TRUE,ncol=2)

## 二次结合marker过滤
low_qc = c("20", "19","16")
high_qc = setdiff(unique(seu_filter@meta.data$RNA_snn_res.0.8),low_qc)

seu_filter = subset(seu_filter,RNA_snn_res.0.8 %in% high_qc)
DimPlot(seu_filter, reduction = "umap.harmony", group.by = "RNA_snn_res.0.8",raster = F, label = T) 

## 细分下5
Idents(seu_filter) <- "RNA_snn_res.0.8"
seu_filter <- FindSubCluster(
  seu_filter,
  cluster="5",
  graph.name = "RNA_snn",
  subcluster.name = "RNA_snn_res.0.8_C5",
  resolution = 0.4
)
DimPlot(seu_filter,label = T,group.by = "RNA_snn_res.0.8_C5",raster = F,reduction = "umap.harmony")

metadata = seu_filter@meta.data
metadata$RNA_snn_res.0.8_C5 = gsub("17","2",metadata$RNA_snn_res.0.8_C5)
metadata$RNA_snn_res.0.8_C5 = gsub("12","0",metadata$RNA_snn_res.0.8_C5)
metadata$RNA_snn_res.0.8_C5 = gsub("13","0",metadata$RNA_snn_res.0.8_C5)
metadata$RNA_snn_res.0.8_C5 = gsub("18","8",metadata$RNA_snn_res.0.8_C5)
metadata$RNA_snn_res.0.8_C5 = gsub("5_0","5",metadata$RNA_snn_res.0.8_C5)
metadata$RNA_snn_res.0.8_C5 = gsub("5_1","5",metadata$RNA_snn_res.0.8_C5)
metadata$RNA_snn_res.0.8_C5 = gsub("5_2","12",metadata$RNA_snn_res.0.8_C5)
metadata$RNA_snn_res.0.8_C5 = gsub("5_3","5",metadata$RNA_snn_res.0.8_C5)
metadata$RNA_snn_res.0.8_C5 = gsub("15","13",metadata$RNA_snn_res.0.8_C5)
seu_filter@meta.data = metadata

DimPlot(seu_filter,label = T,group.by = "RNA_snn_res.0.8_C5",reduction = "umap.harmony",raster = F) + ggsci::scale_color_d3("category20") 

Idents(seu_filter) <- "RNA_snn_res.0.8_C5"
seu_filter <- RenameIdents(seu_filter,
                           "0" = "CD4 T cell",
                           "1" = "CD8 T cell",
                           "2" = "Endothelial cell",
                           "3" = "Macrophage",
                           "4" = "Luminal cell",
                           "5" = "Basal cell",
                           "6" = "Smooth muscle cell",
                           "7" = "Club cell",
                           "8" = "B cell",
                           "9" = "Mast cell",
                           "10" = "Monocyte",  
                           "11" = "Natural killer cell",
                           "12" = "Hillock cell",
                           "13" = "Fibroblast",
                           "14" = "Dendritic cell"
)
seu_filter@meta.data$celltype_L1 = Idents(seu_filter)

Idents(seu_filter) <- "RNA_snn_res.0.8_C5"
markers = c("CD3E","IL7R","ICOS","GNLY", "NKG7","CD8A","MS4A1", "CD79A","MS4A2","MZB1", "TNFRSF17", "TPSB2","CSF1R","C1QA","CD1C", "CD1E","FCN1","S100A8","DCN", "LUM","ACTA2", "TAGLN","CDH5", "VWF","KLK3", "FOLH1","AR","KRT18","PSCA","KRT5", "KRT14", "TP63","KRT13", "LY6D","SCGB3A1","CP","NCAM2","S100B","CADM2" )
scCustomize::Clustered_DotPlot(seu_filter, features = markers) + ggsci::scale_color_igv("default")

Idents(seu_filter) <- "celltype_L1"
DimPlot(seu_filter, 
        label = TRUE,
        reduction = "umap.harmony",raster = F
)   + ggsci::scale_color_d3("category20") 


## 样本分布
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(ggsci)
  library(tidyverse)
})

normalize_sample <- function(x) {
  x <- as.character(x)
  x <- gsub("^S", "", x)
  x <- gsub("\\s+.*$", "", x)
  x
}

md <- seu_filter@meta.data

state_df <- md %>%
  transmute(
    Sample = normalize_sample(sample.ID),
    age_state  = age_state,
    risk_state = risk_state
  ) %>%
  distinct(Sample, .keep_all = TRUE)

state_df <- state_df %>%
  mutate(
    age_bin  = ifelse(age_state  == "Early",      1, 0),
    risk_bin = ifelse(risk_state == "High_risk",   1, 0),
    grp = paste0(age_bin, risk_bin)
  ) %>%
  arrange(desc(grp), as.numeric(Sample))

sample_order <- state_df$Sample

pal <- pal_lancet("lanonc")(5)
age_early_col  <- pal[1]
age_late_col   <- pal[2]
risk_high_col  <- pal[3]
risk_low_col   <- pal[4]

make_row_mat <- function(vals, sample_names) {
  m <- matrix(as.integer(vals), nrow = 1)
  colnames(m) <- sample_names
  m
}

mat_age  <- make_row_mat(state_df$age_bin,  sample_order)
mat_risk <- make_row_mat(state_df$risk_bin, sample_order)

rownames(mat_age)  <- "Age"
rownames(mat_risk) <- "Risk"

make_ht <- function(mat, col0, col1,
                    show_column_names = FALSE, bottom_annotation = NULL) {
  col_fun <- colorRamp2(c(0, 1), c(col0, col1))
  
  Heatmap(
    mat,
    col                  = col_fun,
    name                 = rownames(mat),
    cluster_rows         = FALSE,
    cluster_columns      = FALSE,
    show_row_dend        = FALSE,
    show_column_dend     = FALSE,
    row_names_side       = "left",
    row_names_gp         = gpar(fontsize = 11, fontface = "bold"),
    column_names_gp      = gpar(fontsize = 10),
    column_names_rot     = 45,
    show_column_names    = show_column_names,
    rect_gp              = gpar(col = "white", lwd = 2.5),
    show_heatmap_legend  = FALSE,
    bottom_annotation    = bottom_annotation,
    width                = unit(ncol(mat) * 8, "mm"),
    height               = unit(8, "mm")
  )
}

cell_n <- md %>%
  mutate(s = normalize_sample(sample.ID)) %>%
  dplyr::count(s, name = "n") %>%
  tibble::deframe()

cell_n <- cell_n[sample_order]

ha_bottom <- HeatmapAnnotation(
  spacer = anno_empty(
    border = FALSE,
    height = unit(4, "mm")
  ),
  `Cell count` = anno_barplot(
    cell_n,
    gp = gpar(fill = "#7F8C8D", col = NA),
    height = unit(1.2, "cm"),
    border = FALSE,
    axis_param = list(gp = gpar(fontsize = 7))
  ),
  show_annotation_name = c(FALSE, TRUE),
  annotation_name_gp = gpar(fontsize = 9, fontface = "bold"),
  annotation_name_side = "left",
  gap = unit(0, "mm")
)

ht_age  <- make_ht(mat_age,  age_late_col, age_early_col,
                   show_column_names = FALSE)
ht_risk <- make_ht(mat_risk, risk_low_col, risk_high_col,
                   show_column_names = TRUE, bottom_annotation = ha_bottom)

lgd_age <- Legend(
  title      = "Age",
  title_gp   = gpar(fontsize = 10, fontface = "bold"),
  labels     = c("Early", "Late"),
  legend_gp  = gpar(fill = c(age_early_col, age_late_col), col = "grey70"),
  labels_gp  = gpar(fontsize = 9),
  grid_height = unit(4.5, "mm"),
  grid_width  = unit(4.5, "mm")
)

lgd_risk <- Legend(
  title      = "Risk",
  title_gp   = gpar(fontsize = 10, fontface = "bold"),
  labels     = c("High risk", "Low risk"),
  legend_gp  = gpar(fill = c(risk_high_col, risk_low_col), col = "grey70"),
  labels_gp  = gpar(fontsize = 9),
  grid_height = unit(4.5, "mm"),
  grid_width  = unit(4.5, "mm")
)

options(repr.plot.width = 10, repr.plot.height = 4)

ht_list <- ht_age %v% ht_risk

draw(
  ht_list,
  annotation_legend_list = list(lgd_age, lgd_risk),
  annotation_legend_side = "right",
  padding = unit(c(10, 5, 5, 5), "mm")
)

grid.text(
  "Sample source",
  x = unit(0.5, "npc"),
  y = unit(0.9, "npc"),
  just = "center",
  gp = gpar(fontsize = 13, fontface = "bold")
)

## 比例
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggalluvial)
})

md <- seu_filter@meta.data

pick_col <- function(...) {
  candidates <- c(...)
  hit <- candidates[candidates %in% colnames(md)]
  if (length(hit) == 0) return(NA_character_)
  hit[[1]]
}

sample_col     <- pick_col("sample.ID")
annotation_col <- pick_col("celltype_L1")

miss <- c(
  if (is.na(sample_col)) "sample",
  if (is.na(annotation_col)) "annotation"
)
if (length(miss) > 0) {
  stop(paste("Missing metadata columns:", paste(miss, collapse = ", ")))
}

stopifnot(
  "age_state column missing"  = "age_state"  %in% colnames(md),
  "risk_state column missing" = "risk_state" %in% colnames(md)
)

normalize_sample <- function(x) {
  x <- as.character(x)
  x <- gsub("^S", "", x)
  x <- gsub("\\s+.*$", "", x)
  x
}

# ---------------------------
# Plot 1: Cell type composition across samples
# ---------------------------

show_all_samples <- TRUE
ref_sample_order <- c("2438470", "2501433", "2502932", "6745736", "2444424", "6707545")

df_sample <- md %>%
  dplyr::transmute(
    x = normalize_sample(.data[[sample_col]]),
    annotation = as.character(.data[[annotation_col]])
  ) %>%
  dplyr::filter(!is.na(x), !is.na(annotation), annotation != "") %>%
  dplyr::count(x, annotation, name = "n") %>%
  dplyr::group_by(x) %>%
  dplyr::mutate(prop = n / sum(n)) %>%
  dplyr::ungroup()

if (show_all_samples) {
  suppressWarnings(x_num <- as.numeric(unique(df_sample$x)))
  if (!any(is.na(x_num))) {
    x_levels <- as.character(sort(unique(x_num)))
  } else {
    x_levels <- unique(df_sample$x)
  }
} else if (all(ref_sample_order %in% unique(df_sample$x))) {
  x_levels <- ref_sample_order
} else {
  suppressWarnings(x_num <- as.numeric(unique(df_sample$x)))
  if (!any(is.na(x_num))) {
    x_levels <- as.character(sort(unique(x_num)))
  } else {
    x_levels <- unique(df_sample$x)
  }
}

df_sample <- df_sample %>%
  dplyr::filter(x %in% x_levels)

ann_levels <- df_sample %>%
  dplyr::group_by(annotation) %>%
  dplyr::summarise(avg_prop = mean(prop), .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(avg_prop)) %>%
  dplyr::pull(annotation)

df_sample <- df_sample %>%
  dplyr::mutate(
    x = factor(x, levels = x_levels),
    annotation = factor(annotation, levels = ann_levels)
  ) %>%
  tidyr::complete(
    x = factor(x_levels, levels = x_levels),
    annotation = factor(ann_levels, levels = ann_levels),
    fill = list(n = 0, prop = 0)
  ) %>%
  dplyr::arrange(x, annotation) %>%
  dplyr::mutate(alluvium_id = as.integer(annotation))

if (!ggalluvial::is_lodes_form(
  df_sample,
  key = "x",
  value = "annotation",
  id = "alluvium_id",
  weight = "prop",
  silent = TRUE
)) {
  stop("df_sample is not in recognized lodes form for ggalluvial.")
}

p_sample <- ggplot2::ggplot(
  df_sample,
  ggplot2::aes(
    x = x,
    y = prop,
    stratum = annotation,
    alluvium = alluvium_id,
    fill = annotation
  )
) +
  ggalluvial::geom_flow(
    width = 0.60,
    alpha = 0.55,
    color = "grey90",
    curve_type = "cubic"
  ) +
  ggalluvial::geom_stratum(
    width = 0.60,
    color = "white",
    linewidth = 0.2,
    alpha = 0.95
  ) +
  ggsci::scale_fill_d3("category20", na.value = "grey80") +
  ggplot2::scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  ggplot2::labs(
    x = NULL,
    y = "Percentage of cells",
    fill = "celltype",
    title = "Cell type composition across samples"
  ) +
  ggplot2::theme_classic(base_size = 14) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
    plot.title = ggplot2::element_text(hjust = 0.5),
    plot.margin = ggplot2::margin(8, 20, 8, 8)
  )

print(p_sample)

# ---------------------------
# Plot 2: Annotation composition across states (4 groups)
# ---------------------------

state_levels <- c("Early", "Late", "High_risk", "Low_risk")

df_state_plot <- dplyr::bind_rows(
  md %>%
    dplyr::transmute(
      annotation = as.character(.data[[annotation_col]]),
      state = "Early",
      keep = age_state == "Early"
    ),
  md %>%
    dplyr::transmute(
      annotation = as.character(.data[[annotation_col]]),
      state = "Late",
      keep = age_state == "Late"
    ),
  md %>%
    dplyr::transmute(
      annotation = as.character(.data[[annotation_col]]),
      state = "High_risk",
      keep = risk_state == "High_risk"
    ),
  md %>%
    dplyr::transmute(
      annotation = as.character(.data[[annotation_col]]),
      state = "Low_risk",
      keep = risk_state == "Low_risk"
    )
) %>%
  dplyr::filter(!is.na(annotation), annotation != "", keep) %>%
  dplyr::select(-keep) %>%
  dplyr::count(state, annotation, name = "n") %>%
  dplyr::group_by(state) %>%
  dplyr::mutate(prop = n / sum(n)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    state      = factor(state,      levels = state_levels),
    annotation = factor(annotation, levels = ann_levels)
  ) %>%
  tidyr::complete(
    state      = factor(state_levels, levels = state_levels),
    annotation = factor(ann_levels,  levels = ann_levels),
    fill = list(n = 0, prop = 0)
  ) %>%
  dplyr::arrange(state, annotation) %>%
  dplyr::mutate(
    alluvium_id = as.integer(annotation),
    state_x = dplyr::case_when(
      state == "Early"     ~ 1.00,
      state == "Late"      ~ 1.34,
      state == "High_risk" ~ 1.68,
      state == "Low_risk"  ~ 2.02,
      TRUE ~ NA_real_
    )
  )

if (nrow(df_state_plot) == 0) {
  stop("No cells found for the selected states.")
}

p_state <- ggplot2::ggplot(
  df_state_plot,
  ggplot2::aes(
    x = state_x,
    y = prop,
    stratum = annotation,
    alluvium = alluvium_id,
    fill = annotation
  )
) +
  ggalluvial::geom_flow(
    width = 0.09,
    alpha = 0.55,
    color = "grey90",
    curve_type = "cubic"
  ) +
  ggalluvial::geom_stratum(
    width = 0.09,
    color = "white",
    linewidth = 0.2,
    alpha = 0.95
  ) +
  ggsci::scale_fill_d3("category20", na.value = "grey80") +
  ggplot2::scale_x_continuous(
    breaks = c(1.00, 1.34, 1.68, 2.02),
    labels = state_levels,
    limits = c(0.76, 2.26),
    expand = c(0, 0)
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  ggplot2::labs(
    x = NULL,
    y = "Percentage of cells",
    fill = "celltype",
    title = "Cell type composition across states"
  ) +
  ggplot2::theme_classic(base_size = 14) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text( ),
    plot.title = ggplot2::element_text(hjust = 0.5),
    
    legend.position = "right",
    legend.justification = c(0, 1),
    legend.title = ggplot2::element_text(size = 14),
    legend.text = ggplot2::element_text(size = 11),
    legend.key.size = grid::unit(0.55, "cm"),
    legend.box.margin = ggplot2::margin(0, 0, 0, -8),
    
    plot.margin = ggplot2::margin(8, 10, 8, 8)
  )

print(p_state)

## 区分早发晚发
DimPlot(seu_filter, reduction = "umap.harmony", group.by = "age_state",raster = F) + ggsci::scale_color_d3("category20")
DimPlot(seu_filter, reduction = "umap.harmony", group.by = "risk_state",raster = F) + ggsci::scale_color_d3("category20") 
DimPlot(seu_filter, reduction = "umap.harmony", group.by = "state",raster = F) + ggsci::scale_color_d3("category20") 

ggplot(as.data.frame(table(metadata$age_state))) +
  geom_col(aes(Var1, Freq, fill = Var1), width = .6) +
  labs(
    x = "Age state", 
    y = "Number of cells", 
    title = "Age state", 
    fill = "Group"  
  ) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5)) + 
  ggsci::scale_fill_d3("category20")

ggplot(as.data.frame(table(metadata$risk_state))) +
  geom_col(aes(Var1, Freq, fill = Var1), width = .6) +
  labs(
    x = "Risk state", 
    y = "Number of cells", 
    title = "Risk state", 
    fill = "Group"  
  ) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5)) + 
  ggsci::scale_fill_d3("category20")

ggplot(as.data.frame(table(metadata$state))) +
  geom_col(aes(Var1, Freq, fill = Var1), width = .6) +
  labs(
    x = "Total state", 
    y = "Number of cells", 
    title = "Total state", 
    fill = "Group"  
  ) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5)) + 
  ggsci::scale_fill_d3("category20")

## TME的miloR
library(miloR)
library(SingleCellExperiment)
library(scater)
library(scran)
library(dplyr)
library(patchwork)

## 构建SCE对象，要用去批次后的矩阵
## 高危早发 vs 高危晚发
tmp = subset(seu_filter, subset = state %in% c("Early_high_risk","Late_high_risk"))
meta.data <- tmp@meta.data[, c("orig.ident", "state","celltype_L1")]
colnames(meta.data) = c("sample", "group","celltype")
meta.data$sample = paste0(meta.data$sample,".",meta.data$group)
harmony.embeddings <- Embeddings(tmp, reduction = "harmony")
umap.embeddings <- Embeddings(tmp, reduction = "umap.harmony")
sce <- SingleCellExperiment(assays=list(counts=tmp[["RNA"]]@counts),
                            reducedDims=SimpleList(Harmony=harmony.embeddings, 
                                                   UMAP=umap.embeddings))

### 开始miloR
#### 1.创建miloR 对象
### 用去批次后的reduction构建SCE对象
milo <- Milo(sce)
colData(milo) <- DataFrame(meta.data)

#### 2.Construct KNN graph
reducedDimNames(milo)
milo <- buildGraph(milo, k = 30, d = 30, reduced.dim = "Harmony")

#### 3.Defining representative neighbourhoods on the KNN graph
milo <- makeNhoods(milo, prop = 0.1, k = 30, d=30, refined = TRUE, reduced_dims = "Harmony")

#### 4.Counting cells in neighbourhoods
milo <- countCells(milo, meta.data = as.data.frame(colData(milo)), sample="sample")

#### 5.Defining experimental design
milo_design <- as.data.frame(colData(milo))
milo_design <- distinct(milo_design[,-3])
milo_design$group = factor(milo_design$group,levels = c("Late_high_risk","Early_high_risk")) ##对照组在前面
rownames(milo_design) <- milo_design$sample
milo_design

#### 6.Computing neighbourhood connectivity
#### 需要时间
##报错了
# trace("calcNhoodDistance",
#       quote({
#         if (inherits(milo, "dgTMatrix")) {
#           milo <- as(milo, "CsparseMatrix")
#         }
#       }),
#       where = asNamespace("miloR"),  at = 2)
milo <- calcNhoodDistance(milo, d=30, reduced.dim = "Harmony")

#### 7.差异分析
da_results <- testNhoods(milo, design = ~ group, design.df = milo_design, reduced.dim = "Harmony")
da_results <- annotateNhoods(milo, da_results, coldata_col = "celltype")

### 标记细胞占比
## 官方认为<0.7的是有多个celltype混合
da_results$celltype <- ifelse(da_results$celltype_fraction < 0.7, "Mixed", da_results$celltype)

##可视化
plotDAbeeswarm(da_results, group.by = "celltype",alpha = 1)+
  scale_color_gradient2(midpoint=0, low="blue", mid="white",high="red", space ="Lab")+
  geom_hline(yintercept=0, linetype="dashed")

## TME的Augur
library(Augur)
augur = calculate_auc(tmp,
                      cell_type_col = "celltype_L1", 
                      label_col = "state",
                      n_threads = 8)

### 可视化
data.plot <- subset(augur$results, metric == "roc_auc")
data.plot$cell_type <- factor(data.plot$cell_type, levels = rev(augur$AUC$cell_type))
ggplot(data.plot, aes(cell_type, estimate, color = cell_type)) + 
  geom_violin() + 
  geom_jitter(size = .3) + 
  coord_flip() + 
  theme_bw()+
  theme(legend.position = "none")

data.plot <- augur$AUC
data.plot$cell_type <- factor(data.plot$cell_type, levels = rev(augur$AUC$cell_type))
ggplot(data.plot, aes(cell_type, auc, fill = cell_type)) + 
  geom_col() + 
  coord_flip() + 
  theme_bw()+
  theme(legend.position = "none")+ggsci::scale_fill_d3("category20") 

### 合并展示
data1 <- da_results %>% group_by(celltype) %>% summarise(logFC = mean(logFC))
colnames(data1)[1] <- "cell_type"

data2 <- augur$AUC
colnames(data2)[1] <- "cell_type"

data3 <- inner_join(data1, data2, by = "cell_type")

ggplot(data3, aes(logFC, auc, color = cell_type, label = cell_type)) + 
  geom_point(aes(size = abs(logFC)*auc), alpha=.4, show.legend = F) + 
  geom_hline(yintercept = 0.5, linetype="dashed", color='blue') + 
  geom_vline(xintercept = 0, linetype="dashed", color='blue') + 
  ggrepel::geom_text_repel(show.legend = F) + 
  theme_bw(base_size = 15)

### 尝试添加errorbar
data1 <- da_results %>% group_by(celltype) %>% summarise(logFC_mean = mean(logFC),xerr=sd(logFC))
colnames(data1) <- c("cell_type", "logFC", "xerr")

data2 <- subset(augur$results, metric == "roc_auc")
data2 <- data2 %>% group_by(cell_type) %>% summarise(AUC = mean(estimate),yerr=sd(estimate))
colnames(data2) <- c("cell_type", "auc", "yerr")

data_plot <- inner_join(data1, data2, by = "cell_type")

ggplot(data_plot, aes(x = logFC, y = auc, color = cell_type, label = cell_type)) +
  geom_point(size = 4) +  
  geom_errorbar(aes(ymin = auc - yerr, ymax = auc + yerr), width = 0.1,alpha=0.3) +  
  geom_errorbarh(aes(xmin = logFC- xerr, xmax = logFC + xerr), height = 0.1,alpha=0.3) +  
  geom_hline(yintercept = 0.5, linetype="dashed", color='black') + 
  geom_vline(xintercept = 0, linetype="dashed", color='black') + 
  ggrepel::geom_text_repel(show.legend = F,color="black") + 
  theme_bw(base_size = 15)+
  labs(x = "logFC by MiloR",y = "AUC score by Augur") +
  theme( legend.position = "none",
         panel.grid.major = element_blank(),  # Remove major grid lines
         panel.grid.minor = element_blank()   # Remove minor grid lines
  )

## 高危早发 vs 低危早发
tmp = subset(seu_filter, subset = state %in% c("Early_high_risk","Early_low_risk"))
meta.data <- tmp@meta.data[, c("orig.ident", "state","celltype_L1")]
colnames(meta.data) = c("sample", "group","celltype")
meta.data$sample = paste0(meta.data$sample,".",meta.data$group)
harmony.embeddings <- Embeddings(tmp, reduction = "harmony")
umap.embeddings <- Embeddings(tmp, reduction = "umap.harmony")
sce <- SingleCellExperiment(assays=list(counts=tmp[["RNA"]]@counts),
                            reducedDims=SimpleList(Harmony=harmony.embeddings, 
                                                   UMAP=umap.embeddings))

### 开始miloR
#### 1.创建miloR 对象
### 用去批次后的reduction构建SCE对象
milo <- Milo(sce)
colData(milo) <- DataFrame(meta.data)

#### 2.Construct KNN graph
reducedDimNames(milo)
milo <- buildGraph(milo, k = 30, d = 30, reduced.dim = "Harmony")

#### 3.Defining representative neighbourhoods on the KNN graph
milo <- makeNhoods(milo, prop = 0.1, k = 30, d=30, refined = TRUE, reduced_dims = "Harmony")

#### 4.Counting cells in neighbourhoods
milo <- countCells(milo, meta.data = as.data.frame(colData(milo)), sample="sample")

#### 5.Defining experimental design
milo_design <- as.data.frame(colData(milo))
milo_design <- distinct(milo_design[,-3])
milo_design$group = factor(milo_design$group,levels = c("Early_low_risk","Early_high_risk")) ##对照组在前面
rownames(milo_design) <- milo_design$sample
milo_design

#### 6.Computing neighbourhood connectivity
#### 需要时间
##报错了
# trace("calcNhoodDistance",
#       quote({
#         if (inherits(milo, "dgTMatrix")) {
#           milo <- as(milo, "CsparseMatrix")
#         }
#       }),
#       where = asNamespace("miloR"),  at = 2)
milo <- calcNhoodDistance(milo, d=30, reduced.dim = "Harmony")

#### 7.差异分析
da_results <- testNhoods(milo, design = ~ group, design.df = milo_design, reduced.dim = "Harmony")
da_results <- annotateNhoods(milo, da_results, coldata_col = "celltype")

### 标记细胞占比
## 官方认为<0.7的是有多个celltype混合
da_results$celltype <- ifelse(da_results$celltype_fraction < 0.7, "Mixed", da_results$celltype)

##可视化
plotDAbeeswarm(da_results, group.by = "celltype",alpha = 1)+
  scale_color_gradient2(midpoint=0, low="blue", mid="white",high="red", space ="Lab")+
  geom_hline(yintercept=0, linetype="dashed")

## TME的Augur
library(Augur)
augur = calculate_auc(tmp,
                      cell_type_col = "celltype_L1", 
                      label_col = "state",
                      n_threads = 8)

### 可视化
data.plot <- subset(augur$results, metric == "roc_auc")
data.plot$cell_type <- factor(data.plot$cell_type, levels = rev(augur$AUC$cell_type))
ggplot(data.plot, aes(cell_type, estimate, color = cell_type)) + 
  geom_violin() + 
  geom_jitter(size = .3) + 
  coord_flip() + 
  theme_bw()+
  theme(legend.position = "none")

data.plot <- augur$AUC
data.plot$cell_type <- factor(data.plot$cell_type, levels = rev(augur$AUC$cell_type))
ggplot(data.plot, aes(cell_type, auc, fill = cell_type)) + 
  geom_col() + 
  coord_flip() + 
  theme_bw()+
  theme(legend.position = "none")+ggsci::scale_fill_d3("category20") 

### 合并展示
data1 <- da_results %>% group_by(celltype) %>% summarise(logFC = mean(logFC))
colnames(data1)[1] <- "cell_type"

data2 <- augur$AUC
colnames(data2)[1] <- "cell_type"

data3 <- inner_join(data1, data2, by = "cell_type")

ggplot(data3, aes(logFC, auc, color = cell_type, label = cell_type)) + 
  geom_point(aes(size = abs(logFC)*auc), alpha=.4, show.legend = F) + 
  geom_hline(yintercept = 0.5, linetype="dashed", color='blue') + 
  geom_vline(xintercept = 0, linetype="dashed", color='blue') + 
  ggrepel::geom_text_repel(show.legend = F) + 
  theme_bw(base_size = 15)

### 尝试添加errorbar
data1 <- da_results %>% group_by(celltype) %>% summarise(logFC_mean = mean(logFC),xerr=sd(logFC))
colnames(data1) <- c("cell_type", "logFC", "xerr")

data2 <- subset(augur$results, metric == "roc_auc")
data2 <- data2 %>% group_by(cell_type) %>% summarise(AUC = mean(estimate),yerr=sd(estimate))
colnames(data2) <- c("cell_type", "auc", "yerr")

data_plot <- inner_join(data1, data2, by = "cell_type")

ggplot(data_plot, aes(x = logFC, y = auc, color = cell_type, label = cell_type)) +
  geom_point(size = 4) +  
  geom_errorbar(aes(ymin = auc - yerr, ymax = auc + yerr), width = 0.1,alpha=0.3) +  
  geom_errorbarh(aes(xmin = logFC- xerr, xmax = logFC + xerr), height = 0.1,alpha=0.3) +  
  geom_hline(yintercept = 0.5, linetype="dashed", color='black') + 
  geom_vline(xintercept = 0, linetype="dashed", color='black') + 
  ggrepel::geom_text_repel(show.legend = F,color="black") + 
  theme_bw(base_size = 15)+
  labs(x = "logFC by MiloR",y = "AUC score by Augur") +
  theme( legend.position = "none",
         panel.grid.major = element_blank(),  # Remove major grid lines
         panel.grid.minor = element_blank()   # Remove minor grid lines
  )

## 验证NA的结果  文章中早发15高，晚发346高，强调的是1:AR 6:EMT
library(AUCell)
module = data.table::fread("resource/module.csv",data.table = F)
seu_ep = subset(seu_filter,subset = celltype_L1 %in% c("Luminal cell","Basal cell","Hillock cell","Club cell"))

seu_ep <- NormalizeData(seu_ep)
seu_ep <- FindVariableFeatures(seu_ep, nfeatures = 2000)
seu_ep <- ScaleData(seu_ep)
seu_ep <- RunPCA(seu_ep)
seu_ep <- RunHarmony(seu_ep, group.by.vars = c("orig.ident"), reduction.use = "pca", dims.use = 1:50)
seu_ep = FindNeighbors(seu_ep, reduction = "harmony", dims = 1:30, k.param = init.k)
seu_ep = FindClusters(seu_ep, graph.name = "RNA_snn", resolution = 0.8)
seu_ep = RunUMAP(seu_ep, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")

DimPlot(seu_ep,reduction = "umap.harmony",label = T)
DimPlot(seu_ep,reduction = "umap.harmony",label = T,group.by = "celltype_L1")
DimPlot(seu_ep,reduction = "umap.harmony",label = T,group.by = "qc_score")
FeaturePlot(seu_ep, features = c("decontX_contamination"),reduction = "umap.harmony", order = TRUE,ncol=2)
FeaturePlot(seu_ep, features = c("KRT18", "MSMB",  "CD38", "KLK3", "MSMB", "ACP3", "NKX3-1"),reduction = "umap.harmony", order = TRUE,ncol=2)

## 过滤离群低质量的、
low_qc = c(8,10,13,15,14,12)
high_qc = setdiff(unique(seu_ep@meta.data$RNA_snn_res.0.8),low_qc)
seu_ep = subset(seu_ep,subset = RNA_snn_res.0.8 %in% high_qc)

seu_ep <- NormalizeData(seu_ep)
seu_ep <- FindVariableFeatures(seu_ep, nfeatures = 2000)
seu_ep <- ScaleData(seu_ep)
seu_ep <- RunPCA(seu_ep)
seu_ep <- RunHarmony(seu_ep, group.by.vars = c("orig.ident"), reduction.use = "pca", dims.use = 1:50)
seu_ep = FindNeighbors(seu_ep, reduction = "harmony", dims = 1:30, k.param = init.k)
seu_ep = FindClusters(seu_ep, graph.name = "RNA_snn", resolution = 1)
seu_ep = RunUMAP(seu_ep, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")

DimPlot(seu_ep,reduction = "umap.harmony",group.by = "RNA_snn_res.1",label = T)

for (i in unique(module[-1,]$V1)) {print(i)
  sig = filter(module,V1 == i)
  sig <- list(sig$V2)
  names(sig) <- i
  exprMatrix <- GetAssayData(seu_ep,assay = "RNA",slot = "data")
  cells_rankings <- AUCell_buildRankings(exprMatrix)
  cells_AUC <- AUCell_calcAUC(sig, cells_rankings, 
                              nCores = 8, 
                              aucMaxRank=nrow(cells_rankings)*0.05)
  sigmat <- getAUC(cells_AUC)
  sigmat <- t(as.data.frame(sigmat))
  colnames(sigmat) <- paste0(colnames(sigmat),"_AUCell")
  sigmat <- as.data.frame(sigmat)
  library(tibble)
  sigmat <- rownames_to_column(sigmat,"cell")
  metadata = seu_ep@meta.data
  metadata <- rownames_to_column(metadata,"cell")
  metadata <- merge(metadata,sigmat,by="cell")
  metadata <- column_to_rownames(metadata,"cell")
  seu_ep@meta.data <- metadata
}

## age_state分组
metadata = seu_ep@meta.data
data = select(metadata,c("age_state",paste0(unique(module[-1,]$V1),"_AUCell"))) 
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
  )+
  ggsci::scale_fill_d3("category20") 


## state分组
metadata = seu_ep@meta.data
data = select(metadata,c("state",paste0(unique(module[-1,]$V1),"_AUCell"))) 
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

## 差异分析 早发高位 vs 晚发高危
tmp = subset(seu_ep,subset = state == c("Early_high_risk","Late_high_risk"))
Idents(seu_ep) <- "state"
diffgenes <- FindMarkers(seu_ep, 
                         ident.1 = "Early_high_risk",  ## 结果正的在这里升高，负的下降
                         ident.2 = "Late_high_risk", 
                         logfc.threshold = 0)
markers <- diffgenes[diffgenes$p_val_adj < 0.05 & !grepl("^MT", rownames(diffgenes)), ]
## 火山图
library(ggrepel)
data <- markers
colnames(data) <- c("P.Value","logFC","pct.1","pct.2","adj.P.Val")
data$gene_id <- rownames(data)

##设置竖线和标注颜色
logFCfilter = 1
logFCcolor =1.5

### 标记上下调
index = data$adj.P.Val <0.05 & abs(data$logFC) > logFCfilter
data$group <- 0
data$group[index & data$logFC>0] = 1
data$group[index & data$logFC<0] = -1
data$group <- factor(data$group,levels = c(1,0,-1),labels =c("Up","NS","Down") )

ggplot(data=data, aes(x=logFC, y =-log10(adj.P.Val),color=group)) +
  geom_point(alpha=0.8, size=1.2)+
  scale_color_manual(values = c("red", "grey50", "blue4"))+
  labs(x="log2 (fold change)",y="-log10 (adj.P.Val)")+
  theme(plot.title = element_text(hjust = 0.4))+
  geom_hline(yintercept = -log10(0.05),lty=4,lwd=0.6,alpha=0.8)+
  geom_vline(xintercept = c(-logFCfilter,logFCfilter),lty=4,lwd=0.6,alpha=0.8)+
  theme_bw()+
  theme(panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black")) +
  theme(legend.position="top")+
  geom_point(data=subset(data, abs(logFC) >= logFCcolor & adj.P.Val <0.05),alpha=0.8, size=3,col="green4")+
  geom_text_repel(data=subset(data, abs(logFC) >= logFCcolor & adj.P.Val <0.05),
                  aes(label=gene_id),col="black",alpha = 0.8)


## GSEA
library(clusterProfiler)
markers$gene <- rownames(markers)
gid <- bitr(unique(markers$gene), 'SYMBOL', 'ENTREZID', OrgDb= 'org.Hs.eg.db')
colnames(gid)[1] <- "gene"
markers <- merge(markers, gid, by='gene')

gene_df <- markers
geneList <- gene_df$avg_log2FC
names(geneList) =  gene_df$gene
geneList = sort(geneList, decreasing = TRUE)
head(geneList)
genesets <- read.gmt("resource/h.all.v2022.1.Hs.symbols.gmt")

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
  ggtitle("Early_high_risk vs Late_high_risk")+
  theme(plot.title = element_text(hjust = 0.5))

library(GseaVis)

setid <- c("HALLMARK_ANDROGEN_RESPONSE" )

gseaNb(object = y,
            geneSetID = setid,
            newGsea = T,
            addPval = T,
            rmHt = T,
            pvalX = 0.8,
            pvalY = 0.5,
            pFill = "white",
            addGene = T,
            markTopgene = T,
            geneCol = "#009933",
            topGeneN = 10)+ggtitle("ANDROGEN_RESPONSE")

## 差异分析 早发高危 vs 早发低危
tmp = subset(seu_ep,subset = state == c("Early_high_risk","Early_low_risk"))
Idents(seu_ep) <- "state"
diffgenes <- FindMarkers(seu_ep, 
                         ident.1 = "Early_high_risk",  ## 结果正的在这里升高，负的下降
                         ident.2 = "Early_low_risk", 
                         logfc.threshold = 0)
markers <- diffgenes[diffgenes$p_val_adj < 0.05 & !grepl("^MT", rownames(diffgenes)), ]
## 火山图
library(ggrepel)
data <- markers
colnames(data) <- c("P.Value","logFC","pct.1","pct.2","adj.P.Val")
data$gene_id <- rownames(data)

##设置竖线和标注颜色
logFCfilter = 1
logFCcolor =1.5

### 标记上下调
index = data$adj.P.Val <0.05 & abs(data$logFC) > logFCfilter
data$group <- 0
data$group[index & data$logFC>0] = 1
data$group[index & data$logFC<0] = -1
data$group <- factor(data$group,levels = c(1,0,-1),labels =c("Up","NS","Down") )

ggplot(data=data, aes(x=logFC, y =-log10(adj.P.Val),color=group)) +
  geom_point(alpha=0.8, size=1.2)+
  scale_color_manual(values = c("red", "grey50", "blue4"))+
  labs(x="log2 (fold change)",y="-log10 (adj.P.Val)")+
  theme(plot.title = element_text(hjust = 0.4))+
  geom_hline(yintercept = -log10(0.05),lty=4,lwd=0.6,alpha=0.8)+
  geom_vline(xintercept = c(-logFCfilter,logFCfilter),lty=4,lwd=0.6,alpha=0.8)+
  theme_bw()+
  theme(panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black")) +
  theme(legend.position="top")+
  geom_point(data=subset(data, abs(logFC) >= logFCcolor & adj.P.Val <0.05),alpha=0.8, size=3,col="green4")+
  geom_text_repel(data=subset(data, abs(logFC) >= logFCcolor & adj.P.Val <0.05),
                  aes(label=gene_id),col="black",alpha = 0.8)


## GSEA
library(clusterProfiler)
markers$gene <- rownames(markers)
gid <- bitr(unique(markers$gene), 'SYMBOL', 'ENTREZID', OrgDb= 'org.Hs.eg.db')
colnames(gid)[1] <- "gene"
markers <- merge(markers, gid, by='gene')

gene_df <- markers
geneList <- gene_df$avg_log2FC
names(geneList) =  gene_df$gene
geneList = sort(geneList, decreasing = TRUE)
head(geneList)
genesets <- read.gmt("resource/h.all.v2022.1.Hs.symbols.gmt")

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
  ggtitle("Early_high_risk vs Early_low_risk")+
  theme(plot.title = element_text(hjust = 0.5))

## 表达量确认
data = FetchData(seu_ep,c("state","AR"))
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


## 确认注释
## 基底细胞
FeaturePlot(seu_ep, features = c("KRT5", "KRT14", "TP63"),reduction = "umap.harmony", order = TRUE,ncol=2)
## 7

## Lum
FeaturePlot(seu_ep, features = c("KRT18", "MSMB",  "CD38", "KLK3", "ACP3", "NKX3-1"),reduction = "umap.harmony", order = TRUE,ncol=2)

## club cell
FeaturePlot(seu_ep, features =c("LTF", "MMP7", "PIGR", "CP"),reduction = "umap.harmony", order = TRUE,ncol=2)
## 7

## Hillock cell
FeaturePlot(seu_ep, features =c("KRT13", "CLDN4", "LY6D"),reduction = "umap.harmony", order = TRUE,ncol=2)


Idents(seu_ep) <- "RNA_snn_res.1"
seu_ep <- FindSubCluster(
  seu_ep,
  cluster="7",
  graph.name = "RNA_snn",
  subcluster.name = "RNA_snn_res.1_C7",
  resolution = 0.4
)

DimPlot(seu_ep,label = T,group.by = "RNA_snn_res.1_C7",raster = F,reduction = "umap.harmony") + DimPlot(seu_ep,reduction = "umap.harmony",group.by = "celltype_L1",label = T)

Idents(seu_ep) <- "RNA_snn_res.1_C7"
seu_ep <- RenameIdents(seu_ep,
                       "0" = "Basal cell",
                       "1" = "Basal cell",
                       "2" = "Luminal cell",
                       "3" = "Luminal cell",
                       "4" = "Luminal cell",
                       "5" = "Club cell",
                       "6" = "Club cell",
                       "7_0" = "Basal cell",
                       "7_1" = "Hillock cell",
                       "7_2" = "Basal cell",
                       "8" = "Luminal cell",
                       "9" = "Luminal cell",
                       "10" = "Hillock cell",
                       "11" = "Luminal cell",
                       "12" = "Luminal cell",
                       "13" = "Luminal cell"
)
seu_ep@meta.data$celltype_L1 = Idents(seu_ep)

DimPlot(seu_ep, 
        label = F,
        reduction = "umap.harmony",group.by = "celltype_L1",raster = F
)+ ggsci::scale_color_d3("category20")+ DimPlot(seu_ep, 
                                                label = F,
                                                reduction = "umap.harmony",group.by = "state",raster = F
)   + ggsci::scale_color_d3("category20") 


## 把lum再单独挑出来
seu_lum = subset(seu_ep,subset = celltype_L1 == "Luminal cell")
seu_lum <- NormalizeData(seu_lum)
seu_lum <- FindVariableFeatures(seu_lum, nfeatures = 2000)
seu_lum <- ScaleData(seu_lum)
seu_lum <- RunPCA(seu_lum)
seu_lum <- RunHarmony(seu_lum, group.by.vars = c("orig.ident"), reduction.use = "pca", dims.use = 1:50)
seu_lum = FindNeighbors(seu_lum, reduction = "harmony", dims = 1:30, k.param = init.k)
seu_lum = FindClusters(seu_lum, graph.name = "RNA_snn", resolution = 1)
seu_lum = RunUMAP(seu_lum, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")

DimPlot(seu_lum,reduction = "umap.harmony",group.by = "state")

## 差异分析 早发高位 vs 晚发高危
tmp = subset(seu_lum,subset = state == c("Early_high_risk","Late_high_risk"))
Idents(seu_ep) <- "state"
diffgenes <- FindMarkers(seu_lum, 
                         ident.1 = "Early_high_risk",  ## 结果正的在这里升高，负的下降
                         ident.2 = "Late_high_risk", 
                         logfc.threshold = 0)
markers <- diffgenes[diffgenes$p_val_adj < 0.05 & !grepl("^MT", rownames(diffgenes)), ]
## 火山图
library(ggrepel)
data <- markers
colnames(data) <- c("P.Value","logFC","pct.1","pct.2","adj.P.Val")
data$gene_id <- rownames(data)

##设置竖线和标注颜色
logFCfilter = 1
logFCcolor =1.5

### 标记上下调
index = data$adj.P.Val <0.05 & abs(data$logFC) > logFCfilter
data$group <- 0
data$group[index & data$logFC>0] = 1
data$group[index & data$logFC<0] = -1
data$group <- factor(data$group,levels = c(1,0,-1),labels =c("Up","NS","Down") )

ggplot(data=data, aes(x=logFC, y =-log10(adj.P.Val),color=group)) +
  geom_point(alpha=0.8, size=1.2)+
  scale_color_manual(values = c("red", "grey50", "blue4"))+
  labs(x="log2 (fold change)",y="-log10 (adj.P.Val)")+
  theme(plot.title = element_text(hjust = 0.4))+
  geom_hline(yintercept = -log10(0.05),lty=4,lwd=0.6,alpha=0.8)+
  geom_vline(xintercept = c(-logFCfilter,logFCfilter),lty=4,lwd=0.6,alpha=0.8)+
  theme_bw()+
  theme(panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black")) +
  theme(legend.position="top")+
  geom_point(data=subset(data, abs(logFC) >= logFCcolor & adj.P.Val <0.05),alpha=0.8, size=3,col="green4")+
  geom_text_repel(data=subset(data, abs(logFC) >= logFCcolor & adj.P.Val <0.05),
                  aes(label=gene_id),col="black",alpha = 0.8)

FeaturePlot(seu_lum,features = c("NPY","AMACR","FOLH1","PCA3"),reduction = "umap.harmony")
plot_density(seu_lum,features = c("NPY","AMACR","FOLH1","PCA3"),reduction = "umap.harmony")

## GSEA
library(clusterProfiler)
markers$gene <- rownames(markers)
gid <- bitr(unique(markers$gene), 'SYMBOL', 'ENTREZID', OrgDb= 'org.Hs.eg.db')
colnames(gid)[1] <- "gene"
markers <- merge(markers, gid, by='gene')

gene_df <- markers
geneList <- gene_df$avg_log2FC
names(geneList) =  gene_df$gene
geneList = sort(geneList, decreasing = TRUE)
head(geneList)
genesets <- read.gmt("resource/h.all.v2022.1.Hs.symbols.gmt")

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
  ggtitle("Early_high_risk vs Late_high_risk")+
  theme(plot.title = element_text(hjust = 0.5))

library(GseaVis)

setid <- c("HALLMARK_ANDROGEN_RESPONSE" )

gseaNb(object = y,
       geneSetID = setid,
       newGsea = T,
       addPval = T,
       rmHt = T,
       pvalX = 0.8,
       pvalY = 0.5,
       pFill = "white",
       addGene = T,
       markTopgene = T,
       geneCol = "#009933",
       topGeneN = 10)+ggtitle("ANDROGEN_RESPONSE")

## 差异分析 早发高危 vs 早发低危
tmp = subset(seu_lum,subset = state == c("Early_high_risk","Early_low_risk"))
Idents(seu_lum) <- "state"
diffgenes <- FindMarkers(seu_lum, 
                         ident.1 = "Early_high_risk",  ## 结果正的在这里升高，负的下降
                         ident.2 = "Early_low_risk", 
                         logfc.threshold = 0)
markers <- diffgenes[diffgenes$p_val_adj < 0.05 & !grepl("^MT", rownames(diffgenes)), ]
## 火山图
library(ggrepel)
data <- markers
colnames(data) <- c("P.Value","logFC","pct.1","pct.2","adj.P.Val")
data$gene_id <- rownames(data)

##设置竖线和标注颜色
logFCfilter = 1
logFCcolor =1.5

### 标记上下调
index = data$adj.P.Val <0.05 & abs(data$logFC) > logFCfilter
data$group <- 0
data$group[index & data$logFC>0] = 1
data$group[index & data$logFC<0] = -1
data$group <- factor(data$group,levels = c(1,0,-1),labels =c("Up","NS","Down") )

ggplot(data=data, aes(x=logFC, y =-log10(adj.P.Val),color=group)) +
  geom_point(alpha=0.8, size=1.2)+
  scale_color_manual(values = c("red", "grey50", "blue4"))+
  labs(x="log2 (fold change)",y="-log10 (adj.P.Val)")+
  theme(plot.title = element_text(hjust = 0.4))+
  geom_hline(yintercept = -log10(0.05),lty=4,lwd=0.6,alpha=0.8)+
  geom_vline(xintercept = c(-logFCfilter,logFCfilter),lty=4,lwd=0.6,alpha=0.8)+
  theme_bw()+
  theme(panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black")) +
  theme(legend.position="top")+
  geom_point(data=subset(data, abs(logFC) >= logFCcolor & adj.P.Val <0.05),alpha=0.8, size=3,col="green4")+
  geom_text_repel(data=subset(data, abs(logFC) >= logFCcolor & adj.P.Val <0.05),
                  aes(label=gene_id),col="black",alpha = 0.8)


## GSEA
library(clusterProfiler)
markers$gene <- rownames(markers)
gid <- bitr(unique(markers$gene), 'SYMBOL', 'ENTREZID', OrgDb= 'org.Hs.eg.db')
colnames(gid)[1] <- "gene"
markers <- merge(markers, gid, by='gene')

gene_df <- markers
geneList <- gene_df$avg_log2FC
names(geneList) =  gene_df$gene
geneList = sort(geneList, decreasing = TRUE)
head(geneList)
genesets <- read.gmt("resource/h.all.v2022.1.Hs.symbols.gmt")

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
  ggtitle("Early_high_risk vs Early_low_risk")+
  theme(plot.title = element_text(hjust = 0.5))

## 表达量确认
data = FetchData(seu_lum,c("state","AR"))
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

## 轨迹
## Cytroce
library(CytoTRACE2)
seu_lum <- cytotrace2(seu_lum, species = "human", is_seurat = TRUE, slot_type = "data", 
                      full_model = F, ncores = 5)

DimPlot(seu_lum, reduction = "umap.harmony", group.by = "preKNN_CytoTRACE2_Potency", label = T) + ggsci::scale_color_d3()
FeaturePlot(seu_lum, reduction = "umap.harmony", features = "CytoTRACE2_Score") +plot_density(seu_lum, reduction = "umap.harmony", features = "CytoTRACE2_Score")

## RNA velo
library(Matrix)
library(SeuratWrappers)
library(tidyverse)
library(magrittr)
source("R/IO.R")
source("R/preprocess.R")

all_dirs <- list.dirs("data/", full.names = FALSE, recursive = FALSE)

read_velocyto_matrices <- function(sample_id, base_path) {
  # 构建完整路径：base_path/sample_id/filtered/
  sample_path <- file.path(base_path, sample_id, "filtered")
  message(glue::glue("Loading matrices from {sample_path} ..."))
  
  # 检查必要文件是否存在
  required_files <- c("barcodes.tsv", "features.tsv", "spliced.mtx", "unspliced.mtx")
  missing_required <- required_files[!file.exists(file.path(sample_path, required_files))]
  if (length(missing_required) > 0) {
    stop(glue::glue("Missing required files in {sample_path}: {paste(missing_required, collapse=', ')}"))
  }
  
  # 读取 barcodes 和 features
  barcodes <- readLines(file.path(sample_path, "barcodes.tsv"))
  features <- read.table(file.path(sample_path, "features.tsv"), 
                         header = FALSE, sep = "\t", 
                         stringsAsFactors = FALSE)
  gene_names <- features$V1  # 或者使用 features$V2 如果你想用基因符号
  
  # 【新增】给barcodes添加样本ID前缀
  barcodes_with_prefix <- paste0(sample_id, "_", barcodes)
  message(glue::glue("Sample {sample_id}: {length(barcodes)} cells, adding prefix"))
  
  # 读取矩阵文件
  spliced <- readMM(file.path(sample_path, "spliced.mtx"))
  unspliced <- readMM(file.path(sample_path, "unspliced.mtx"))
  
  # 检查矩阵维度并决定是否需要转置
  message(glue::glue("Raw matrix dimensions - spliced: {paste(dim(spliced), collapse='x')}, features: {length(gene_names)}, barcodes: {length(barcodes)}"))
  
  if (nrow(spliced) == length(barcodes) && ncol(spliced) == length(gene_names)) {
    # 需要转置：行是细胞，列是基因 -> 行是基因，列是细胞
    spliced <- t(spliced)
    unspliced <- t(unspliced)
    message("Transposing matrices (cells x genes -> genes x cells)")
  } else if (nrow(spliced) == length(gene_names) && ncol(spliced) == length(barcodes)) {
    # 不需要转置：已经是行是基因，列是细胞
    message("Matrices already in correct orientation (genes x cells)")
  } else {
    # 维度不匹配，输出详细信息帮助调试
    stop(glue::glue("Dimension mismatch: spliced matrix {paste(dim(spliced), collapse='x')}, genes: {length(gene_names)}, barcodes: {length(barcodes)}"))
  }
  
  # 【修改】设置行名和列名（使用带前缀的barcodes）
  rownames(spliced) <- gene_names
  colnames(spliced) <- barcodes_with_prefix  # 使用带前缀的barcodes
  rownames(unspliced) <- gene_names
  colnames(unspliced) <- barcodes_with_prefix  # 使用带前缀的barcodes
  
  # 处理 ambiguous 矩阵（如果存在）
  result <- list(
    spliced = spliced,
    unspliced = unspliced
  )
  
  if (file.exists(file.path(sample_path, "ambiguous.mtx"))) {
    ambiguous <- readMM(file.path(sample_path, "ambiguous.mtx"))
    # 应用相同的转置逻辑
    if (nrow(spliced) != nrow(ambiguous) || ncol(spliced) != ncol(ambiguous)) {
      if (nrow(ambiguous) == length(barcodes) && ncol(ambiguous) == length(gene_names)) {
        ambiguous <- t(ambiguous)
      }
    }
    rownames(ambiguous) <- gene_names
    colnames(ambiguous) <- barcodes_with_prefix  # 使用带前缀的barcodes
    result$ambiguous <- ambiguous
  }
  
  return(result)
}

base_dir = "data/"
samples_dirs <- all_dirs[sapply(all_dirs, function(x) {
  dir.exists(file.path(base_dir, x, "filtered"))
})]

ldat <- pbapply::pblapply(samples_dirs, function(sample_id) {
  read_velocyto_matrices(sample_id, base_dir)
})
names(ldat) <- samples_dirs

matrix.name <- names(ldat[[1]])
ldat.merged <- lapply(matrix.name, function(mn){
  mat.list <- lapply(ldat, function(xx) xx[[mn]])
  do.call(cbind, mat.list) ## merge by columns (cell.ID)
})
names(ldat.merged) <- matrix.name
sapply(ldat.merged, dim)

## 需要一致
head(colnames(ldat.merged$spliced))
head(colnames(seu_lum))

## 筛选共同的细胞
common_cells <- intersect(colnames(seu_lum), colnames(ldat.merged$spliced))

for (i in seq_along(ldat.merged)) {
  ldat.merged[[i]] <- ldat.merged[[i]][, common_cells]
}
sapply(ldat.merged, dim)

seu_ep_velo = seu_lum[, common_cells]

## T
colnames(seu_ep_velo) %in% colnames(ldat.merged$spliced) %>% all()

#### Loom2Seurat ####
emat <- ldat.merged$spliced   # exonic read (spliced) expression matrix
nmat <- ldat.merged$unspliced # intronic read (unspliced) expression matrix

## drop the unexpressed genes
clusters <- seu_ep_velo$celltype_L1
emat <- filter.genes.by.cluster.expression(emat, clusters, min.max.cluster.average = 0.1)
nmat <- filter.genes.by.cluster.expression(nmat, clusters, min.max.cluster.average = 0.01)

genes.use <- intersect(rownames(emat), rownames(nmat))
length(genes.use)

emat <- emat[genes.use, ]
nmat <- nmat[genes.use, ]

ldat2 <- list(
  spliced = emat,
  unspliced = nmat
)

sapply(ldat2, dim)

## New a Seurat object
seu2 <- as.Seurat(x = ldat2)
seu2
seu2[["RNA"]] <- seu2[["spliced"]]
DefaultAssay(seu2) <- "RNA"

## add meta.data
seu2@meta.data <- seu_ep_velo@meta.data

## add reductions
for (rd.name in Reductions(seu_ep_velo)) {
  seu2[[rd.name]] <- seu_ep_velo[[rd.name]]
}

## in case of the issue of `Convert`
## https://github.com/mojaveazure/seurat-disk/issues/134
## the dimensions of `feature.loading` should be consistent with the `scale.data`.
seu2[["pca"]]@feature.loadings <- matrix()
seu2@reductions$harmony = "NA"

SeuratDisk::SaveH5Seurat(seu2, filename = "output/04.HS_BM_donor1.h5Seurat", overwrite = TRUE)
SeuratDisk::Convert("output/04.HS_BM_donor1.h5Seurat", dest = "h5ad", overwrite = TRUE)

