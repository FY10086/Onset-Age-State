seu_lum = qs::qread("output/lum.qs")
library(dplyr)
library(tidyr)
library(glmnet)
library(ggplot2)
library(Seurat)

seu_lum$RAPGEF6 = FetchData(seu_lum,"RAPGEF6")
seu_lum$state1 = ifelse(seu_lum$RAPGEF6>=mean(seu_lum$RAPGEF6),"High","Low")
q <- quantile(seu_lum$RAPGEF6, probs = c(0.5, 0.9), na.rm = TRUE)
seu_lum$state1 <- ifelse(
  seu_lum$RAPGEF6 >= q[2], "High",
  ifelse(seu_lum$RAPGEF6 <= q[1], "Low", "Med")
)

Idents(seu_lum) <- "state1"
diffgenes <- FindMarkers(seu_lum, 
                         ident.1 = "High",
                         ident.2 = "Low", 
                         logfc.threshold = 0)
markers <- diffgenes[diffgenes$p_val_adj < 0.05 & !grepl("^MT", rownames(diffgenes)) & !grepl("^ENSG", rownames(diffgenes))  & !grepl("^LINC", rownames(diffgenes))& !grepl("^MIR", rownames(diffgenes)), ]
## 火山图
library(ggrepel)
data <- markers
colnames(data) <- c("P.Value","logFC","pct.1","pct.2","adj.P.Val")
data$gene_id <- rownames(data)

##设置竖线和标注颜色
logFCfilter = 1
logFCcolor =1.2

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
  ggtitle("High_RAPGEF6 vs Low_RAPGEF6")+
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

## Identifying prognostic targets in metastatic prostate cancer beyond AR

## validation
clinical <- data.table::fread(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/survival_PRAD_survival.txt",data.table = F)
clinical$num <- ifelse(substr(clinical$sample,14,15)=="01","Tum","Nor")

load(file = "C:/Users/Administrator/Desktop/R_Date/TCGA/TCGA_PRAD_TPM_CancerOnly.Rdata")
tmp <-  data[,c("RAPGEF6","DHFR")]
tmp$sample <- substr(rownames(tmp),1,15)

clinical <- merge(tmp,clinical,by="sample")
clin <- dplyr::filter(clinical,num == "Tum")
library(dplyr)
library(survival)
library(survminer)

df_clean <- clin %>%
  filter(!is.na(PFI)) %>%
  mutate(
    RAPGEF6_status = ifelse(RAPGEF6 > median(RAPGEF6, na.rm = TRUE), "RAPGEF6_High", "RAPGEF6_Low"),
    DHFR_status    = ifelse(DHFR > median(DHFR, na.rm = TRUE), "DHFR_High", "DHFR_Low"),
    group = factor(
      paste(RAPGEF6_status, DHFR_status, sep = "+"),
      levels = c(
        "RAPGEF6_High+DHFR_High",
        "RAPGEF6_High+DHFR_Low",
        "RAPGEF6_Low+DHFR_High",
        "RAPGEF6_Low+DHFR_Low"
      )
    )
  )

sfit_pfs <- survfit(Surv(PFI.time, PFI) ~ group, data = df_clean)

pw <- pairwise_survdiff(
  Surv(PFI.time, PFI) ~ group,
  data = df_clean,
  p.adjust.method = "BH"
)

format_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))

pw_res <- as.data.frame(as.table(pw$p.value)) %>%
  filter(!is.na(Freq)) %>%
  mutate(label = paste0(Var1, " vs ", Var2, ": ", format_p(Freq)))

pairwise_txt <- paste(pw_res$label, collapse = "\n")

ggsurvplot(
  sfit_pfs,
  conf.int = FALSE,
  pval = pairwise_txt,
  pval.size = 3.5,
  pval.coord = c(0, 0.12),
  title = "RAPGEF6 + DHFR",
  palette = "jco",
  legend.title = "Group",
  legend.labs = levels(df_clean$group),
  ggtheme = theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
)