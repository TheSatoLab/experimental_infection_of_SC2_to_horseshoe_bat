rm( list=ls(all=TRUE) ) # clean up R workspace
library("tidyverse")
library("DESeq2")
library(ggrepel)
library(EnhancedVolcano)
library("dplyr")
library(limma)
library(ggplot2)
library(patchwork)
library(gridExtra)
library(tibble)


setwd("~/Desktop/PJ4_Bat_experimental_infection/DEseq_bat_NoFilt")


##input the raw matrix of D0, D4, D14
count.infection <- read.table("input/bat_count.txt", 
                    sep = "\t",  header = T, row.names = 1)
count.infection <- count.infection %>% mutate(Symbol.bat = rownames(count.infection))


##input the raw matrix of mock
count.ligand <- read.table("input/bat_mock_count.txt", 
                    sep = "\t",  header = T, row.names = 1)
count.ligand <- count.ligand %>% mutate(Symbol.bat = rownames(count.ligand))


##merge infection data and ligand data
count <- merge(count.infection, count.ligand, by = "Symbol.bat")
rownames(count) <- count$Symbol.bat
count <- count %>% dplyr::select(-Symbol.bat)
# NA を含む行を削除
count <- na.omit(count)

##input the ortholog list
orthologs <- read.table("input/gene_orthologs_hs_rf_ma_20251114.txt", 
                        sep = "\t",  header = T, row.names = NULL)

# ##merge infection data and ortholog list
# count <- merge(count, orthologs, by = "Symbol.bat")
# rownames(count) <- count$Symbol.human
# count <- count %>% select(-Symbol.hamster, -Symbol.bat, -Symbol.human)
# # NA を含む行を削除
# count <- na.omit(count)


##input the info matrix
sample.info <- "input/sample_info_bat.txt"
sample <- read.csv(sample.info, sep = "\t",header=T)
# sample <- sample %>% mutate(con = gsub(".*_(Mock|LPS|Poly)(.*)_(Lu|Sp).*", "\\1_\\3", sample$V2))
# sample <- sample %>% mutate(con2 = ifelse(grepl("Mock.*Lu", sample$ID), "A1",
#                                           ifelse(grepl("Mock.*Sp", sample$ID), "A2",
#                                                  ifelse(grepl("Poly.*Lu", sample$ID), "B1",
#                                                         ifelse(grepl("Poly.*Sp", sample$ID), "B2",
#                                                                ifelse(grepl("LPS.*Lu", sample$ID), "C1",
#                                                                       ifelse(grepl("LPS.*Sp", sample$ID), "C2", NA)))))))






# D0 vs D4 ----------------------------------------------------------------
##select the interest samples
sample.D0_D4 <- sample %>% filter(con == "D0" | con == "D4")
count.D0_D4 <- count %>%
  dplyr::select(dplyr::one_of(sample.D0_D4$ID))


##factorに変換
sample.D0_D4$con <- factor(sample.D0_D4$con)
sample.D0_D4$batch <- factor(sample.D0_D4$batch)

# ##convert to matrix
# sample.D0_D4 <- as.matrix(sample.D0_D4)

##set group
# group <- data.frame(con = factor(c(sample.poly$con2)))

##DEseq
dds <- DESeqDataSetFromMatrix(countData = count.D0_D4, colData = sample.D0_D4, design = ~ con + batch)
dds$con <- relevel(dds$con, ref = "D0")
dds <- DESeq(dds)
res1 <- results(dds, independentFiltering=FALSE, contrast = c("con", "D4", "D0"))
# res1 <- results(dds, independentFiltering=FALSE, contrast = c("batch", "1st", "2nd"))
head(res1)


##Desccribe the PCA plot befor and after batch correction
vsd <- vst(dds, blind=FALSE)

pca_before <- plotPCA(vsd, intgroup=c("con","batch"), returnData=TRUE)
percentVar <- round(100 * attr(pca_before, "percentVar"))

p1 <- ggplot(pca_before, aes(PC1, PC2, color=con, shape=batch)) +
  geom_point(size=3) +
  xlab(paste0("PC1 (", percentVar[1], "%)")) +
  ylab(paste0("PC2 (", percentVar[2], "%)")) +
  ggtitle("Before batch correction") +
  theme_bw()


vsd_corrected <- vsd
assay(vsd_corrected) <- removeBatchEffect(
  assay(vsd),
  batch = vsd$batch
)


pca_after <- plotPCA(vsd_corrected, intgroup=c("con","batch"), returnData=TRUE)
percentVar2 <- round(100 * attr(pca_after, "percentVar"))

p2 <- ggplot(pca_after, aes(PC1, PC2, color=con, shape=batch)) +
  geom_point(size=3) +
  xlab(paste0("PC1 (", percentVar2[1], "%)")) +
  ylab(paste0("PC2 (", percentVar2[2], "%)")) +
  ggtitle("After batch correction") +
  theme_bw()

p1 + p2

# PDF ファイルを開く
pdf("output/PCA_before_after_batch_correction_D0_D4.pdf", width = 10, height = 5)

# 2つのプロットを横に並べて描画
grid.arrange(p1, p2, ncol = 2)

# PDF を閉じる
dev.off()


##create MA plot
out.pdfname <- "output/plotMA_D0_D4.pdf"
pdf(out.pdfname,width = 5, height = 5)
plotMA(res1, alpha = 0.01)
dev.off()


## res1 をデータフレーム化して gene symbol を列にする
res1_df <- as.data.frame(res1) %>%
  rownames_to_column("Symbol.bat")

## オルソログ表とマージ（共通 1:1 オルソログだけに限定）
res1_ortho <- res1_df %>%
  inner_join(orthologs, by = "Symbol.bat") %>%
  drop_na(Symbol.hamster, Symbol.human)   # 必要なら

## EnhancedVolcano 用に、行名を human symbol（or ortholog ID）にする
rownames(res1_ortho) <- res1_ortho$Symbol.human

## EnhancedVolcano が必要とする列だけに絞る（任意だけどスッキリ）
res1_ortho_for_volcano <- res1_ortho %>%
  dplyr::select(log2FoldChange, lfcSE, stat, pvalue, padj)


##create volcano plot
out.pdfname <- "output/volcano_D0_D4.pdf"
pdf(out.pdfname,width = 7, height = 5)

FC <- 1
p <- 0.05

keyvals <- rep('grey75', nrow(res1_ortho_for_volcano))
names(keyvals) <- rep('NS', nrow(res1_ortho_for_volcano))

keyvals[which(abs(res1_ortho_for_volcano$log2FoldChange) > FC & res1_ortho_for_volcano$padj > p)] <- 'grey50'
names(keyvals)[which(abs(res1_ortho_for_volcano$log2FoldChange) > FC & res1_ortho_for_volcano$padj > p)] <- 'log2FoldChange'

keyvals[which(abs(res1_ortho_for_volcano$log2FoldChange) < FC & res1_ortho_for_volcano$padj < p)] <- 'grey25'
names(keyvals)[which(abs(res1_ortho_for_volcano$log2FoldChange)  < FC & res1_ortho_for_volcano$padj < p)] <- '-Log10P'

keyvals[which(res1_ortho_for_volcano$log2FoldChange < -FC & res1_ortho_for_volcano$padj < p)] <- 'blue2'
names(keyvals)[which(res1_ortho_for_volcano$log2FoldChange  < -FC & res1_ortho_for_volcano$padj < p)] <- 'Signif. down-regulated'

keyvals[which(res1_ortho_for_volcano$log2FoldChange > FC & res1_ortho_for_volcano$padj < p)] <- 'red2'
names(keyvals)[which(res1_ortho_for_volcano$log2FoldChange > FC & res1_ortho_for_volcano$padj < p)] <- 'Signif. up-regulated'

unique(keyvals)
unique(names(keyvals))

EnhancedVolcano(res1_ortho_for_volcano,
                lab = rownames(res1_ortho_for_volcano),
                x = 'log2FoldChange',
                y = 'padj',
                #selectLab = c('DSG2','CALML4','MLEC','PKP2','VIL1','EPCAM','KRT8','FUT8','MUC13','TSPAN8','TBXAS1','GBP6','CLIC3','TACC2','TGM1','CRABP2','MAST4','FASN','ALDH3A1','ACPP','ANXA8L2'),
                xlim = c(-7,7),
                xlab = bquote(~Log[2] ~ 'fold change'),
                ylab = bquote(~-Log[10] ~ italic(P)),
                axisLabSize = 10,
                title = 'D0 vs D4 of bat lung',
                pCutoff = 0.05,
                FCcutoff = 1.0,
                pointSize = 0.3,
                #shape = c(6, 4, 2, 11, 15),
                colCustom = keyvals,
                colAlpha = 4/5,
                #legend = c('NS','Log (base 2) fold-change','P value','P value & Log (base 2) fold-change'),
                legendPosition = 'right',
                legendLabSize = 10,
                legendIconSize = 5,
                #drawConnectors = TRUE,
                #widthConnectors = 0.3,
                #lengthConnectors = unit(0.01, "npc"),
                #colConnectors = 'black',
                #max.overlaps = 15,
                labSize = 3)
dev.off()


## 全遺伝子版（既存）
write.table(res1, file = "output/result_D0_D4_allGenes.txt",
            row.names = TRUE, col.names = TRUE, sep = "\t", quote = FALSE)

## 共通オルソログのみ
write.table(res1_ortho, file = "output/result_D0_D4_orthologsOnly.txt",
            row.names = TRUE, col.names = TRUE, sep = "\t", quote = FALSE)



# D0 vs D14 ---------------------------------------------------------------
##select the interest samples
sample.D0_D14 <- sample %>% filter(con == "D0" | con == "D14")
count.D0_D14 <- count %>%
  dplyr::select(dplyr::one_of(sample.D0_D14$ID))


##factorに変換
sample.D0_D14$con <- factor(sample.D0_D14$con)
sample.D0_D14$batch <- factor(sample.D0_D14$batch)

# ##convert to matrix
# sample.D0_D14 <- as.matrix(sample.D0_D14)

##set group
# group <- data.frame(con = factor(c(sample.poly$con2)))

##DEseq
dds <- DESeqDataSetFromMatrix(countData = count.D0_D14, colData = sample.D0_D14, design = ~ con + batch)
dds$con <- relevel(dds$con, ref = "D0")
dds <- DESeq(dds)
res1 <- results(dds, independentFiltering=FALSE, contrast = c("con", "D14", "D0"))
# res1 <- results(dds, independentFiltering=FALSE, contrast = c("batch", "1st", "2nd"))
head(res1)


##Desccribe the PCA plot befor and after batch correction
vsd <- vst(dds, blind=FALSE)

pca_before <- plotPCA(vsd, intgroup=c("con","batch"), returnData=TRUE)
percentVar <- round(100 * attr(pca_before, "percentVar"))

p1 <- ggplot(pca_before, aes(PC1, PC2, color=con, shape=batch)) +
  geom_point(size=3) +
  xlab(paste0("PC1 (", percentVar[1], "%)")) +
  ylab(paste0("PC2 (", percentVar[2], "%)")) +
  ggtitle("Before batch correction") +
  theme_bw()


vsd_corrected <- vsd
assay(vsd_corrected) <- removeBatchEffect(
  assay(vsd),
  batch = vsd$batch
)


pca_after <- plotPCA(vsd_corrected, intgroup=c("con","batch"), returnData=TRUE)
percentVar2 <- round(100 * attr(pca_after, "percentVar"))

p2 <- ggplot(pca_after, aes(PC1, PC2, color=con, shape=batch)) +
  geom_point(size=3) +
  xlab(paste0("PC1 (", percentVar2[1], "%)")) +
  ylab(paste0("PC2 (", percentVar2[2], "%)")) +
  ggtitle("After batch correction") +
  theme_bw()

p1 + p2

# PDF ファイルを開く
pdf("output/PCA_before_after_batch_correction_D0_D14.pdf", width = 10, height = 5)

# 2つのプロットを横に並べて描画
grid.arrange(p1, p2, ncol = 2)

# PDF を閉じる
dev.off()


##create MA plot
out.pdfname <- "output/plotMA_D0_D14.pdf"
pdf(out.pdfname,width = 5, height = 5)
plotMA(res1, alpha = 0.01)
dev.off()


## res1 をデータフレーム化して gene symbol を列にする
res1_df <- as.data.frame(res1) %>%
  rownames_to_column("Symbol.bat")

## オルソログ表とマージ（共通 1:1 オルソログだけに限定）
res1_ortho <- res1_df %>%
  inner_join(orthologs, by = "Symbol.bat") %>%
  drop_na(Symbol.hamster, Symbol.human)   # 必要なら

## EnhancedVolcano 用に、行名を human symbol（or ortholog ID）にする
rownames(res1_ortho) <- res1_ortho$Symbol.human

## EnhancedVolcano が必要とする列だけに絞る（任意だけどスッキリ）
res1_ortho_for_volcano <- res1_ortho %>%
  dplyr::select(log2FoldChange, lfcSE, stat, pvalue, padj)


##create volcano plot
out.pdfname <- "output/volcano_D0_D14.pdf"
pdf(out.pdfname,width = 7, height = 5)

FC <- 1
p <- 0.05

keyvals <- rep('grey75', nrow(res1_ortho_for_volcano))
names(keyvals) <- rep('NS', nrow(res1_ortho_for_volcano))

keyvals[which(abs(res1_ortho_for_volcano$log2FoldChange) > FC & res1_ortho_for_volcano$padj > p)] <- 'grey50'
names(keyvals)[which(abs(res1_ortho_for_volcano$log2FoldChange) > FC & res1_ortho_for_volcano$padj > p)] <- 'log2FoldChange'

keyvals[which(abs(res1_ortho_for_volcano$log2FoldChange) < FC & res1_ortho_for_volcano$padj < p)] <- 'grey25'
names(keyvals)[which(abs(res1_ortho_for_volcano$log2FoldChange)  < FC & res1_ortho_for_volcano$padj < p)] <- '-Log10P'

keyvals[which(res1_ortho_for_volcano$log2FoldChange < -FC & res1_ortho_for_volcano$padj < p)] <- 'blue2'
names(keyvals)[which(res1_ortho_for_volcano$log2FoldChange  < -FC & res1_ortho_for_volcano$padj < p)] <- 'Signif. down-regulated'

keyvals[which(res1_ortho_for_volcano$log2FoldChange > FC & res1_ortho_for_volcano$padj < p)] <- 'red2'
names(keyvals)[which(res1_ortho_for_volcano$log2FoldChange > FC & res1_ortho_for_volcano$padj < p)] <- 'Signif. up-regulated'

unique(keyvals)
unique(names(keyvals))

EnhancedVolcano(res1_ortho_for_volcano,
                lab = rownames(res1_ortho_for_volcano),
                x = 'log2FoldChange',
                y = 'padj',
                #selectLab = c('DSG2','CALML4','MLEC','PKP2','VIL1','EPCAM','KRT8','FUT8','MUC13','TSPAN8','TBXAS1','GBP6','CLIC3','TACC2','TGM1','CRABP2','MAST4','FASN','ALDH3A1','ACPP','ANXA8L2'),
                xlim = c(-7,7),
                xlab = bquote(~Log[2] ~ 'fold change'),
                ylab = bquote(~-Log[10] ~ italic(P)),
                axisLabSize = 10,
                title = 'D0 vs D14 of bat lung',
                pCutoff = 0.05,
                FCcutoff = 1.0,
                pointSize = 0.3,
                #shape = c(6, 4, 2, 11, 15),
                colCustom = keyvals,
                colAlpha = 4/5,
                #legend = c('NS','Log (base 2) fold-change','P value','P value & Log (base 2) fold-change'),
                legendPosition = 'right',
                legendLabSize = 10,
                legendIconSize = 5,
                #drawConnectors = TRUE,
                #widthConnectors = 0.3,
                #lengthConnectors = unit(0.01, "npc"),
                #colConnectors = 'black',
                #max.overlaps = 15,
                labSize = 3)
dev.off()


## 全遺伝子版（既存）
write.table(res1, file = "output/result_D0_D14_allGenes.txt",
            row.names = TRUE, col.names = TRUE, sep = "\t", quote = FALSE)

## 共通オルソログのみ
write.table(res1_ortho, file = "output/result_D0_D14_orthologsOnly.txt",
            row.names = TRUE, col.names = TRUE, sep = "\t", quote = FALSE)