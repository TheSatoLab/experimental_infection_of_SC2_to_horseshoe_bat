rm( list=ls(all=TRUE) ) # clean up R workspace
library("tidyverse")
library("DESeq2")
library("ggrepel")
library(ggsignif) 


setwd("~/Desktop/PJ4_Bat_experimental_infection/Heatmap_boxplot_logFC_ISG")



# data setting ------------------------------------------------------------
species_1 <- "bat"
species_2 <- "hamster"
timepoint_1    <- "D4"
timepoint_2    <- "D14"


# input bat data ----------------------------------------------------------
##input the raw matrix of D0, D4, D14
logFC.D4 <- read.table(paste0("input/", species_1, "/result_D0_", timepoint_1, "_orthologsOnly.txt"), 
                              sep = "\t",  header = T, row.names = 1)

logFC.D14 <- read.table(paste0("input/", species_1, "/result_D0_", timepoint_2, "_orthologsOnly.txt"), 
                       sep = "\t",  header = T, row.names = 1)


##merge D4 and D14 data
logFC.bat <- merge(logFC.D4, logFC.D14, by = "Symbol.human")
rownames(logFC.bat) <- logFC.bat$Symbol.human
logFC.bat <- logFC.bat %>% dplyr::select(log2FoldChange.x, log2FoldChange.y)
logFC.bat <- logFC.bat %>%
  dplyr::rename(
    D0_vs_D4  = log2FoldChange.x,
    D0_vs_D14 = log2FoldChange.y
  )
# NA を含む行を削除
logFC.bat <- na.omit(logFC.bat)


# bat data treatment ------------------------------------------------------
###ISG
interest = "ISG"

# 条件に合致する行を抽出
ISG <- read.table("input/core_mammalian_ISG.txt", 
                  sep = "\t",  header = T)
filterd.logFC.bat <- logFC.bat[rownames(logFC.bat) %in% ISG$query, ]

# long型に
filterd.logFC.bat$gene <- rownames(filterd.logFC.bat)
long_filterd.logFC.bat <- gather(filterd.logFC.bat, key = "treatment", value = "value", -gene)
long_filterd.logFC.bat$species <- "bat"

# ttest_bat_D0 <- filtered_Gene.rpm.log2$D0
# ttest_bat_D4 <- filtered_Gene.rpm.log2$D4
# ttest_bat_D14 <- filtered_Gene.rpm.log2$D14




# input hamster data ----------------------------------------------------------
logFC.D4 <- read.table(paste0("input/", species_2, "/result_D0_", timepoint_1, "_orthologsOnly.txt"), 
                       sep = "\t",  header = T, row.names = 1)

logFC.D14 <- read.table(paste0("input/", species_2, "/result_D0_", timepoint_2, "_orthologsOnly.txt"), 
                        sep = "\t",  header = T, row.names = 1)


##merge D4 and D14 data
logFC.ham <- merge(logFC.D4, logFC.D14, by = "Symbol.human")
rownames(logFC.ham) <- logFC.ham$Symbol.human
logFC.ham <- logFC.ham %>% dplyr::select(log2FoldChange.x, log2FoldChange.y)
logFC.ham <- logFC.ham %>%
  dplyr::rename(
    D0_vs_D4  = log2FoldChange.x,
    D0_vs_D14 = log2FoldChange.y
  )
# NA を含む行を削除
logFC.ham <- na.omit(logFC.ham)


# hamster data treatment ------------------------------------------------------
###ISG
interest = "ISG"

# 条件に合致する行を抽出
ISG <- read.table("input/core_mammalian_ISG.txt", 
                  sep = "\t",  header = T)
filterd.logFC.ham <- logFC.ham[rownames(logFC.ham) %in% ISG$query, ]

# long型に
filterd.logFC.ham$gene <- rownames(filterd.logFC.ham)
long_filterd.logFC.ham <- gather(filterd.logFC.ham, key = "treatment", value = "value", -gene)
long_filterd.logFC.ham$species <- "hamster"


# boxplot -----------------------------------------------------------------
## 連結
# 抽出したデータを縦方向に連結して新しいデータフレームを作成
long_filtered_df <- bind_rows(long_filterd.logFC.bat, long_filterd.logFC.ham)


##片方の species にしか存在しない gene に対して NAの行を追加する
long_filtered_df <- long_filtered_df %>% complete(gene, species, treatment, fill = list(value = NA))


# treatment列をfactorとして取り込み、希望する順序でlevelsを設定
long_filtered_df$treatment <- factor(long_filtered_df$treatment, levels = c("D0_vs_D4", "D0_vs_D14"))

title <- paste0(species_1, " vs ", species_2, " for ", interest, " in lung")




# timepoint facet drawing -------------------------------------------------
long_filtered_df <- long_filtered_df %>%
  filter(!is.na(value)) %>%
  mutate(
    # timepoint の順番（左→右）
    treatment = factor(treatment, levels = c("D0_vs_D4", "D0_vs_D14")),
    # facet の順番（左→右 or 上→下）
    species = factor(species, levels = c("hamster", "bat"))
  )


g <- ggplot(long_filtered_df, aes(x = treatment, y = value)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_boxplot(outlier.colour = NA, width = 0.6) +
  geom_jitter(width = 0.12, size = 1, alpha = 1) +
  facet_wrap(~species, nrow = 1) +
  scale_x_discrete(labels = c("D0_vs_D4" = "D4 vs D0",
                              "D0_vs_D14" = "D14 vs D0")) +
  labs(
    title = title,
    x = NULL,
    y = bquote(~log[2] ~ "FC of ISGs")
  ) +
  coord_cartesian(ylim = c(-3.5, 7.5)) +
  theme_classic()
# g + stat_summary(aes(group=1), fun=median, geom="line", linewidth=0.6)

print(g)




# heatmap -----------------------------------------------------------------
# ヒートマップ用の列を作成（例: "bat_D0", "hamster_D0", ...）
long_filtered_df <- long_filtered_df %>% 
  mutate(
    condition = paste(species, treatment, sep = "_")
  )

# condition の表示順を指定
long_filtered_df$condition <- factor(
  long_filtered_df$condition,
  levels = c("hamster_D0_vs_D4","hamster_D0_vs_D14", "bat_D0_vs_D4", 
             "bat_D0_vs_D14")
)

# gene を平均値の大きい順などで並べたい場合（任意）
gene_order <- long_filtered_df %>% 
  group_by(gene) %>% 
  summarise(mean_value = mean(value, na.rm = TRUE)) %>% 
  arrange(desc(mean_value)) %>% 
  pull(gene)

long_filtered_df$gene <- factor(long_filtered_df$gene, levels = gene_order)

# 数値ラベル用に丸めた値を作成
long_filtered_df <- long_filtered_df %>% 
  mutate(label = sprintf("%.1f", value))   # 小数第1位表示

p_heat <- ggplot(long_filtered_df, 
                 aes(x = condition, y = gene, fill = value)) +
  geom_tile(color = "grey60") +
  geom_text(
    aes(label = ifelse(abs(value) >= 1, label, "")),
    size = 2
  ) +   # ← 数値ラベル追加
  scale_fill_gradientn(
    colours = c("navy", "white", "red"),
    #values  = scales::rescale(c(-5, 0, 5)),  # 低・中・高をはっきり
    limits  = c(-8, 8),                      # 下限・上限を揃える
    name    = "log2FC"
  ) +
  labs(
    title = "Bat vs hamster ISG expression in lung",
    x = "Condition (species × day)",
    y = "ISG"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 6)
  )

p_heat


height = 0.2 * length(unique(long_filtered_df$gene))   # 遺伝子数 × 0.25 など

pdf(paste0("output/Heatmap_", species_1, "_vs_", species_2, "_", interest, "_logFC.pdf"),
    width = 7, height = height)   # 遺伝子数が多いなら縦を大きく
print(p_heat)
dev.off()


# Source Data export ------------------------------------------------------

source_data <- long_filtered_df %>%
  dplyr::select(gene, species, treatment, value) %>%
  dplyr::rename(log2FC = value)

write.table(
  source_data,
  file = "output/ISG_log2FC_source_data.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
