rm( list=ls(all=TRUE) ) # clean up R workspace
library("tidyverse")
library("tidyr")


setwd("~/Desktop/PJ4_Bat_experimental_infection/BarPlot")

dir.create("output_revised", showWarnings = FALSE)
dir.create("output_revised/bat", showWarnings = FALSE)
dir.create("output_revised/hamster", showWarnings = FALSE)


###Bat
species <- "bat"


# bat D0 vs D4 ------------------------------------------------------------


##D0 vs D4
date <- "D0_D4"
count <- read.table(
  paste0("input/", species, "/result_", date, "_orthologsOnly.txt"),
  sep = "\t",
  header = TRUE,
  row.names = 1
)
count <- count %>% mutate(gene.id = rownames(count))

#all genes
all_gene <- count$gene.id
write.table(all_gene, paste0("output_revised/", species, "/all_gene_", species, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)

#upregulate genes
count_upregulate <- count %>%
  filter(padj < 0.05, log2FoldChange > 1)
count_upregulate_list <- count_upregulate$gene.id
write.table(count_upregulate_list, paste0("output_revised/", species, "/", date, "_upregulate_", species, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)


#downregulate genes
count_downregulate <- count %>%
  filter(padj < 0.05, log2FoldChange < -1)
count_downregulate_list <- count_downregulate$gene.id
write.table(count_downregulate_list, paste0("output_revised/", species, "/", date, "_downregulate_", species, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)


# assign(paste0(species, "_", date, "_up"), nrow(count_upregulate))
# assign(paste0(species, "_", date, "_down"), nrow(count_downregulate))

# 結果を保存するリスト（最初に一度だけ作る）
result_counts <- list()

# キー名を作成
key_up   <- paste0(species, "_", date, "_up")
key_down <- paste0(species, "_", date, "_down")

# 行数を保存
result_counts[[key_up]]   <- nrow(count_upregulate)
result_counts[[key_down]] <- nrow(count_downregulate)




# bat D0 vs D14 -----------------------------------------------------------


##D0 vs D14
date <- "D0_D14"
count <- read.table(
  paste0("input/", species, "/result_", date, "_orthologsOnly.txt"),
  sep = "\t",
  header = TRUE,
  row.names = 1
)
count <- count %>% mutate(gene.id = rownames(count))

#all genes
all_gene <- count$gene.id
write.table(all_gene, paste0("output_revised/", species, "/all_gene_", species, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)

#upregulate genes
count_upregulate <- count %>%
  filter(padj < 0.05, log2FoldChange > 1)
count_upregulate_list <- count_upregulate$gene.id
write.table(count_upregulate_list, paste0("output_revised/", species, "/", date, "_upregulate_", species, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)

#downregulate genes
count_downregulate <- count %>%
  filter(padj < 0.05, log2FoldChange < -1)
count_downregulate_list <- count_downregulate$gene.id
write.table(count_downregulate_list, paste0("output_revised/", species, "/", date, "_downregulate_", species, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)


# assign(paste0(species, "_", date, "_up"), nrow(count_upregulate))
# assign(paste0(species, "_", date, "_down"), nrow(count_downregulate))


# キー名を作成
key_up   <- paste0(species, "_", date, "_up")
key_down <- paste0(species, "_", date, "_down")

# 行数を保存
result_counts[[key_up]]   <- nrow(count_upregulate)
result_counts[[key_down]] <- nrow(count_downregulate)




# hamster D0 vs D4 ------------------------------------------------------------
###hamster
species <- "hamster"

##D0 vs D4
date <- "D0_D4"
count <- read.table(
  paste0("input/", species, "/result_", date, "_orthologsOnly.txt"),
  sep = "\t",
  header = TRUE,
  row.names = 1
)
count <- count %>% mutate(gene.id = rownames(count))

#all genes
all_gene <- count$gene.id
write.table(all_gene, paste0("output_revised/", species, "/all_gene_", species, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)

#upregulate genes
count_upregulate <- count %>%
  filter(padj < 0.05, log2FoldChange > 1)
count_upregulate_list <- count_upregulate$gene.id
write.table(count_upregulate_list, paste0("output_revised/", species, "/", date, "_upregulate_", species, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)


#downregulate genes
count_downregulate <- count %>%
  filter(padj < 0.05, log2FoldChange < -1)
count_downregulate_list <- count_downregulate$gene.id
write.table(count_downregulate_list, paste0("output_revised/", species, "/", date, "_downregulate_", species, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)


# assign(paste0(species, "_", date, "_up"), nrow(count_upregulate))
# assign(paste0(species, "_", date, "_down"), nrow(count_downregulate))



# キー名を作成
key_up   <- paste0(species, "_", date, "_up")
key_down <- paste0(species, "_", date, "_down")

# 行数を保存
result_counts[[key_up]]   <- nrow(count_upregulate)
result_counts[[key_down]] <- nrow(count_downregulate)




# hamster D0 vs D14 -----------------------------------------------------------


##D0 vs D14
date <- "D0_D14"
count <- read.table(
  paste0("input/", species, "/result_", date, "_orthologsOnly.txt"),
  sep = "\t",
  header = TRUE,
  row.names = 1
)
count <- count %>% mutate(gene.id = rownames(count))

#all genes
all_gene <- count$gene.id
write.table(all_gene, paste0("output_revised/", species, "/all_gene_", species, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)

#upregulate genes
count_upregulate <- count %>%
  filter(padj < 0.05, log2FoldChange > 1)
count_upregulate_list <- count_upregulate$gene.id
write.table(count_upregulate_list, paste0("output_revised/", species, "/", date, "_upregulate_", species, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)

#downregulate genes
count_downregulate <- count %>%
  filter(padj < 0.05, log2FoldChange < -1)
count_downregulate_list <- count_downregulate$gene.id
write.table(count_downregulate_list, paste0("output_revised/", species, "/", date, "_downregulate_", species, ".txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)


# assign(paste0(species, "_", date, "_up"), nrow(count_upregulate))
# assign(paste0(species, "_", date, "_down"), nrow(count_downregulate))


# キー名を作成
key_up   <- paste0(species, "_", date, "_up")
key_down <- paste0(species, "_", date, "_down")

# 行数を保存
result_counts[[key_up]]   <- nrow(count_upregulate)
result_counts[[key_down]] <- nrow(count_downregulate)




# Create table for Barplot ------------------------------------------------


barplot_table <- names(result_counts) %>%
  # data.frame 作成
  data.frame(group = ., stringsAsFactors = FALSE) %>%
  # num 列追加
  mutate(num = unlist(result_counts[group])) %>%
  # type 列追加
  mutate(type = ifelse(grepl("up$", group), "upregulate",
                       ifelse(grepl("down$", group), "downregulate", NA))) %>%
  # group 列の "_up" / "_down" を削除
  mutate(group = sub("(_up|_down)$", "", group)) %>%
  # xpos 列追加（group ごとに番号振り）
  mutate(xpos = match(group, unique(group)))



# Bar plot creation -------------------------------------------------------



g <- barplot_table %>%
  ggplot(
    aes(
      x = xpos,
      y = num,
      fill = type
    )) +
  geom_rect(aes(
    xmin = xpos - .5,
    xmax = xpos + .5,
    ymin = 0,  # 追加
    ymax = num,  # 追加
    fill = group
  ),
  alpha = .0
  ) +
  geom_col(
    position = position_dodge(.5),
    width = .5
  ) +
  scale_fill_manual(
    values = c(
      'red',  # up-regulate
      'blue',
      'green',  # additional color 1
      'orange',  # additional color 2
      'purple',  # additional color 3
      'yellow'  # additional color 4
      # down-regulate
    ),
    breaks = c(
      'upregulate',
      'downregulate'
    )
  ) +
  scale_x_continuous(
    breaks = unique(barplot_table$xpos),
    labels = unique(barplot_table$group),
    expand = c(0, 0)
  ) +
  ylab('number of DEGs') +
  theme_light() +
  theme(
    legend.position = 'top',
    legend.title = element_blank(),
    legend.spacing.x = unit(1, 'mm'),
    axis.title.x = element_blank()
  )

pdf("output_revised/number_of_DEGs.pdf",width = 5, height = 5)
plot(g)
dev.off()

