#!/usr/bin/env R
rm(list=ls(all=TRUE))

library(tidyverse)
library(broom)
library(RColorBrewer)
library(pracma)
library(ggplot2)
library(conflicted)
conflict_prefer("count", "dplyr")
conflict_prefer("rename", "dplyr")
conflict_prefer("filter", "dplyr")
conflict_prefer("lag", "dplyr")
conflict_prefer("select", "dplyr")



# setting -----------------------------------------------------------------
date <- "260828"
species <- "bat"


args = commandArgs(trailingOnly=T)

setwd("~/Desktop/PJ4_Bat_experimental_infection/anal_swab_test_revise")

data.name <- paste0("input/",species, "/Weight_all_samples.txt")
data <- read.table(data.name, header=T, sep="\t", quote ="")

data.long <- data %>% gather(key = dpi, value = weight, -virus, -sample) %>% mutate(dpi = gsub("X","", dpi))
data.long <- data.long %>% mutate(dpi = as.numeric(dpi)) %>% filter(!is.na(weight))


g <- ggplot(data.long, aes(x=dpi,y=weight, group=sample, color = virus)) +
  geom_line(stat="identity", alpha = 0.3) +
  stat_summary(aes(group = virus), fun = mean, geom = "line") +
  stat_summary(aes(group = virus), fun = mean, geom = "point") +
  theme_classic() + scale_color_brewer(palette = "Set1") +
  scale_x_continuous(breaks=c(0,7,14,21, 28))

g

pdf.name <- paste0("output/", species, "/Bodyweight_batkeeping_", date, "_", species, ".pdf")
pdf(pdf.name, width = 5, height =2.5)
g
dev.off()


df <- data.long %>%
  dplyr::rename(ID = sample, group = virus) %>%
  arrange(ID, dpi) %>%
  mutate(group = ifelse(group == "Mock", "Mock", "Infected")) %>%
  mutate(group = factor(group, levels = c("Mock", "Infected")))  # 適宜

# 解析に使うdpi集合：両群でデータがあるdpiだけに限定（安全）
dpi_set <- df %>%
  distinct(group, dpi) %>%
  count(dpi) %>%
  filter(n == nlevels(df$group)) %>%  # 両群が存在
  pull(dpi) %>%
  sort()

# 統計量：dpiごとの群平均との差を等重みで平均
stat_equal_visits <- function(dat, dpi_use) {
  m <- dat %>%
    filter(dpi %in% dpi_use) %>%
    group_by(group, dpi) %>%
    summarise(mw = mean(weight), .groups = "drop") %>%
    pivot_wider(names_from = group, values_from = mw)
  
  # dpiごとの差（Infected - Mock）を等重みで平均
  mean(m$Infected - m$Mock, na.rm = TRUE)
}

# observed
real_stat <- stat_equal_visits(df, dpi_set)

# permutation（ID単位）
set.seed(123)
n_perm <- 10000
id_group <- df %>% distinct(ID, group)

perm_stats <- replicate(n_perm, {
  id_map <- id_group %>%
    mutate(group_perm = sample(group)) %>%
    select(ID, group_perm)
  
  df_perm <- df %>%
    select(-group) %>%
    left_join(id_map, by = "ID") %>%
    rename(group = group_perm) %>%
    mutate(group = factor(group, levels = levels(df$group)))
  
  stat_equal_visits(df_perm, dpi_set)
})

p_value <- mean(abs(perm_stats) >= abs(real_stat))

cat("統計量（各dpi等重み平均との差の平均）:", round(real_stat, 3), "\n")
cat("p値（両側）:", p_value, "\n")


perm_df <- data.frame(perm_stats = perm_stats)

# ggplotで描画
g <- ggplot(perm_df, aes(x = perm_stats)) +
  geom_histogram(bins = 20, fill = "lightgray", color = "white") +
  geom_vline(xintercept = real_stat, color = "red") +
  annotate("text", 
           x = max(perm_stats), 
           y = Inf, 
           label = paste0("p = ", signif(p_value, 3)),
           hjust = 1.1, vjust = 1.5,
           size = 5, fontface = "bold") +
  labs(title = "Permutation Null Distribution",
       x = "Mean Difference (Infected - Mock)",
       y = "Count") +
  theme_classic()
g


pdf.name <- paste0("output/", species, "/Bodyweight_batkeeping_", date, "_", species, "_stat_hist.pdf")
pdf(pdf.name, width = 4, height =2.5)
g
dev.off()

