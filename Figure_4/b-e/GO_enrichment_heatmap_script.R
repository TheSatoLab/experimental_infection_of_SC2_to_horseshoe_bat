
rm(list=ls(all=TRUE))

library(clusterProfiler)
library(ComplexHeatmap)
library(circlize)
library(tidyverse)
library(stringr)

setwd("~/Desktop/PJ4_Bat_experimental_infection/ClusterProfiler_summarizing_heatmap")

# =========================================================
# Settings  (★ここだけを触る)
# =========================================================
padj_cut <- 0.05            # DEG 抽出 + GO term の最終的な有意性フィルタに使用
lfc_cut  <- 1.0
topN     <- 10              # 各条件で topN term を取って union する
simplify_cutoff <- 0.7      # GO semantic similarity simplify (動けば)
minCount_term   <- 5        # enrich結果の Count（DEGヒット数）足切り
jaccard_cutoff  <- 0.6      # term→genes のJaccardで冗長性を潰す閾値
K_terms         <- 15       # 最終的に残す term の最大数（論文図）

gmt_file <- "input/gmt_files/GO_Biological_Process_2023.gmt"
term2gene <- read.gmt(gmt_file)

# =========================================================
# small logger
# =========================================================
log_n <- function(label, x){
  n <- if (is.null(x)) 0 else length(x)
  message(sprintf("[LOG] %-35s : %d", label, n))
  invisible(n)
}
log_df <- function(label, df){
  n <- if (is.null(df)) 0 else nrow(df)
  message(sprintf("[LOG] %-35s : %d", label, n))
  invisible(n)
}

# =========================================================
# Read ortholog-only DESeq2 results
# =========================================================
read_res <- function(species, tp){
  read.table(
    file.path("input", species, paste0("result_", tp, "_orthologsOnly.txt")),
    sep="\t", header=TRUE, check.names=FALSE, quote=""
  ) %>%
    filter(!is.na(Symbol.human), Symbol.human != "") %>%
    arrange(padj) %>%
    distinct(Symbol.human, .keep_all = TRUE)
}

bat_D4  <- read_res("bat",     "D0_D4")
bat_D14 <- read_res("bat",     "D0_D14")
ham_D4  <- read_res("hamster", "D0_D4")
ham_D14 <- read_res("hamster", "D0_D14")

# =========================================================
# Ortholog-only universe (human symbols)
# =========================================================
universe_human <- sort(unique(c(
  bat_D4$Symbol.human, bat_D14$Symbol.human,
  ham_D4$Symbol.human, ham_D14$Symbol.human
)))
log_n("universe_human", universe_human)

# =========================================================
# DEG extraction
# =========================================================
get_deg <- function(df){
  df %>%
    filter(!is.na(padj), padj < padj_cut,
           !is.na(log2FoldChange),
           abs(log2FoldChange) >= lfc_cut) %>%
    pull(Symbol.human) %>% unique()
}

deg_bat_D4  <- get_deg(bat_D4)
deg_bat_D14 <- get_deg(bat_D14)
deg_ham_D4  <- get_deg(ham_D4)
deg_ham_D14 <- get_deg(ham_D14)

log_n("DEG bat_D4",  deg_bat_D4)
log_n("DEG bat_D14", deg_bat_D14)
log_n("DEG ham_D4",  deg_ham_D4)
log_n("DEG ham_D14", deg_ham_D14)

# log2FC named vectors
fc_bat_D4  <- setNames(bat_D4$log2FoldChange,  bat_D4$Symbol.human)
fc_bat_D14 <- setNames(bat_D14$log2FoldChange, bat_D14$Symbol.human)
fc_ham_D4  <- setNames(ham_D4$log2FoldChange,  ham_D4$Symbol.human)
fc_ham_D14 <- setNames(ham_D14$log2FoldChange, ham_D14$Symbol.human)

# padj named vectors
padj_bat_D4  <- setNames(bat_D4$padj,  bat_D4$Symbol.human)
padj_bat_D14 <- setNames(bat_D14$padj, bat_D14$Symbol.human)
padj_ham_D4  <- setNames(ham_D4$padj,  ham_D4$Symbol.human)
padj_ham_D14 <- setNames(ham_D14$padj, ham_D14$Symbol.human)

# =========================================================
# GO enrichment + (optional) simplify
#   - enrich → Count filter → padj filter → simplify(try)
# =========================================================
do_enrich <- function(genes, label){
  
  if (length(genes) == 0){
    message(sprintf("[LOG] %-35s : genes=0 -> skip", paste0("enrich ", label)))
    return(NULL)
  }
  
  eg <- enricher(
    gene        = genes,
    TERM2GENE   = term2gene,
    universe    = universe_human,
    minGSSize   = 3,
    maxGSSize   = 3000,
    pvalueCutoff= 1,
    qvalueCutoff= 1
  )
  if (is.null(eg) || nrow(as.data.frame(eg)) == 0){
    message(sprintf("[LOG] %-35s : no terms", paste0("enrich raw ", label)))
    return(NULL)
  }
  
  df0 <- as.data.frame(eg)
  log_df(paste0("enrich raw ", label), df0)
  
  df0$Description <- str_split(df0$Description, " \\(GO:", simplify=TRUE)[,1]
  
  df1 <- df0 %>% filter(Count >= minCount_term)
  log_df(paste0("after Count>= ", minCount_term, " ", label), df1)
  
  df2 <- df1 %>% filter(!is.na(p.adjust), p.adjust < padj_cut)
  log_df(paste0("after p.adjust<", padj_cut, " ", label), df2)
  
  if (nrow(df2) == 0){
    message(sprintf("[LOG] %-35s : 0 after filters", paste0("enrich filtered ", label)))
    return(NULL)
  }
  
  eg@result <- df2
  
  message(sprintf("[LOG] simplify SKIP (%s): enricher+GMT is not supported by simplify()", label))
  eg
}


enrich_list <- list(
  bat_D4  = do_enrich(deg_bat_D4,  "bat_D4"),
  bat_D14 = do_enrich(deg_bat_D14, "bat_D14"),
  ham_D4  = do_enrich(deg_ham_D4,  "ham_D4"),
  ham_D14 = do_enrich(deg_ham_D14, "ham_D14")
)

# =========================================================
# pick topN per condition -> union (candidate terms)
# =========================================================
pick_terms <- function(eg){
  if (is.null(eg)) return(character(0))
  as.data.frame(eg) %>%
    arrange(p.adjust) %>%
    head(topN) %>%
    pull(Description)
}

terms_by_cond <- lapply(enrich_list, pick_terms)
for (nm in names(terms_by_cond)){
  log_n(paste0("topN terms ", nm), terms_by_cond[[nm]])
}

GO_terms_candidate <- sort(unique(unlist(terms_by_cond)))
log_n("union(topN) candidate terms", GO_terms_candidate)

if (length(GO_terms_candidate) == 0){
  stop("No GO terms survived filters. Consider relaxing minCount_term / padj_cut / lfc_cut.")
}

# =========================================================
# term stats (freq + min_padj) + strength_by_condition
# =========================================================
get_term_stats <- function(enrich_list, candidate_terms){
  
  all_terms_by_cond <- lapply(enrich_list, function(eg){
    if (is.null(eg)) return(tibble(Description=character(), p.adjust=numeric()))
    as.data.frame(eg) %>% dplyr::select(Description, p.adjust)
  })
  
  freq_tbl <- table(unlist(lapply(all_terms_by_cond, \(d) d$Description)))
  freq_tbl <- freq_tbl[names(freq_tbl) %in% candidate_terms]
  
  minpadj <- sapply(candidate_terms, function(tm){
    vals <- unlist(lapply(all_terms_by_cond, function(d){
      v <- d$p.adjust[d$Description == tm]
      v[is.finite(v)]
    }))
    if (length(vals) == 0) return(Inf)
    min(vals, na.rm=TRUE)
  })
  
  tibble(
    term = candidate_terms,
    freq = as.integer(freq_tbl[term]) %>% replace_na(0L),
    min_padj = minpadj,
    strength = -log10(pmax(min_padj, 1e-300))
  ) %>%
    mutate(score = freq * 10 + strength) %>%
    arrange(desc(score), desc(freq), desc(strength))
}

get_strength_by_cond <- function(eg){
  if (is.null(eg)) return(tibble(Description=character(), strength=numeric()))
  as.data.frame(eg) %>%
    transmute(Description, strength = -log10(pmax(p.adjust, 1e-300)))
}

term_stats <- get_term_stats(enrich_list, GO_terms_candidate)
log_df("term_stats (candidate)", term_stats)

strength_wide <- list(
  bat_D4  = get_strength_by_cond(enrich_list$bat_D4),
  bat_D14 = get_strength_by_cond(enrich_list$bat_D14),
  ham_D4  = get_strength_by_cond(enrich_list$ham_D4),
  ham_D14 = get_strength_by_cond(enrich_list$ham_D14)
) %>%
  purrr::imap(~ dplyr::rename(.x, !!.y := strength)) %>%
  purrr::reduce(~ full_join(.x, .y, by="Description")) %>%
  mutate(across(-Description, ~replace_na(.x, 0)))

# candidate のみに
strength_wide <- strength_wide %>% filter(Description %in% GO_terms_candidate)

term_stats2 <- term_stats %>%
  left_join(strength_wide, by=c("term"="Description")) %>%
  mutate(
    bat_max  = pmax(bat_D4, bat_D14),
    ham_max  = pmax(ham_D4, ham_D14),
    hamD4_vs_bat = ham_D4 - bat_max,
    range_strength = pmax(bat_D4, bat_D14, ham_D4, ham_D14) -
      pmin(bat_D4, bat_D14, ham_D4, ham_D14),
    score2 = strength + 2*range_strength + 2*pmax(0, hamD4_vs_bat)
  ) %>%
  arrange(desc(score2))

log_df("term_stats2 (scored)", term_stats2)

# =========================================================
# score2でまずK_termsにcap（ここでK_termsが必ず効く）
# =========================================================
GO_terms_scored_cap <- term_stats2$term[seq_len(min(K_terms, nrow(term_stats2)))]
log_n(paste0("after score2 cap K_terms=", K_terms), GO_terms_scored_cap)

# =========================================================
# Build term -> genes map (from eg geneID)
# =========================================================
term2genes_from_eg <- function(eg){
  as.data.frame(eg) %>%
    transmute(Description, genes = str_split(geneID, "/", simplify=FALSE)) %>%
    deframe()
}

term_gene_map <- list()
for (eg in enrich_list) {
  if (is.null(eg)) next
  m <- term2genes_from_eg(eg)
  for (tm in base::intersect(names(m), GO_terms_scored_cap)) {
    term_gene_map[[tm]] <- unique(c(term_gene_map[[tm]], m[[tm]]))
  }
}

# 空は除外
term_gene_map <- term_gene_map[lengths(term_gene_map) > 0]
candidate_terms <- base::intersect(GO_terms_scored_cap, names(term_gene_map))
log_n("terms with non-empty gene map", candidate_terms)

# =========================================================
# Jaccard redundancy collapse (final)
# =========================================================
jaccard <- function(a, b){
  a <- unique(a); b <- unique(b)
  if (length(a)==0 && length(b)==0) return(1)
  length(base::intersect(a,b)) / length(base::union(a,b))
}

pri <- term_stats2 %>%
  filter(term %in% candidate_terms) %>%
  arrange(desc(score2)) %>%
  pull(term)
pri <- unique(c(pri, base::setdiff(candidate_terms, pri)))


# --- diagnostic: for each term, best-matching kept candidate and mx ---
pair_mx <- tibble(term = pri) %>%
  rowwise() %>%
  mutate(
    best_other = {
      others <- base::setdiff(pri, term)
      if (length(others) == 0) NA_character_ else {
        sims <- sapply(others, function(k) jaccard(term_gene_map[[term]], term_gene_map[[k]]))
        others[which.max(sims)]
      }
    },
    mx = {
      others <- base::setdiff(pri, term)
      if (length(others) == 0) 0 else {
        sims <- sapply(others, function(k) jaccard(term_gene_map[[term]], term_gene_map[[k]]))
        max(sims, na.rm=TRUE)
      }
    }
  ) %>% ungroup() %>% arrange(desc(mx))

print(pair_mx %>% head(30))



kept <- character(0)
dropped <- tibble(drop=character(), kept_as=character(), jaccard=numeric())

for (tm in pri){
  if (tm %in% kept) next
  if (length(kept)==0){
    kept <- c(kept, tm); next
  }
  sim <- sapply(kept, function(k) jaccard(term_gene_map[[tm]], term_gene_map[[k]]))
  mx <- max(sim, na.rm=TRUE)
  if (mx >= jaccard_cutoff){
    kbest <- kept[which.max(sim)]
    dropped <- add_row(dropped, drop=tm, kept_as=kbest, jaccard=mx)
  } else {
    kept <- c(kept, tm)
  }
}

log_n(paste0("after Jaccard collapse (before cap), cutoff=", jaccard_cutoff), kept)

GO_terms_final <- kept[seq_len(min(K_terms, length(kept)))]
log_n(paste0("FINAL GO_terms_final (cap K_terms=", K_terms, ")"), GO_terms_final)

message("[LOG] dropped terms (top 30 by jaccard):")
print(dropped %>% arrange(desc(jaccard)) %>% head(30))

# term_gene_map も最終termに合わせて絞る
term_gene_map <- term_gene_map[names(term_gene_map) %in% GO_terms_final]


# =========================================================
# GO-term heatmap (LOG付き, Module順固定: Immune -> Structural -> Other)
# =========================================================

library(tidyverse)
library(stringr)
library(ComplexHeatmap)
library(circlize)

# -----------------------------
# Settings (heatmap side)
# -----------------------------
N_genes_per_term <- 30   # 15-25: main向け / 50: supplement向け
DROP_OTHER <- TRUE       # Other を消すか
USE_ZSCORE <- FALSE       # TRUE: gene-wise z / FALSE: log2FCのまま

# -----------------------------
# helpers: logger
# -----------------------------
log_n <- function(label, x){
  n <- if (is.null(x)) 0 else length(x)
  message(sprintf("[LOG] %-45s : %d", label, n))
  invisible(n)
}
log_df <- function(label, df){
  n <- if (is.null(df)) 0 else nrow(df)
  message(sprintf("[LOG] %-45s : %d", label, n))
  invisible(n)
}

# =========================================================
# Module assignment (keyword-based)
#   - term順を "Immune -> Structural -> Other" に固定するために使用
# =========================================================
manual_immune <- c(
  # "T Cell Activation"
)
manual_struct <- c(
  # "Extracellular Matrix Organization"
)

assign_module <- function(term){
  t <- tolower(term)
  
  # ---- manual override first ----
  if (term %in% manual_immune) return("Immune / inflammatory")
  if (term %in% manual_struct) return("Structural / tissue remodeling")
  
  # ---- immune keywords ----
  immune_pat <- paste0(
    "immune|inflamm|cytokine|interleukin|chemokine|interferon|",
    "t cell|b cell|lymphocyte|leukocyte|antigen|mhc|",
    "defense response|response to virus|response to bacterium|",
    "innate|adaptive|complement|nf-kappa|jak-stat"
  )
  
  # ---- structural keywords ----
  struct_pat <- paste0(
    "cili|axoneme|dynein|epithel|extracellular|matrix|ecm|collagen|",
    "adhesion|junction|basement membrane|wound|repair|regeneration|",
    "angiogenesis|vascul|fibro|tgf|mapk|erk"
  )
  
  if (str_detect(t, immune_pat)) return("Immune / inflammatory")
  if (str_detect(t, struct_pat)) return("Structural / tissue remodeling")
  return("Other")
}

message("[LOG] assign_module() ready")

# =========================================================
# padj weight / gene score
# =========================================================
w_padj <- function(p){
  ifelse(is.na(p) | !is.finite(p), 0, pmax(0, -log10(p)))
}

score_gene <- function(g){
  fc <- c(fc_bat_D4[g],  fc_bat_D14[g],  fc_ham_D4[g],  fc_ham_D14[g])
  pj <- c(padj_bat_D4[g], padj_bat_D14[g], padj_ham_D4[g], padj_ham_D14[g])
  
  s <- abs(fc) * w_padj(pj)   # significance-weighted effect
  if (all(is.na(s)) || all(s==0, na.rm=TRUE)) return(0)
  
  s2 <- sort(s[is.finite(s)], decreasing=TRUE)
  mean(head(s2, 2))
}

# =========================================================
# (A) termごとに遺伝子をスコアリングして上位Nに絞る + ログ
# =========================================================

# term_gene_map を最終termに合わせて絞り、GO_terms_final の順に固定
term_gene_map <- term_gene_map[names(term_gene_map) %in% GO_terms_final]
term_gene_map <- term_gene_map[GO_terms_final]  # 順序固定（足りないtermはNULLになり得る）

term_gene_map_top <- list()

message("[LOG] ---- term-wise gene selection ----")
for (tm in names(term_gene_map)){
  
  g <- unique(term_gene_map[[tm]])
  g <- g[!is.na(g) & g != ""]
  
  present <- g %in% names(fc_bat_D4) | g %in% names(fc_bat_D14) |
    g %in% names(fc_ham_D4) | g %in% names(fc_ham_D14)
  
  g <- g[present]
  
  if (length(g) == 0){
    message(sprintf("[LOG] term %-55s : genes_in_set=0 -> kept=0", tm))
    term_gene_map_top[[tm]] <- character(0)
    next
  }
  
  sc <- sapply(g, score_gene)
  sc_pos <- sc[sc > 0]
  
  kept <- character(0)
  if (length(sc_pos) > 0){
    kept <- names(sort(sc_pos, decreasing=TRUE))[1:min(N_genes_per_term, length(sc_pos))]
  }
  
  message(sprintf("[LOG] term %-55s : genes_in_set=%4d  sc>0=%4d  kept=%3d",
                  tm, length(g), length(sc_pos), length(kept)))
  
  term_gene_map_top[[tm]] <- kept
}

term_gene_map_top <- term_gene_map_top[lengths(term_gene_map_top) > 0]
log_n("terms with >=1 selected gene", names(term_gene_map_top))

genes_all <- unique(unlist(term_gene_map_top))
log_n("genes_all (union selected genes)", genes_all)

if (length(genes_all) == 0){
  stop("No genes selected for heatmap. Try relaxing upstream filters or increasing N_genes_per_term.")
}

# =========================================================
# (B) gene × condition matrix
# =========================================================
mat <- cbind(
  "Bat D4"  = fc_bat_D4[genes_all],
  "Bat D14" = fc_bat_D14[genes_all],
  "Ham D4"  = fc_ham_D4[genes_all],
  "Ham D14" = fc_ham_D14[genes_all]
)
rownames(mat) <- genes_all
log_df("mat (genes x 4)", as.data.frame(mat))

# =========================================================
# (C) gene-wise z-score (optional)
# =========================================================
zscore <- function(x){
  m <- mean(x, na.rm=TRUE); s <- sd(x, na.rm=TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  (x - m) / s
}

zmat <- t(apply(mat, 1, zscore))
colnames(zmat) <- colnames(mat)

mat_for_plot <- if (USE_ZSCORE) zmat else mat
log_df(if (USE_ZSCORE) "zmat (gene-wise zscore)" else "mat_for_plot (log2FC)",
       as.data.frame(mat_for_plot))

# =========================================================
# (D) gene -> term, module, term order (Immune -> Structural -> Other)
# =========================================================

# gene -> term（先勝ち：term_gene_map_top の順で割り当て）
row_term <- rep(NA_character_, nrow(mat_for_plot))
names(row_term) <- rownames(mat_for_plot)

for (tm in names(term_gene_map_top)){
  hits <- base::intersect(term_gene_map_top[[tm]], names(row_term))
  row_term[hits] <- tm
}

keep <- !is.na(row_term) & row_term %in% GO_terms_final
mat_for_plot <- mat_for_plot[keep, , drop=FALSE]
row_term <- row_term[keep]
log_n("rows after term assignment", row_term)

# ---- termごとに module を決め、term順を Module優先で作る ----
term_module <- tibble(
  term = GO_terms_final,
  module = vapply(GO_terms_final, assign_module, character(1))
) %>%
  mutate(
    module = factor(
      module,
      levels = c("Immune / inflammatory", "Structural / tissue remodeling", "Other")
    )
  )

message("[LOG] ---- terms per module ----")
print(table(term_module$module))

# Module順 -> term名順（必要ならここを score2順に置き換え可）
term_levels <- term_module %>%
  arrange(module, term) %>%
  pull(term)

# geneごとの module（geneの所属termから決める）
row_module <- vapply(row_term, assign_module, character(1))
row_module <- factor(
  row_module,
  levels = c("Immune / inflammatory", "Structural / tissue remodeling", "Other")
)

row_term_f <- factor(row_term, levels = term_levels)

# split (Module -> Term)
row_split2 <- interaction(row_module, row_term_f, drop=TRUE, sep=" :: ")

# split label（Termのみ表示）
split_levels <- levels(row_split2)
split_labels <- gsub("^.* :: ", "", split_levels)
names(split_labels) <- split_levels

# ---- splitごとの行数ログ ----
message("[LOG] ---- rows per split (Module :: Term) ----")
split_counts <- table(row_split2)
for (lv in names(split_counts)){
  message(sprintf("[LOG] split %-70s : %d", lv, as.integer(split_counts[[lv]])))
}

# ---- Otherを落とす ----
if (DROP_OTHER){
  keep2 <- row_module != "Other"
  mat_for_plot <- mat_for_plot[keep2, , drop=FALSE]
  row_split2   <- droplevels(row_split2[keep2])
  row_module   <- droplevels(row_module[keep2])
  row_term_f   <- droplevels(row_term_f[keep2])
  
  message(sprintf("[LOG] DROP_OTHER=TRUE -> remaining rows: %d", nrow(mat_for_plot)))
  
  message("[LOG] ---- rows per split AFTER DROP_OTHER ----")
  split_counts2 <- table(row_split2)
  for (lv in names(split_counts2)){
    message(sprintf("[LOG] split %-70s : %d", lv, as.integer(split_counts2[[lv]])))
  }
}

# =========================================================
# (E) Row ordering: Module -> Term -> intensity
# =========================================================
ord <- order(
  row_module,
  row_term_f,
  -rowMeans(abs(mat_for_plot), na.rm = TRUE)
)

mat_for_plot <- mat_for_plot[ord, , drop=FALSE]
row_split2   <- droplevels(row_split2[ord])
row_module   <- droplevels(row_module[ord])
row_term_f   <- droplevels(row_term_f[ord])

# =========================================================
# (F) Heatmap draw
# =========================================================
ht <- Heatmap(
  mat_for_plot,
  name = if (USE_ZSCORE) "Z score (log2FC)" else "log2FC",
  col = if (USE_ZSCORE) {
    colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
  } else {
    colorRamp2(c(-5, 0, 5), c("blue", "white", "red"))
  },
  na_col = "grey85",
  show_row_names = FALSE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = row_split2,
  row_title = split_labels[as.character(levels(row_split2))],  # ★安全版
  row_gap = unit(2, "mm"),
  row_title_rot = 0,
  row_title_gp = gpar(fontsize = 9, fontface = "bold"),
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 10),
  column_title = "Ortholog-based GO enrichment summary",
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  heatmap_legend_param = list(at = if (USE_ZSCORE) c(-2, 0, 2) else c(-5, 0, 5)),
  width = unit(50, "mm")
)

ht


source_data <- data.frame(
  Gene = rownames(mat_for_plot),
  Module = as.character(row_module),
  GO_term = as.character(row_term_f),
  mat_for_plot,
  check.names = FALSE
)

write.table(
  source_data,
  file = "output/GO_enrichment_summary_source_data.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


out_pdf <- "output/GO_enrichment_summary_module_term_split_v2.pdf"
pdf(out_pdf, width = 7, height = 12)
draw(ht, heatmap_legend_side = "right")
dev.off()

message(sprintf("[LOG] saved: %s", out_pdf))


# particular GOterm heatmap -----------------------------------------------
# =========================================================
# Gene score for GO-specific heatmaps
#  - emphasize species difference
#  - allow D4 or D14 peak
# =========================================================

score_gene_maxdiff <- function(g){
  fc_bat <- c(fc_bat_D4[g], fc_bat_D14[g])
  fc_ham <- c(fc_ham_D4[g], fc_ham_D14[g])
  if (all(is.na(fc_bat)) || all(is.na(fc_ham))) return(0)
  
  diff_D4  <- fc_bat_D4[g]  - fc_ham_D4[g]
  diff_D14 <- fc_bat_D14[g] - fc_ham_D14[g]
  diffs <- c(diff_D4, diff_D14)
  diffs <- diffs[is.finite(diffs)]
  if (length(diffs) == 0) return(0)
  max(abs(diffs))
}

plot_GO_specific_heatmap <- function(
    term_name,
    topN = 10,
    zscore = FALSE,  # ★デフォルトをFALSE（=log2FCを出す）
    row_order = c("Ham D4", "Ham D14", "Bat D4", "Bat D14")
){
  message("GO-specific heatmap: ", term_name)
  
  genes_term <- term_gene_map[[term_name]]
  if (is.null(genes_term) || length(genes_term) == 0) {
    warning("No genes in term_gene_map for ", term_name)
    return(NULL)
  }
  
  sc <- sapply(genes_term, score_gene_maxdiff)
  sc <- sc[sc > 0]
  if (length(sc) == 0) {
    warning("All scores are zero for ", term_name)
    return(NULL)
  }
  genes_use <- names(sort(sc, decreasing = TRUE))[1:min(topN, length(sc))]
  
  mat_gene_by_cond <- cbind(
    "Bat D4"  = fc_bat_D4[genes_use],
    "Bat D14" = fc_bat_D14[genes_use],
    "Ham D4"  = fc_ham_D4[genes_use],
    "Ham D14" = fc_ham_D14[genes_use]
  )
  rownames(mat_gene_by_cond) <- genes_use
  
  mat_cond_by_gene <- t(mat_gene_by_cond)
  
  row_order <- row_order[row_order %in% rownames(mat_cond_by_gene)]
  mat_cond_by_gene <- mat_cond_by_gene[row_order, , drop = FALSE]
  
  if (zscore) {
    mat_cond_by_gene <- scale(mat_cond_by_gene)
    mat_cond_by_gene[is.na(mat_cond_by_gene)] <- 0
  }
  
  # ★log2FC表示ならレンジを広げるのがおすすめ（必要なら調整）
  col_fun <- if (zscore) {
    colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
  } else {
    colorRamp2(c(-5, 0, 5), c("blue", "white", "red"))
  }
  
  # ---- cell size control (square cells) ----
  cell_size <- unit(5, "mm")  # ★ 1セルの一辺（ここを変えれば全体スケール調整）
  
  # ---- clustering用にNAを処理した行列を作る（表示は元のmatのまま）----
  mat_clust <- mat_cond_by_gene
  
  # ★ NA/Inf を 0 に置換（あるいは行平均などでもOK）
  mat_clust[!is.finite(mat_clust)] <- 0
  
  # ★（任意）列方向にz-scoreして「形」でクラスタ（おすすめ）
  mat_clust <- scale(mat_clust)          # column-wise
  mat_clust[is.na(mat_clust)] <- 0
  
  Heatmap(
    mat_cond_by_gene,                    # ★表示はlog2FCのまま
    name = ifelse(zscore, "Z-score\n(log2FC)", "log2FC"),
    col = col_fun,
    cluster_rows = FALSE,
    
    cluster_columns = TRUE,
    clustering_distance_columns = function(x) {
      # ★xは使わず、NA処理済みの mat_clust から距離を作る
      as.dist(1 - cor(mat_clust, use = "pairwise.complete.obs", method = "pearson"))
    },
    clustering_method_columns = "complete",
    
    show_row_names = TRUE,
    show_column_names = TRUE,
    row_names_gp = gpar(fontsize = 10),
    column_names_gp = gpar(fontsize = 8),
    column_names_rot = 90,
    row_title = term_name,
    row_title_gp = gpar(fontsize = 11, fontface = "bold"),
    width  = cell_size * ncol(mat_cond_by_gene),
    height = cell_size * nrow(mat_cond_by_gene)
  )
  
}

# =========================================================
# Save: termごとにPDFを出力
# =========================================================
TOPN_USE <- 20
Z_USE <- FALSE  # log2FCで出す


# ファイル名に安全なterm名へ変換
safe_term <- function(x){
  x %>%
    str_replace_all("[^A-Za-z0-9]+", "_") %>%  # 英数字以外→_
    str_replace_all("_+", "_") %>%            # __ を1つに
    str_replace_all("^_|_$", "")              # 先頭末尾の_除去
}



# =========================================================
# Custom gene-set: Lung repair / regeneration
#  -> GO_terms_focus に名前を追加して term_gene_map に登録
# =========================================================

# 1) 遺伝子ベクター（human ortholog想定 / 大文字推奨）
# genes_lung_regeneration <- c(
#   # ---- epithelial AT2/AT1 & injury intermediate ----
#   "SFTPC","SFTPA1","SFTPA2","SFTPD","CLDN18","KRT8","KRT19","AGER","PDPN",
#   
#   # ---- basal-like reparative program ----
#   "TP63","KRT5","KRT14","ITGA6","LAMB3","COL17A1",
#   
#   # ---- ECM remodeling / repair ----
#   "COL1A1","COL3A1","COL5A1","FN1","VCAN","LUM","DCN",
#   
#   # ---- vascular repair / angiogenesis ----
#   "EDN1","KDR","FLT1","ANGPT1","TEK","PECAM1","VWF",
#   
#   # ---- macrophage-driven repair / efferocytosis ----
#   "CXCL17","MERTK","AXL","TGFB1","IL10","SPP1",
#   
#   # ---- neuro-epithelial / patterning ----
#   "NRG1","ERBB4","BDNF","SEMA3A","ROBO1",
#   
#   # ---- coagulation / wound scaffold ----
#   "F2RL1","FGG"
# )

genes_lung_regeneration <- c(
  # AT2
  "SFTPC","ABCA3","CLDN18",
  # AT2 proliferation
  "EGFR","AREG","EREG","MKI67",
  # KRT8+ intermediate
  "KRT8","KRT19","CLDN4","ITGA6","LGALS3", 
  # AT1
  "AGER","PDPN","CAV1","HOPX",
  # ECM
  "COL1A1","COL3A1","FN1","LUM",
  # Cilia / differentiation
  "FOXJ1","DNAH5"
)

# 2) term_gene_map に登録（term_gene_map が無ければ作る）
if (!exists("term_gene_map") || is.null(term_gene_map)) term_gene_map <- list()
term_gene_map[["Lung Repair / Regeneration"]] <- unique(toupper(genes_lung_regeneration))

# 3) GO_terms_focus に追加（これで for ループが回る）
GO_terms_focus <- c(
  "Inflammatory Response",
  "Extracellular Matrix Organization",
  "Cilium Movement",
  "Regulation Of Cytokine Production",
  "Positive Regulation Of MAPK Cascade",
  "Regulation Of ERK1 And ERK2 Cascade",
  "Lung Repair / Regeneration"   # ★追加
)



# =========================================================
# Export source data for selected GO-specific heatmaps
# =========================================================

GO_terms_source <- c(
  "Inflammatory Response",
  "Positive Regulation Of MAPK Cascade",
  "Lung Repair / Regeneration"
)

for (tm in GO_terms_source) {
  
  ht_source <- plot_GO_specific_heatmap(
    term_name = tm,
    topN = TOPN_USE,
    zscore = Z_USE
  )
  
  if (is.null(ht_source)) next
  
  # Obtain matrix and actual column order
  ht_drawn <- draw(ht_source)
  mat_source <- ht_source@matrix
  
  mat_source <- mat_source[
    row_order(ht_drawn),
    column_order(ht_drawn),
    drop = FALSE
  ]
  
  # Export source data
  source_data <- data.frame(
    Condition = rownames(mat_source),
    mat_source,
    check.names = FALSE
  )
  
  outfile <- sprintf(
    "output/particular_term/GO_%s_top%d_%s_source_data.txt",
    safe_term(tm),
    TOPN_USE,
    ifelse(Z_USE, "zscore", "log2FC")
  )
  
  write.table(
    source_data,
    file = outfile,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  message("Source data saved: ", outfile)
}


for (tm in GO_terms_focus) {
  
  out_tm <- safe_term(tm)
  outfile <- sprintf("output/particular_term/GO_%s_top%d_%s_rowsCond_colsGene.pdf",
                     out_tm, TOPN_USE, ifelse(Z_USE, "zscore", "log2FC"))
  
  ht <- plot_GO_specific_heatmap(tm, topN = TOPN_USE, zscore = Z_USE)
  if (is.null(ht)) next
  
  n_row <- 4                 # Ham D4, Ham D14, Bat D4, Bat D14
  n_col <- TOPN_USE           # 遺伝子数
  cell_inch <- 5 / 25.4       # 5 mm → inch
  
  pdf(
    outfile,
    width  = n_col * cell_inch + 1.5,  # 余白込み
    height = n_row * cell_inch + 1.5
  )
  draw(ht)
  dev.off()
  message("Saved: ", outfile)
}

