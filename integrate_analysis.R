library(dplyr)
library(corrplot)
library(ggplot2)

# 1. Parse transcript_id -> gene_id directly from GRCh38.annotation.gtf
gtf_lines <- readLines("GRCh38.annotation.gtf")
gtf_lines <- gtf_lines[!grepl("^#", gtf_lines)]
attr_col <- vapply(strsplit(gtf_lines, "\t", fixed = TRUE), function(x) if (length(x) >= 9) x[9] else "", character(1))

has_tx <- grepl('transcript_id "', attr_col, fixed = TRUE) & grepl('gene_id "', attr_col, fixed = TRUE)
attr_sub <- attr_col[has_tx]

tx_raw <- sub('^.*transcript_id "([^"]+)".*$', "\\1", attr_sub)
gn_raw <- sub('^.*gene_id "([^"]+)".*$', "\\1", attr_sub)

tx2gene_df <- tibble(
  TX_clean = sub("\\..*$", "", tx_raw),
  Gene = sub("\\..*$", "", gn_raw)
) %>%
  filter(TX_clean != attr_sub, Gene != attr_sub) %>%
  distinct(TX_clean, Gene)

has_gn_name <- grepl('gene_id "', attr_col, fixed = TRUE) & grepl('gene_name "', attr_col, fixed = TRUE)
attr_nm <- attr_col[has_gn_name]
gn_nm_raw <- sub('^.*gene_id "([^"]+)".*$', "\\1", attr_nm)
nm_raw <- sub('^.*gene_name "([^"]+)".*$', "\\1", attr_nm)

gene_names_df <- tibble(
  Gene = sub("\\..*$", "", gn_nm_raw),
  Gene_Name = nm_raw
) %>%
  filter(Gene != attr_nm, Gene_Name != attr_nm) %>%
  group_by(Gene) %>%
  summarise(Gene_Name = first(Gene_Name), .groups = "drop")


# 2. Expression table: average triplicate K562_0h samples from gene_counts.tsv
meta_path <- "/home/asimillides/projects/brbseq/downstream/metadata/sample_metadata.tsv" # update if named differently
counts_path <- "/home/asimillides/projects/brbseq/downstream/data/gene_counts.tsv"

meta <- read.delim(meta_path, header = TRUE, stringsAsFactors = FALSE)
ctrl_0h_samples <- meta %>%
  filter(condition == "K562_0h") %>%
  pull(sample)

counts_raw <- read.delim(counts_path, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
colnames(counts_raw)[1] <- "Gene_raw"

present_0h <- intersect(ctrl_0h_samples, colnames(counts_raw))

de <- counts_raw %>%
  mutate(
    Gene = gsub('"', "", Gene_raw),
    Gene = sub("\\..*$", "", Gene),
    across(all_of(present_0h), as.numeric)
  ) %>%
  mutate(
    mean_0h = rowMeans(across(all_of(present_0h)), na.rm = TRUE),
    logExpr = log2(mean_0h + 1)
  ) %>%
  filter(!is.na(logExpr)) %>%
  group_by(Gene) %>%
  summarise(
    mean_0h = mean(mean_0h, na.rm = TRUE),
    logExpr = mean(logExpr, na.rm = TRUE),
    .groups = "drop"
  )


# 3. Read transcript-level score files, map to ENSG, and aggregate per gene
read_tx_scores <- function(path, col_name, map_df) {
  read.delim(path, header = FALSE, col.names = c("TX", col_name), stringsAsFactors = FALSE) %>%
    mutate(TX_clean = sub("\\..*$", "", TX)) %>%
    inner_join(map_df, by = "TX_clean") %>%
    group_by(Gene) %>%
    summarise("{col_name}" := mean(.data[[col_name]], na.rm = TRUE), .groups = "drop")
}

tf     <- read_tx_scores("GATA1_gene_scores.tsv",   "GATA1",       tx2gene_df)
k27ac  <- read_tx_scores("H3K27ac_gene_scores.tsv",  "H3K27ac",  tx2gene_df)
k4me3  <- read_tx_scores("H3K4me3_gene_scores.tsv",  "H3K4me3",  tx2gene_df)
k27me3 <- read_tx_scores("H3K27me3_gene_scores.tsv", "H3K27me3", tx2gene_df)


# 4. Merge expression, GATA1 / histone scores, and gene names
data <- de %>%
  left_join(tf, by = "Gene") %>%
  left_join(k27ac, by = "Gene") %>%
  left_join(k4me3, by = "Gene") %>%
  left_join(k27me3, by = "Gene") %>%
  left_join(gene_names_df, by = "Gene")

num_cols <- sapply(data, is.numeric)
data[num_cols][is.na(data[num_cols])] <- 0


# 5. Scatterplot: GATA1 score vs. logExpr
p <- ggplot(data, aes(x = GATA1, y = logExpr)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    title = "GATA1 Score vs. Control Day 0 Expression",
    x = "GATA1 Score",
    y = "log2(mean K562_0h count + 1)"
  ) +
  theme_bw()

ggsave("GATA1_vs_expression.png", plot = p, width = 6, height = 5, dpi = 300)

# 5b. Scatterplots for histone marks vs. expression
plot_mark_vs_expr <- function(df, mark_col, out_file) {
  p_mark <- ggplot(df, aes(x = .data[[mark_col]], y = logExpr)) +
    geom_point(alpha = 0.4) +
    geom_smooth(method = "lm", se = TRUE) +
    labs(
      title = paste0(mark_col, " Score vs. Control Day 0 Expression"),
      x = paste0(mark_col, " Score"),
      y = "log2(mean K562_0h count + 1)"
    ) +
    theme_bw()

  ggsave(out_file, plot = p_mark, width = 6, height = 5, dpi = 300)
}

plot_mark_vs_expr(data, "H3K27ac",  "H3K27ac_vs_expression.png")
plot_mark_vs_expr(data, "H3K4me3",  "H3K4me3_vs_expression.png")
plot_mark_vs_expr(data, "H3K27me3", "H3K27me3_vs_expression.png")


# 6. Spearman correlations with logExpr
print(cor.test(data$GATA1, data$logExpr, method = "spearman"))
print(cor.test(data$H3K27ac, data$logExpr, method = "spearman"))
print(cor.test(data$H3K4me3, data$logExpr, method = "spearman"))
print(cor.test(data$H3K27me3, data$logExpr, method = "spearman"))

# 7. Spearman correlation matrix plot
mat <- data %>%
  select(logExpr, GATA1, H3K27ac, H3K4me3, H3K27me3)

cm <- cor(mat, method = "spearman", use = "complete.obs")

png("GATA1_correlation_matrix.png", width = 700, height = 700, res = 120)
corrplot(cm, method = "color", type = "upper", tl.col = "black", addCoef.col = "black", number.cex = 0.7)
dev.off()

# 8. Multiple linear regression
model <- lm(logExpr ~ GATA1 + H3K27ac + H3K4me3 + H3K27me3, data = data)
print(summary(model))
writeLines(capture.output(summary(model)), "multiple_regression_summary.txt")

coef_df <- as.data.frame(summary(model)$coefficients) %>%
  rownames_to_column(var = "Term")
write.table(coef_df, "multiple_regression_coefficients.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# 9. Save integrated table
write.table(data, "Integrated_table.tsv", sep = "\t", quote = FALSE, row.names = FALSE)




