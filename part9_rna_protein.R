
library(dplyr)
library(stringr)
library(ggplot2)

# Read GTF annotation (need to change the gene ensembl ids to gene symbols so the dataframes match)
gtf <- read.delim(
  "/scratch/Omics_in_practice/genomes/GRCh38/GRCh38.annotation.gtf",
  comment.char = "#",
  header = FALSE,
  sep = "\t",
  quote = "",
  stringsAsFactors = FALSE
)


#Extract Ensembl gene_id and gene_name (gene symbol) from column V9
genes_gtf <- gtf[gtf$V3 == "gene", ]

gtf_map <- data.frame(
  gene_id = sub("\\..*$", "", str_match(genes_gtf$V9, 'gene_id "([^"]+)"')[, 2]),
  gene_symbol = str_match(genes_gtf$V9, 'gene_name "([^"]+)"')[, 2],
  stringsAsFactors = FALSE
) %>%
  filter(!is.na(gene_id), !is.na(gene_symbol), gene_symbol != "") %>%
  distinct(gene_id, .keep_all = TRUE)

# 2. Map RNA-seq gene_id -> gene_symbol
rna <- read.delim(
  "/scratch/asimillides/rnaseq_protein/DE_Treatment_vs_Control.tsv",
  stringsAsFactors = FALSE
)

rna_mapped <- rna %>%
  mutate(gene_id = sub("\\..*$", "", gsub('"', "", gene_id))) %>%
  left_join(gtf_map, by = "gene_id") %>%
  filter(!is.na(gene_symbol))

# 3. Map Proteomics -> gene_symbol and merge
prot_raw <- read.delim(
  "/scratch/asimillides/rnaseq_protein/Matrix_log_transf_DrugDMSO_0.3.txt",
  comment.char = "#",
  stringsAsFactors = FALSE
)


prot_mapped <- prot_raw %>%
  mutate(
    gene_symbol = trimws(Genes),
    gene_symbol = ifelse(gene_symbol == "", NA, gene_symbol),
    across(starts_with("int_DMSO_"), ~ suppressWarnings(as.numeric(.)))
  ) %>%
  filter(!is.na(gene_symbol)) %>%
  mutate(
    protein_log2FC = rowMeans(across(starts_with("int_DMSO_drug_")), na.rm = TRUE) -
      rowMeans(across(matches("^int_DMSO_[0-9]+$")), na.rm = TRUE)
  )

prot_mapped <- prot_mapped %>%
  filter(!str_detect(gene_symbol, ";")) %>%
  add_count(gene_symbol, name = "n_rows") %>%
  filter(n_rows == 1)

rna_mapped <- rna_mapped %>%
  add_count(gene_symbol, name = "n_rows_rna") %>%
  filter(n_rows_rna == 1)

merged <- inner_join(rna_mapped, prot_mapped, by = "gene_symbol")
write.csv(merged, "merged_results.csv", row.names = FALSE)


# 4. Spearman correlation
 cor.test(
  merged$log2FoldChange,
  merged$protein_log2FC,
  method = "spearman",
  use = "complete.obs"
)


#Visualization
p <- ggplot(merged, aes(x = log2FoldChange, y = protein_log2FC)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm") +
  theme_bw() +
  labs(
    x = "RNA-seq log2FoldChange(K562_8d vs K562_0h)",
    y = "Protein log2FC (DMSO_drug vs. DMSO)"
  )

ggsave("rna_protein_foldchange_plot.png", plot = p, width = 7, height = 5, dpi = 300)


# 1. Number of overlapping genes (unique gene symbols present in both datasets)
overlap_genes <- intersect(
  unique(rna_mapped$gene_symbol),
  unique(prot_mapped$gene_symbol)
)
n_overlap <- length(overlap_genes)
cat("Number of overlapping genes:", n_overlap, "\n")


# 2. Percentage concordance (same direction of change: both > 0 or both < 0)
conc_df <- merged %>%
  filter(!is.na(log2FoldChange), !is.na(protein_log2FC)) %>%
  mutate(
    same_direction = (log2FoldChange > 0 & protein_log2FC > 0) |
      (log2FoldChange < 0 & protein_log2FC < 0)
  )

n_concordant <- sum(conc_df$same_direction)
pct_concordance <- mean(conc_df$same_direction) * 100
cat(
  "Concordant pairs:", n_concordant, "out of", nrow(conc_df),
  sprintf("(%.2f%%)\n", pct_concordance)
)


