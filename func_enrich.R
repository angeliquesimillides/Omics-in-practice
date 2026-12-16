#library tidyverse did not work for me so i used R base tools

rna <- read.delim(
  "/scratch/asimillides/rnaseq_protein/DE_Treatment_vs_Control.tsv",
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

prot_raw <- read.delim(
  "/scratch/asimillides/rnaseq_protein/Matrix_log_transf_DrugDMSO_0.3.txt",
  sep = "\t",
  header = TRUE,
  comment.char = "#",
  stringsAsFactors = FALSE,
  check.names = FALSE
)



get_col <- function(df, col_name) {
  if (!col_name %in% names(df)) {
    stop(paste("Missing column:", col_name))
  }
  df[[col_name]]
}

prot <- data.frame(
  protein_group = get_col(prot_raw, "Protein.Group"),
  protein_name = get_col(prot_raw, "Protein.Names"),
  gene_symbol = trimws(get_col(prot_raw, "Genes")),
  protein_description = get_col(prot_raw, "First.Protein.Description"),
  nodrug_1 = as.numeric(get_col(prot_raw, "int_DMSO_1")),
  nodrug_2 = as.numeric(get_col(prot_raw, "int_DMSO_2")),
  nodrug_3 = as.numeric(get_col(prot_raw, "int_DMSO_3")),
  drug_1 = as.numeric(get_col(prot_raw, "int_DMSO_drug_1")),
  drug_2 = as.numeric(get_col(prot_raw, "int_DMSO_drug_2")),
  drug_3 = as.numeric(get_col(prot_raw, "int_DMSO_drug_3")),
  protein_sig_flag = get_col(prot_raw, "Student's T-test Significant DMSO_drug"),
  protein_neglog10p = as.numeric(get_col(prot_raw, "-Log Student's T-test p-value DMSO_drug")),
  protein_q = as.numeric(get_col(prot_raw, "Student's T-test q-value DMSO_drug")),
  protein_log2FC = as.numeric(get_col(prot_raw, "Student's T-test Difference DMSO_drug")),
  protein_t = as.numeric(get_col(prot_raw, "Student's T-test Test statistic DMSO_drug")),
  stringsAsFactors = FALSE
)

prot$protein_p <- 10^(-prot$protein_neglog10p)
print(names(prot))

#4.2 verify contrast mathematically
prot$mean_nodrug <- rowMeans(prot[, c("nodrug_1", "nodrug_2", "nodrug_3")], na.rm = TRUE)
prot$mean_drug <- rowMeans(prot[, c("drug_1", "drug_2", "drug_3")], na.rm = TRUE)
prot$calculated_difference <- prot$mean_drug - prot$mean_nodrug
prot$difference_error <- prot$calculated_difference - prot$protein_log2FC

#Changing the sign so it can compare drug to DMSO
prot$protein_log2FC <- -prot$protein_log2FC
prot$protein_t <- -prot$protein_t
prot$difference_error <- prot$calculated_difference - prot$protein_log2FC

summary(prot$difference_error)

#filter rows where we have large difference errors 
keep <- !is.na(prot$difference_error) & abs(prot$difference_error) < 0.01
prot <- prot[keep, ]
print(paste("Rows kept after contrast check:", nrow(prot)))

stopifnot(max(abs(prot$difference_error), na.rm = TRUE) < 0.01)

#4.3 Flag ambiguous and duplicate mappings

prot$is_ambiguous <- grepl("[;,]", prot$gene_symbol)
prot$is_blank_gene <- is.na(prot$gene_symbol) | prot$gene_symbol == ""

prot_filtered <- prot[!prot$is_ambiguous & !prot$is_blank_gene, ]
gene_counts <- table(prot_filtered$gene_symbol)
prot_filtered$protein_rows_per_gene <- as.integer(gene_counts[prot_filtered$gene_symbol])

prot_one <- prot_filtered[prot_filtered$protein_rows_per_gene == 1, ]

print(c(total = nrow(prot), ambig = sum(prot$is_ambiguous), blank = sum(prot$is_blank_gene), filt = nrow(prot_filtered), one = nrow(prot_one)))


#4.4 prepare RNA and merge: i need to convert ensembl ID to gene symbol
rna2 <- data.frame(
  gene_id = trimws(gsub('"', "", get_col(rna, "gene_id"))),
  baseMean = as.numeric(get_col(rna, "baseMean")),
  rna_log2FC = as.numeric(get_col(rna, "log2FoldChange")),
  rna_padj = as.numeric(get_col(rna, "padj")),
  stringsAsFactors = FALSE
)

# Import GTF annotation
gtf <- read.delim(
  "/scratch/Omics_in_practice/genomes/GRCh38/GRCh38.annotation.gtf",
  header = FALSE,
  sep = "\t",
  comment.char = "#",
  quote = "",
  stringsAsFactors = FALSE
)

# Keep only gene-level annotations
gtf_genes <- gtf[gtf$V3 == "gene", ]

# Extract Ensembl gene IDs (stripping version suffix like .2)
gtf_genes$gene_id <- sub("\\.[0-9]+$", "", sub('.*gene_id "([^"]+)".*', "\\1", gtf_genes$V9))

# Extract gene symbols
gtf_genes$gene_symbol <- sub('.*gene_name "([^"]+)".*', "\\1", gtf_genes$V9)

# Keep relevant columns
gene_map <- unique(gtf_genes[, c("gene_id", "gene_symbol")])
gene_map <- gene_map[!is.na(gene_map$gene_symbol) & gene_map$gene_symbol != "", ]
gene_map <- gene_map[!duplicated(gene_map$gene_id), ]

# Map gene symbols onto rna2 and merge with proteomics
rna_ensg <- sub("\\.[0-9]+$", "", trimws(gsub('"', "", rna2$gene_id)))
rna2$gene_symbol <- gene_map$gene_symbol[match(rna_ensg, gene_map$gene_id)]
rna2 <- rna2[!is.na(rna2$gene_symbol) & rna2$gene_symbol != "", ]

dup <- rna2$gene_symbol[duplicated(rna2$gene_symbol)]
rna_one <- rna2[!rna2$gene_symbol %in% dup, ]
matched <- merge(rna_one, prot_one, by = "gene_symbol", all = FALSE)
print(paste("Matched rows:", nrow(matched)))


#4.5 Classify and report
#load these packages
library(dplyr)
library(readr)
 
alpha <- 0.05
rna_lfc_cut <- 1
protein_lfc_cut <- 0

matched <- matched |>
  mutate(
    rna_sig = !is.na(rna_padj) &
      rna_padj < alpha &
      abs(rna_log2FC) >= rna_lfc_cut,

    protein_sig = !is.na(protein_q) &
      protein_q < alpha &
      abs(protein_log2FC) >= protein_lfc_cut,

    same_direction = sign(rna_log2FC) ==
      sign(protein_log2FC),

    category = case_when(
      rna_sig & protein_sig & same_direction ~ "both, same direction",
      rna_sig & protein_sig & !same_direction ~ "both, opposite direction",
      rna_sig & !protein_sig ~ "RNA only",
      !rna_sig & protein_sig ~ "protein only",
      TRUE ~ "neither"
    )
  )

# Create results directory if it doesn't exist
dir.create("results", showWarnings = FALSE)

# Export matched data
write_tsv(matched, "results/rna_protein_matched.tsv")

# Export category counts
matched |>
  count(category) |>
  write_tsv("results/category_counts.tsv")
print(count(matched, category))


#4.6 Scatterplot and correlation
library(ggplot2)

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

cor.test(matched$rna_log2FC, matched$protein_log2FC, method = 'spearman', exact = FALSE)
cor.test(matched$rna_log2FC, matched$protein_log2FC, method = 'pearson')

ggplot(matched, aes(rna_log2FC, protein_log2FC, colour = category)) +
  geom_hline(yintercept = 0, colour = 'grey75') +
  geom_vline(xintercept = 0, colour = 'grey75') +
  geom_point(alpha = 0.75) +
  labs(x = 'RNA log2 fold change: 8d vs 0h',
       y = 'Protein difference: drug vs DMSO',
       colour = 'Classification') +
  theme_minimal(base_size = 12)

ggsave('figures/rna_protein_scatter.png', width = 7, height = 5.5, dpi = 300)

#4.7 Create lists for online pathway analysis
dir.create("results", showWarnings = FALSE, recursive = TRUE)

rna_up <- rna2 |> filter(rna_padj < .05, rna_log2FC > 0) |> distinct(gene_symbol)
rna_down <- rna2 |> filter(rna_padj < .05, rna_log2FC < 0) |> distinct(gene_symbol)
prot_up <- prot_one |> filter(protein_q < .05, protein_log2FC > 0) |> distinct(gene_symbol)
prot_down <- prot_one |> filter(protein_q < .05, protein_log2FC < 0) |> distinct(gene_symbol)

write_lines(rna_up$gene_symbol, 'results/rna_up.txt')
write_lines(rna_down$gene_symbol, 'results/rna_down.txt')
write_lines(prot_up$gene_symbol, 'results/protein_up.txt')
write_lines(prot_down$gene_symbol, 'results/protein_down.txt')
