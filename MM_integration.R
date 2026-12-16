#GOOGLE GEMINI was used to write this code 


#4.1

out_dir <- "."

path_rna   <- "/scratch/asimillides/rnaseq_protein/DE_Treatment_vs_Control.tsv"
path_prot  <- "/scratch/asimillides/rnaseq_protein/Matrix_log_transf_DrugDMSO_0.3.txt"
path_integ <- "/scratch/asimillides/chip_seq_rna_seq/Integrated_table.tsv"

rna_padj_cutoff <- 0.05
prot_q_cutoff   <- 0.05

# 2. HELPER FUNCTIONS
pick_col <- function(df, candidates, required = FALSE) {
  nm <- names(df)
  hit <- candidates[candidates %in% nm]
  if (length(hit) > 0) return(hit[1])
  idx <- match(tolower(candidates), tolower(nm))
  idx <- idx[!is.na(idx)]
  if (length(idx) > 0) return(nm[idx[1]])
  if (required) stop("Missing required column. Tried: ", paste(candidates, collapse = ", "))
  return(NULL)
}

strip_ens_ver <- function(x) {
  sub("\\.[0-9]+$", "", trimws(as.character(x)))
}

get_num <- function(df, col) {
  if (is.null(col)) rep(NA_real_, nrow(df)) else suppressWarnings(as.numeric(df[[col]]))
}

max_na <- function(x) {
  if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
}

first_non_na <- function(x) {
  y <- x[!is.na(x) & nzchar(trimws(x))]
  if (length(y) == 0) NA_character_ else y[1]
}

# 4.3 Standardise direction labels: UP, DOWN, NS, NA, AMBIG
standardise_direction_vec <- function(effect, is_sig, is_measured, is_ambig = FALSE) {
  n           <- length(effect)
  is_measured <- ifelse(is.na(is_measured), FALSE, as.logical(is_measured))
  is_sig      <- ifelse(is.na(is_sig), FALSE, as.logical(is_sig))
  is_ambig    <- ifelse(is.na(is_ambig), FALSE, as.logical(is_ambig))
  eff_num     <- suppressWarnings(as.numeric(effect))

  label <- rep(NA_character_, n)
  label[is_measured] <- "NS"

  pass_sig <- is_measured & is_sig & !is.na(eff_num) & (eff_num != 0)
  label[pass_sig & (eff_num > 0)] <- "UP"
  label[pass_sig & (eff_num < 0)] <- "DOWN"

  label[is_ambig] <- "AMBIG"
  return(label)
}



#RNASEQ Data

rna_raw <- read.delim(
  path_rna, sep = "\t", header = TRUE,
  stringsAsFactors = FALSE, check.names = FALSE
)

rna_clean <- data.frame(
  gene_id          = strip_ens_ver(rna_raw[["gene_id"]]),
  gene_symbol      = rep(NA_character_, nrow(rna_raw)),
  gene_description = rep(NA_character_, nrow(rna_raw)),
  rna_log2FC       = suppressWarnings(as.numeric(rna_raw[["log2FoldChange"]])),
  rna_padj         = suppressWarnings(as.numeric(rna_raw[["padj"]])),
  rna_tested       = TRUE,
  stringsAsFactors = FALSE
)
rna_clean <- rna_clean[!duplicated(rna_clean$gene_id), , drop = FALSE]
rna_clean$rna_significant <- !is.na(rna_clean$rna_padj) & (rna_clean$rna_padj < rna_padj_cutoff)
rna_clean$rna_direction   <- standardise_direction_vec(
  effect      = rna_clean$rna_log2FC,
  is_sig      = rna_clean$rna_significant,
  is_measured = rna_clean$rna_tested,
  is_ambig    = grepl("[;,|/]", rna_clean$gene_id)
)



#Epigenome/TFOI layer 

integ_raw <- read.delim(
  path_integ, sep = "\t", header = TRUE,
  stringsAsFactors = FALSE, check.names = FALSE
)

integ_df <- data.frame(
  gene_id      = strip_ens_ver(integ_raw[["Gene"]]),
  integ_symbol = as.character(integ_raw[["Gene_Name"]]),
  tf_signal    = suppressWarnings(as.numeric(integ_raw[["TF"]])),
  h3k27ac_val  = suppressWarnings(as.numeric(integ_raw[["H3K27ac"]])),
  h3k4me3_val  = suppressWarnings(as.numeric(integ_raw[["H3K4me3"]])),
  h3k27me3_val = suppressWarnings(as.numeric(integ_raw[["H3K27me3"]])),
  stringsAsFactors = FALSE
)

g_list <- split(integ_df, integ_df$gene_id)
integ_clean <- do.call(rbind, lapply(names(g_list), function(gid) {
  sub     <- g_list[[gid]]
  tf_m    <- max_na(sub$tf_signal)
  k4_m    <- max_na(sub$h3k4me3_val)
  k27a_m  <- max_na(sub$h3k27ac_val)
  k27m_m  <- max_na(sub$h3k27me3_val)
  meas    <- any(!is.na(c(tf_m, k4_m, k27a_m, k27m_m)))
  sig     <- any(!is.na(c(tf_m, k4_m, k27a_m, k27m_m)) & c(tf_m, k4_m, k27a_m, k27m_m) > 0)
  act_max <- max_na(c(tf_m, k4_m, k27a_m))

  eff <- if (!is.na(act_max) && act_max > 0) {
    act_max
  } else if (!is.na(k27m_m) && k27m_m > 0) {
    -k27m_m
  } else {
    NA_real_
  }

  amb <- grepl("[;,|/]", gid)

  data.frame(
    gene_id          = gid,
    integ_symbol     = first_non_na(sub$integ_symbol),
    tf_signal        = tf_m,
    h3k27ac_val      = k27a_m,
    h3k4me3_val      = k4_m,
    h3k27me3_val     = k27m_m,
    epi_effect       = eff,
    epi_measured     = meas,
    epi_significant  = sig,
    tfoi_significant = (!is.na(tf_m) && tf_m > 0),
    epi_direction    = standardise_direction_vec(eff, sig, meas, amb),
    tfoi_direction   = standardise_direction_vec(tf_m, !is.na(tf_m) && tf_m > 0, meas, amb),
    epi_rna_class    = if (sig) "Epi_measured" else "No_epi_signal",
    stringsAsFactors = FALSE
  )
}))




#Proteome data
prot_raw <- read.delim(
  path_prot, sep = "\t", header = TRUE,
  stringsAsFactors = FALSE, check.names = FALSE
)

p_eff <- suppressWarnings(as.numeric(prot_raw[["Student's T-test Difference DMSO_drug"]]))
p_q   <- suppressWarnings(as.numeric(prot_raw[["Student's T-test q-value DMSO_drug"]]))

p_sig_flag_raw <- trimws(as.character(prot_raw[["Student's T-test Significant DMSO_drug"]]))
p_sig_flag <- !is.na(p_sig_flag_raw) & (p_sig_flag_raw %in% c("+", "TRUE", "True", "true", "1", "Yes", "YES"))

p_sym_key <- toupper(trimws(as.character(prot_raw[["Genes"]])))
p_grp_id  <- trimws(as.character(prot_raw[["Protein.Group"]]))

keep_p <- !is.na(p_sym_key) & nzchar(p_sym_key)
p_list <- split(data.frame(
  key      = p_sym_key[keep_p],
  grp      = p_grp_id[keep_p],
  eff      = p_eff[keep_p],
  q        = p_q[keep_p],
  sig_flag = p_sig_flag[keep_p],
  stringsAsFactors = FALSE
), p_sym_key[keep_p])

prot_clean <- do.call(rbind, lapply(names(p_list), function(k) {
  sub     <- p_list[[k]]
  sig_vec <- !is.na(sub$eff) & (sub$eff != 0) & (
    (!is.na(sub$q) & sub$q < prot_q_cutoff) | sub$sig_flag
  )
  meas <- any(!is.na(sub$eff))
  sig  <- any(sig_vec)

  if (sig) {
    cand <- sub$eff[sig_vec]
    eff  <- cand[which.max(abs(cand))]
  } else if (meas) {
    cand <- sub$eff[!is.na(sub$eff)]
    eff  <- cand[which.max(abs(cand))]
  } else {
    eff <- NA_real_
  }

  grps    <- unique(sub$grp[!is.na(sub$grp) & nzchar(sub$grp)])
  grp_str <- if (length(grps) == 0) NA_character_ else paste(grps, collapse = ";")
  amb     <- grepl("[;,|/]", k) || grepl("[;,|/]", ifelse(is.na(grp_str), "", grp_str))

  data.frame(
    join_key_sym        = k,
    protein_group       = grp_str,
    protein_effect      = eff,
    protein_measured    = meas,
    protein_significant = sig,
    protein_direction   = standardise_direction_vec(eff, sig, meas, amb),
    stringsAsFactors    = FALSE
  )
}))

#4.2 

ev <- merge(rna_clean, integ_clean, by = "gene_id", all.x = TRUE, sort = FALSE)
ev$gene_symbol  <- ifelse(is.na(ev$gene_symbol) | !nzchar(trimws(ev$gene_symbol)), ev$integ_symbol, ev$gene_symbol)
ev$join_key_sym <- toupper(trimws(ev$gene_symbol))

ev <- merge(ev, prot_clean, by = "join_key_sym", all.x = TRUE, sort = FALSE)

ev$epi_measured        <- ifelse(is.na(ev$epi_measured), FALSE, ev$epi_measured)
ev$epi_significant     <- ifelse(is.na(ev$epi_significant), FALSE, ev$epi_significant)
ev$tfoi_significant    <- ifelse(is.na(ev$tfoi_significant), FALSE, ev$tfoi_significant)
ev$protein_measured    <- ifelse(is.na(ev$protein_measured), FALSE, ev$protein_measured)
ev$protein_significant <- ifelse(is.na(ev$protein_significant), FALSE, ev$protein_significant)
ev$epi_rna_class       <- ifelse(is.na(ev$epi_rna_class), "No_epi_signal", ev$epi_rna_class)

# Section 4.3: Standardise direction labels per layer
epi_ambig  <- grepl("[;,|/]", ifelse(is.na(ev$gene_id), "", ev$gene_id))
rna_ambig  <- grepl("[;,|/]", ifelse(is.na(ev$gene_id), "", ev$gene_id))
prot_ambig <- grepl("[;,|/]", ifelse(is.na(ev$protein_group), "", ev$protein_group))

ev$epi_direction     <- standardise_direction_vec(ev$epi_effect, ev$epi_significant, ev$epi_measured, epi_ambig)
ev$tfoi_direction    <- standardise_direction_vec(ev$tf_signal, ev$tfoi_significant, ev$epi_measured, epi_ambig)
ev$rna_direction     <- standardise_direction_vec(ev$rna_log2FC, ev$rna_significant, ev$rna_tested, rna_ambig)
ev$protein_direction <- standardise_direction_vec(ev$protein_effect, ev$protein_significant, ev$protein_measured, prot_ambig)

# Prior comparison summaries
ev$tfoi_rna_class <- ifelse(
  ev$tfoi_significant & ev$rna_significant, "TFOI_and_DE_RNA",
  ifelse(ev$tfoi_significant & !ev$rna_significant, "TFOI_only",
  ifelse(!ev$tfoi_significant & ev$rna_significant, "DE_RNA_only", "Neither"))
)

ev$rna_protein_class <- ifelse(
  ev$rna_significant & ev$protein_significant, "RNA_and_Protein_sig",
  ifelse(ev$rna_significant & !ev$protein_significant, "RNA_sig_only",
  ifelse(!ev$rna_significant & ev$protein_significant, "Protein_sig_only", "Neither_sig"))
)

# Concordance & discordance across significant layers
n_rows   <- nrow(ev)
has_up   <- rep(FALSE, n_rows)
has_down <- rep(FALSE, n_rows)

for (col_d in c("epi_direction", "rna_direction", "protein_direction")) {
  v        <- ev[[col_d]]
  has_up   <- has_up | (!is.na(v) & v == "UP")
  has_down <- has_down | (!is.na(v) & v == "DOWN")
}

has_amb <- (ev$epi_direction == "AMBIG") |
  (ev$rna_direction == "AMBIG") |
  (ev$protein_direction == "AMBIG")
has_amb[is.na(has_amb)] <- FALSE

is_discordant <- has_up & has_down
is_concordant <- (has_up | has_down) & (!is_discordant)

# Section 4.4: Evidence-pattern classes
ev$evidence_pattern <- rep("Insufficient", n_rows)
for (i in seq_len(n_rows)) {
  if (has_amb[i]) {
    ev$evidence_pattern[i] <- "Insufficient"
  } else if (is_discordant[i]) {
    ev$evidence_pattern[i] <- "Discordant"
  } else if (ev$epi_significant[i] && ev$rna_significant[i] && ev$protein_significant[i] && is_concordant[i]) {
    ev$evidence_pattern[i] <- "TFOI + Epi + RNA + protein concordant"
  } else if ((ev$epi_significant[i] || ev$rna_significant[i]) && !ev$protein_significant[i] &&
             (is.na(ev$protein_direction[i]) || ev$protein_direction[i] == "NS") &&
             (is.na(ev$epi_direction[i]) || ev$epi_direction[i] %in% c("UP", "DOWN", "NS"))) {
    ev$evidence_pattern[i] <- "Epi/TFOI + RNA"
  } else if (ev$rna_significant[i] && ev$protein_significant[i] && !ev$epi_significant[i] &&
             (is.na(ev$epi_direction[i]) || ev$epi_direction[i] == "NS") &&
             (!is.na(ev$rna_direction[i]) && !is.na(ev$protein_direction[i]) &&
              ev$rna_direction[i] == ev$protein_direction[i])) {
    ev$evidence_pattern[i] <- "RNA + protein"
  } else if (ev$rna_significant[i] && !ev$epi_significant[i] && !ev$protein_significant[i]) {
    ev$evidence_pattern[i] <- "RNA only"
  } else if (ev$protein_significant[i] && !ev$rna_significant[i] && !ev$epi_significant[i]) {
    ev$evidence_pattern[i] <- "Protein only"
  }
}


followup_30_genes <- ev[ev$evidence_pattern != "Insufficient", , drop = FALSE]
followup_30_genes <- followup_30_genes[
  order(
    -abs(ifelse(is.na(followup_30_genes$rna_log2FC), 0, followup_30_genes$rna_log2FC)),
    ifelse(is.na(followup_30_genes$rna_padj), 1, followup_30_genes$rna_padj)
  ),
  ,
  drop = FALSE
]
followup_30_genes <- head(followup_30_genes, 30)

desired_cols <- c(
  "gene_id",
  "gene_symbol",
  "evidence_pattern",
  "rna_log2FC",
  "rna_padj",
  "protein_effect",
  "epi_direction",
  "follow_up"
)
present_cols <- intersect(desired_cols, names(followup_30_genes))

followup_30_table <- followup_30_genes[, present_cols, drop = FALSE]
print(followup_30_table, row.names = FALSE)


#load directory

depmap_dir <- "/scratch/asimillides/Omics_integration"
path_effect_file <- file.path(depmap_dir, "CRISPR_(DepMap_Public_26Q3+Score,_Chronos)_subsetted.csv")
path_prob_file   <- file.path(depmap_dir, "CRISPR_Gene_Dependency_subsetted.csv")
out_path_table   <- file.path(if (exists("out_dir")) out_dir else depmap_dir, "cell_lines_candidate_genes_scores.tsv")


# Reads a comma-separated file;
read_dep_csv <- function(path_str) {
  if (!file.exists(path_str)) stop("File not found: ", path_str)
  df <- read.delim(
    path_str, sep = ",", header = TRUE,
    stringsAsFactors = FALSE, check.names = FALSE
  )
#Fallback to tab-delimited if the file only parsed into 1 column
  if (ncol(df) == 1) {
    df <- read.delim(
      path_str, sep = "\t", header = TRUE,
      stringsAsFactors = FALSE, check.names = FALSE
    )
  }
  df
}

# Load both DepMap matrices into memory

eff_mat <- read_dep_csv(path_effect_file)
prb_mat <- read_dep_csv(path_prob_file)


# Maps each target cell line name to its DepMap ModelID ("ACH-...")
cell_lines_map <- data.frame(
  cell_line = c("MOLM13", "HEL", "THP1", "K562", "MV411", "OCIAML3"),
  depmap_id = c("ACH-000362", "ACH-000004", "ACH-000146", "ACH-000551", "ACH-000045", "ACH-000336"),
  stringsAsFactors = FALSE
)

#Unique candidate gene symbols from followup_30_genes
cand_genes <- unique(toupper(trimws(followup_30_genes$gene_symbol)))

#check gene symbols of depmap
eff_syms <- toupper(trimws(sub("\\s*\\([^)]*\\)\\s*$", "", names(eff_mat)[-1])))
prb_syms <- toupper(trimws(sub("\\s*\\([^)]*\\)\\s*$", "", names(prb_mat)[-1])))

# Extract gene effect and dependency probability for each cell line x candidate gene
scores_table <- do.call(rbind, lapply(seq_len(nrow(cell_lines_map)), function(i) {
  r_eff <- which(trimws(as.character(eff_mat[[1]])) == cell_lines_map$depmap_id[i])
  r_prb <- which(trimws(as.character(prb_mat[[1]])) == cell_lines_map$depmap_id[i])
  data.frame(
    cell_line            = cell_lines_map$cell_line[i],
    depmap_id            = cell_lines_map$depmap_id[i],
    candidate_gene       = cand_genes,
    gene_effect_score    = sapply(cand_genes, function(g) {
      c_idx <- which(eff_syms == g)
      if (length(r_eff) && length(c_idx)) suppressWarnings(as.numeric(eff_mat[r_eff[1], c_idx[1] + 1])) else NA_real_
    }),
    gene_dependency_prob = sapply(cand_genes, function(g) {
      c_idx <- which(prb_syms == g)
      if (length(r_prb) && length(c_idx)) suppressWarnings(as.numeric(prb_mat[r_prb[1], c_idx[1] + 1])) else NA_real_
    }),
    stringsAsFactors = FALSE
  )
}))
rownames(scores_table) <- NULL


#preview first 25 rows and write full table to tsv
print(head(scores_table, 25), row.names = FALSE)
write.table(scores_table, out_path_table, sep = "\t", row.names = FALSE, quote = FALSE, na = "")

# Filter to K562 
k562_df <- scores_table[scores_table$cell_line == "K562", ]

# Rank by lowest (most negative) effect score, then highest dependency probability
k562_both <- k562_df[
  order(k562_df$gene_effect_score, -k562_df$gene_dependency_prob, na.last = TRUE),
]

top2_both <- head(k562_both$candidate_gene, 2)
print(top2_both)
print(head(k562_both[, c("candidate_gene", "gene_effect_score", "gene_dependency_prob")], 5), row.names = FALSE)





# Answer to question code 


# Load GATA1 K-562 target genes generated by question.R
gata1_targets <- unique(trimws(readLines("gata1_k562_targets.txt")))
ev$is_gata1_k562 <- ev$join_key_sym %in% gata1_targets

# Counts & proportions across evidence patterns
table(ev$is_gata1_k562, ev$evidence_pattern, useNA = "ifany")
round(prop.table(table(ev$is_gata1_k562, ev$evidence_pattern), 1), 3)

# Median RNA log2FC & protein effect by GATA1 target status
tapply(ev$rna_log2FC, ev$is_gata1_k562, median, na.rm = TRUE)
tapply(ev$protein_effect, ev$is_gata1_k562, median, na.rm = TRUE)

# Spearman correlation between RNA and protein within GATA1 targets
g_sub <- subset(ev, is_gata1_k562 & !is.na(rna_log2FC) & !is.na(protein_effect))
cor.test(g_sub$rna_log2FC, g_sub$protein_effect, method = "spearman")

