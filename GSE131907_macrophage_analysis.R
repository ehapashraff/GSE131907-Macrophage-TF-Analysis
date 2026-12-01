# GSE131907 lung adenocarcinoma macrophage reanalysis
# Ehap Ashraf Ahmed Awad
# Consolidated, rerunnable version of the analysis developed in RStudio.
# All sample comparisons use published cell annotations and paired patients.
# Set the working directory to the folder containing the three GEO files.
# This script writes analysis outputs to results/ and large BPCells data to disk.
#
# Required packages: Matrix, BPCells, Seurat (v5), DESeq2, decoupleR, ggplot2.
# Install missing packages before running. This script does not update packages.
# Sources:
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907
# https://doi.org/10.1038/s41467-020-16164-1
# https://satijalab.org/seurat/reference/aggregateexpression
# https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html
# https://saezlab.github.io/decoupleR/articles/tf_bk.html
# https://zenodo.org/records/8192729

required <- c("Matrix", "BPCells", "Seurat", "DESeq2", "decoupleR", "ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) stop("Install these packages first: ", paste(missing, collapse = ", "))

library(Matrix)
library(BPCells)
library(Seurat)
library(DESeq2)
library(decoupleR)
library(ggplot2)

dir.create("results", showWarnings = FALSE)
set.seed(123)
raw_file <- "GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz"
annotation_file <- "GSE131907_Lung_Cancer_cell_annotation.txt.gz"
series_file <- "GSE131907_series_matrix.txt.gz"

# 1. Import the raw matrix and save a BPCells copy.
# The deposited RDS used in this analysis was a doubly gzip-compressed data.frame.
# Loading it initially can use substantial memory, even with BPCells installed.
# An existing counts_bpcells/ directory allows this expensive step to be skipped.
read_count_rds <- function(path) {
  con <- gzfile(path, open = "rb")
  header <- readBin(con, what = "raw", n = 2)
  close(con)
  nested_gzip <- identical(header, as.raw(c(0x1f, 0x8b)))
  con <- gzfile(path, open = "rb")
  if (nested_gzip) con <- gzcon(con)
  on.exit(close(con))
  readRDS(con)
}

if (!dir.exists("counts_bpcells")) {
  raw_counts <- read_count_rds(raw_file)
  stopifnot(nrow(raw_counts) > 0, ncol(raw_counts) > 0)
  dir.create("counts_parts", showWarnings = FALSE)
  starts <- seq.int(1L, ncol(raw_counts), by = 200L)
  parts <- vector("list", length(starts))

  for (i in seq_along(starts)) {
    columns <- starts[i]:min(starts[i] + 199L, ncol(raw_counts))
    block <- as(Matrix(as.matrix(raw_counts[, columns, drop = FALSE]), sparse = TRUE), "dgCMatrix")
    stopifnot(
      all(is.finite(block@x)),
      all(block@x >= 0),
      all(block@x == round(block@x)),
      all(block@x <= 4294967295)
    )
    path <- file.path("counts_parts", paste0("part_", i))
    # Convert the validated whole-number counts for efficient compression.
    block_disk <- BPCells::convert_matrix_type(block, "uint32")
    if (!dir.exists(path)) BPCells::write_matrix_dir(block_disk, dir = path)
    parts[[i]] <- BPCells::open_matrix_dir(path)
    stopifnot(
      identical(dim(parts[[i]]), dim(block)),
      identical(colnames(parts[[i]]), colnames(block)),
      identical(rownames(parts[[i]]), rownames(block)),
      isTRUE(all.equal(as.numeric(colSums(parts[[i]])), as.numeric(colSums(block))))
    )
    rm(block, block_disk)
    gc()
    if (i %% 50L == 0L) message(i, "/", length(starts))
  }

  rm(raw_counts)
  gc()
  combined <- do.call(cbind, parts)
  BPCells::write_matrix_dir(combined, dir = "counts_bpcells")
  rm(combined, parts)
  gc()
}

counts <- BPCells::open_matrix_dir("counts_bpcells")
print(dim(counts))

# 2. Align cell annotations with the count columns.
meta <- read.delim(annotation_file, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(!anyDuplicated(meta$Index), !anyDuplicated(colnames(counts)))
cell_order <- match(colnames(counts), meta$Index)
stopifnot(!anyNA(cell_order))
meta <- meta[cell_order, , drop = FALSE]
stopifnot(identical(meta$Index, colnames(counts)))

# 3. Review quality of the already author-filtered cells.
# Retain the deposited filters. No additional thresholds were applied here.
meta$nCount_RNA <- colSums(counts)
meta$nFeature_RNA <- colSums(counts > 0)
mt_genes <- grepl("^MT-", rownames(counts))
stopifnot(any(mt_genes))
meta$percent_mt <- 100 * colSums(counts[mt_genes, , drop = FALSE]) / pmax(meta$nCount_RNA, 1)
print(summary(meta[, c("nCount_RNA", "nFeature_RNA", "percent_mt")]))
write.csv(meta, "results/cell_metadata_with_QC.csv", row.names = FALSE)

qc_meta <- subset(meta, Sample_Origin %in% c("tLung", "nLung"))
qc_long <- rbind(
  data.frame(Sample = qc_meta$Sample, Metric = "UMIs (log10)", Value = log10(qc_meta$nCount_RNA)),
  data.frame(Sample = qc_meta$Sample, Metric = "Detected genes (log10)", Value = log10(qc_meta$nFeature_RNA)),
  data.frame(Sample = qc_meta$Sample, Metric = "Mitochondrial counts (%)", Value = qc_meta$percent_mt)
)
p_qc <- ggplot(qc_long, aes(Sample, Value)) +
  geom_boxplot(outlier.shape = NA) +
  facet_wrap(~Metric, scales = "free_y", ncol = 1) +
  labs(x = NULL, y = NULL, title = "Quality review of published cells") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

# Save charts at readable dimensions to avoid clipped RStudio preview titles.
save_plot <- function(plot, stem, width = 10, height = 6) {
  print(plot)
  ggsave(file.path("results", paste0(stem, ".png")), plot,
         width = width, height = height, dpi = 300, bg = "white")
  ggsave(file.path("results", paste0(stem, ".pdf")), plot,
         width = width, height = height, device = grDevices::cairo_pdf)
}
save_plot(p_qc, "QC_by_sample", 12, 9)

# 4. Read sample-level patient IDs from the GEO Series Matrix.
read_sample_metadata <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  values <- function(line) {
    fields <- strsplit(line, "\t", fixed = TRUE)[[1]][-1]
    gsub('^"|"$', "", fields)
  }
  titles <- lines[startsWith(lines, "!Sample_title\t")]
  characteristics <- lines[startsWith(lines, "!Sample_characteristics_ch1\t")]
  patient_line <- characteristics[grepl("patient id:", characteristics, fixed = TRUE)]
  tissue_line <- characteristics[grepl("tissue origin abbrevation:", characteristics, fixed = TRUE)]
  stopifnot(length(titles) == 1, length(patient_line) == 1, length(tissue_line) == 1)
  data.frame(
    Sample = values(titles),
    patient_id = sub("^patient id: *", "", values(patient_line)),
    origin = sub("^tissue origin abbrevation: *", "", values(tissue_line)),
    stringsAsFactors = FALSE
  )
}
sample_info <- read_sample_metadata(series_file)
lung_samples <- subset(sample_info, origin %in% c("nLung", "tLung"))
patient_table <- with(lung_samples, table(patient_id, origin))
paired_patients <- rownames(patient_table)[apply(patient_table == 1, 1, all)]
paired_info <- lung_samples[lung_samples$patient_id %in% paired_patients, ]
stopifnot(length(paired_patients) == 10L, nrow(paired_info) == 20L)
write.csv(sample_info, "results/sample_metadata_GEO.csv", row.names = FALSE)

# 5. Select macrophages using the published subtype labels.
mac_meta <- subset(meta,
  Sample %in% paired_info$Sample &
    Cell_subtype %in% c("Alveolar Mac", "mo-Mac", "Pleural Mac")
)
mac_counts <- counts[, match(mac_meta$Index, colnames(counts)), drop = FALSE]
rownames(mac_meta) <- mac_meta$Index
stopifnot(identical(colnames(mac_counts), rownames(mac_meta)))
print(dim(mac_counts))
print(table(mac_meta$Sample))
subtype_counts <- with(mac_meta, table(Sample, Cell_subtype))
write.csv(as.data.frame.matrix(subtype_counts), "results/macrophage_subtype_counts.csv")

options(Seurat.object.assay.version = "v5")
mac <- CreateSeuratObject(counts = mac_counts, meta.data = mac_meta)

# 6. Pseudobulk with Seurat. Each column is one sample.
pb_counts <- AggregateExpression(mac, assays = "RNA", group.by = "Sample", return.seurat = FALSE)$RNA

make_sample_meta <- function(pb) {
  sample_names <- gsub("-", "_", colnames(pb), fixed = TRUE)
  position <- match(sample_names, sample_info$Sample)
  stopifnot(!anyNA(position))
  out <- data.frame(
    row.names = colnames(pb),
    patient_id = factor(sample_info$patient_id[position]),
    tissue = factor(ifelse(sample_info$origin[position] == "tLung", "tumor", "non_tumor"),
                    levels = c("non_tumor", "tumor"))
  )
  stopifnot(all(with(out, table(patient_id, tissue)) == 1))
  out
}
sample_meta <- make_sample_meta(pb_counts)

# One reusable function applies the same DESeq2 procedure to all comparisons.
run_paired_deseq <- function(pb, metadata) {
  stopifnot(identical(colnames(pb), rownames(metadata)))
  input <- as.matrix(pb)
  stopifnot(all(is.finite(input)), all(input >= 0), all(input == round(input)))
  dds <- DESeqDataSetFromMatrix(input, droplevels(metadata), ~ patient_id + tissue)
  dds <- dds[rowSums(DESeq2::counts(dds)) >= 10, ]
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("tissue", "tumor", "non_tumor"), alpha = 0.05)
  print(summary(res))
  list(dds = dds, res = res)
}
all_fit <- run_paired_deseq(pb_counts, sample_meta)
dds <- all_fit$dds
res <- all_fit$res
write.csv(as.data.frame(res), "results/DE_all_macrophages_10pairs.csv")

# 7. PCA is descriptive and still includes patient-associated variation.
vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = c("tissue", "patient_id"), returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))
p_pca <- ggplot(pca_data, aes(PC1, PC2, color = tissue)) +
  geom_line(aes(group = patient_id), color = "grey75") +
  geom_point(size = 3) +
  geom_text(aes(label = patient_id), vjust = -0.7, size = 3, show.legend = FALSE) +
  scale_color_manual(values = c(non_tumor = "#D9534F", tumor = "#159BB0")) +
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  labs(x = paste0("PC1 (", percent_var[1], "%)"),
       y = paste0("PC2 (", percent_var[2], "%)"), color = "Tissue",
       title = "Macrophage pseudobulk PCA") + theme_classic(base_size = 13)
save_plot(p_pca, "PCA_all_macrophages", 10, 7)

# 8. CollecTRI published network snapshot. Avoid the failing OmniPath accessor.
network_file <- "CollecTRI_regulons.csv"
if (!file.exists(network_file)) {
  options(timeout = max(300, getOption("timeout")))
  download.file(
    "https://zenodo.org/records/8192729/files/CollecTRI_regulons.csv?download=1",
    destfile = network_file, mode = "wb"
  )
}
network_raw <- read.csv(network_file, stringsAsFactors = FALSE)
stopifnot(all(c("source", "target", "weight") %in% names(network_raw)))
net <- network_raw[, c("source", "target", "weight")]
names(net)[3] <- "mor"
stopifnot(!anyNA(net), all(net$mor %in% c(-1, 1)))
writeLines(c(
  "CollecTRI network snapshot",
  "https://zenodo.org/records/8192729/files/CollecTRI_regulons.csv?download=1",
  paste("Local MD5", unname(tools::md5sum(network_file)))
), "results/network_provenance.txt")

infer_tf <- function(res, label) {
  res_df <- as.data.frame(res)
  input <- as.matrix(res_df[is.finite(res_df$stat), "stat", drop = FALSE])
  colnames(input) <- label
  overlap <- length(intersect(rownames(input), net$target))
  message("Measured CollecTRI target genes: ", overlap)
  stopifnot(overlap >= 5, !anyDuplicated(rownames(input)))
  out <- decoupleR::run_ulm(
    mat = input, network = net,
    .source = "source", .target = "target", .mor = "mor", minsize = 5
  )
  out$padj <- p.adjust(out$p_value, method = "BH")
  out[order(out$padj), ]
}
tf_results <- infer_tf(res, "tumor_vs_non_tumor")
print(tf_results, n = 15, width = Inf)
write.csv(tf_results, "results/TF_all_macrophages_10pairs.csv", row.names = FALSE)

plot_tf_bars <- function(result, title, subtitle) {
  significant <- subset(result, padj < 0.05)
  higher <- subset(significant, score > 0)
  lower <- subset(significant, score < 0)
  selected <- rbind(head(higher[order(-higher$score), ], 10), head(lower[order(lower$score), ], 10))
  stopifnot(nrow(selected) > 0)
  selected$Direction <- ifelse(selected$score > 0, "Higher in tumor", "Lower in tumor")
  ggplot(selected, aes(reorder(source, score), score, fill = Direction)) +
    geom_col(width = 0.75) + geom_hline(yintercept = 0, color = "grey40") + coord_flip() +
    scale_fill_manual(values = c("Higher in tumor" = "#D9534F", "Lower in tumor" = "#2878B5")) +
    labs(title = title, subtitle = subtitle, x = NULL, y = "ULM score", fill = NULL) +
    theme_classic(base_size = 13) + theme(legend.position = "bottom")
}
p_all_tf <- plot_tf_bars(tf_results, "Inferred TF activity in macrophages", "10 paired patients; BH FDR < 0.05")
save_plot(p_all_tf, "TF_all_macrophages_10pairs", 10, 8)

# 9. Describe subtype composition in each sample.
composition <- as.data.frame(prop.table(subtype_counts, margin = 1))
names(composition) <- c("Sample", "Subtype", "Proportion")
p_composition <- ggplot(composition, aes(Sample, Proportion, fill = Subtype)) +
  geom_col() + scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("Alveolar Mac" = "#F8766D", "mo-Mac" = "#00BA38", "Pleural Mac" = "#619CFF")) +
  labs(x = NULL, y = "Percentage of macrophages", fill = "Macrophage subtype") +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1), legend.position = "bottom")
save_plot(p_composition, "Macrophage_composition", 12, 7)

# 10. Subtype analysis. Thresholds of 30 and 50 are exploratory choices.
mo_sample_counts <- table(factor(subset(mac_meta, Cell_subtype == "mo-Mac")$Sample,
                                 levels = paired_info$Sample))
eligible_samples <- names(mo_sample_counts)[mo_sample_counts >= 30]
eligible_info <- paired_info[paired_info$Sample %in% eligible_samples, ]
eligible_pairs <- with(eligible_info, table(patient_id, origin))
mo_patients <- rownames(eligible_pairs)[apply(eligible_pairs == 1, 1, all)]
mo_samples <- paired_info$Sample[paired_info$patient_id %in% mo_patients]
stopifnot(length(mo_patients) == 7)
mo_meta <- subset(mac_meta, Cell_subtype == "mo-Mac" & Sample %in% mo_samples)
mo <- subset(mac, cells = mo_meta$Index)
mo_pb <- AggregateExpression(mo, assays = "RNA", group.by = "Sample", return.seurat = FALSE)$RNA
mo_sample_meta <- make_sample_meta(mo_pb)
mo_fit <- run_paired_deseq(mo_pb, mo_sample_meta)
mo_dds <- mo_fit$dds
mo_res <- mo_fit$res
mo_tf_results <- infer_tf(mo_res, "moMac_tumor_vs_non_tumor")
write.csv(as.data.frame(mo_res), "results/DE_moMac_7pairs.csv")
write.csv(mo_tf_results, "results/TF_moMac_7pairs.csv", row.names = FALSE)
p_mo <- plot_tf_bars(mo_tf_results, "Inferred TF activity in mo-Mac", "Tumor vs non-tumor; 7 paired patients; BH FDR < 0.05")
save_plot(p_mo, "TF_moMac_7pairs", 10, 8)

# 11. Compare all macrophages with mo-Mac using the same seven patients.
keep7 <- sample_meta$patient_id %in% mo_patients
matched_fit <- run_paired_deseq(pb_counts[, keep7, drop = FALSE], sample_meta[keep7, , drop = FALSE])
matched_tf <- infer_tf(matched_fit$res, "allMac_same_7patients")
write.csv(matched_tf, "results/TF_all_macrophages_same_7patients.csv", row.names = FALSE)
comparison <- merge(
  matched_tf[, c("source", "score", "padj")],
  mo_tf_results[, c("source", "score", "padj")],
  by = "source", suffixes = c("_all_mac", "_mo_mac")
)
write.csv(comparison, "results/TF_comparison_same_7patients.csv", row.names = FALSE)
selected_tf <- c("RELA", "NFKB1", "STAT3", "STAT1", "FOXO3", "BMAL1", "IRF9")
comparison_selected <- comparison[comparison$source %in% selected_tf, ]
print(comparison_selected)
comparison_long <- rbind(
  data.frame(TF = comparison_selected$source, Analysis = "All macrophages", Score = comparison_selected$score_all_mac),
  data.frame(TF = comparison_selected$source, Analysis = "mo-Mac", Score = comparison_selected$score_mo_mac)
)
p_comparison <- ggplot(comparison_long, aes(TF, Score, fill = Analysis)) +
  geom_col(position = "dodge") + geom_hline(yintercept = 0, color = "grey50") +
  scale_fill_manual(values = c("All macrophages" = "#D9534F", "mo-Mac" = "#2878B5")) +
  labs(title = "Selected TF scores in the same seven patients", x = NULL, y = "ULM score", fill = NULL) +
  theme_classic(base_size = 13) + theme(legend.position = "bottom")
save_plot(p_comparison, "TF_same_7patients_comparison", 11, 6)

# 12. Sensitivity at >=50 mo-Mac cells in both samples.
sample_names_mo <- gsub("-", "_", colnames(mo_pb), fixed = TRUE)
cell_counts_mo <- as.integer(table(mo_meta$Sample)[sample_names_mo])
eligible50 <- mo_sample_meta[cell_counts_mo >= 50, , drop = FALSE]
pair_table50 <- with(droplevels(eligible50), table(patient_id, tissue))
patients50 <- rownames(pair_table50)[apply(pair_table50 == 1, 1, all)]
keep50 <- mo_sample_meta$patient_id %in% patients50
stopifnot(length(patients50) == 6)
fit50 <- run_paired_deseq(mo_pb[, keep50, drop = FALSE], mo_sample_meta[keep50, , drop = FALSE])
dds50 <- fit50$dds
tf50 <- infer_tf(fit50$res, "moMac_6pairs_min50")
write.csv(as.data.frame(fit50$res), "results/DE_moMac_6pairs.csv")
write.csv(tf50, "results/TF_moMac_6pairs.csv", row.names = FALSE)
sensitivity <- merge(
  mo_tf_results[, c("source", "score", "padj")], tf50[, c("source", "score", "padj")],
  by = "source", suffixes = c("_7pairs", "_6pairs")
)
write.csv(sensitivity, "results/TF_sensitivity_7_vs_6pairs.csv", row.names = FALSE)

# These four regulators were selected after inspecting the seven-pair results.
selected <- sensitivity[sensitivity$source %in% c("FOXO3", "BMAL1", "STAT1", "IRF9"), ]
print(selected)
sensitivity_long <- rbind(
  data.frame(TF = selected$source, Analysis = "7 pairs\nMinimum 30 cells", Score = selected$score_7pairs, FDR = selected$padj_7pairs),
  data.frame(TF = selected$source, Analysis = "6 pairs\nMinimum 50 cells", Score = selected$score_6pairs, FDR = selected$padj_6pairs)
)
sensitivity_long$TF <- factor(sensitivity_long$TF, levels = c("FOXO3", "BMAL1", "STAT1", "IRF9"))
sensitivity_long$Analysis <- factor(sensitivity_long$Analysis,
  levels = c("7 pairs\nMinimum 30 cells", "6 pairs\nMinimum 50 cells"))
sensitivity_long$Evidence <- factor(ifelse(sensitivity_long$FDR < 0.05, "FDR < 0.05", "FDR >= 0.05"),
                                   levels = c("FDR < 0.05", "FDR >= 0.05"))
p_sensitivity <- ggplot(sensitivity_long, aes(Analysis, Score, group = TF)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey65") +
  geom_line(color = "#34495E", linewidth = 0.8) +
  geom_point(aes(shape = Evidence), color = "#34495E", size = 3.5, stroke = 1.2) +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR >= 0.05" = 1)) +
  facet_wrap(~TF, nrow = 1) +
  labs(title = "Sensitivity of inferred TF activity in mo-Mac",
       subtitle = "The stricter threshold excludes patient P0008", x = NULL, y = "ULM score", shape = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(face = "bold"))
save_plot(p_sensitivity, "TF_sensitivity", 14, 6)

# 13. Save small objects and package versions for reproducibility.
# Keep counts_bpcells/ intact. The checkpoint excludes the full single-cell object.
saveRDS(list(
  pb_counts = pb_counts, sample_meta = sample_meta,
  mo_pb = mo_pb, mo_sample_meta = mo_sample_meta,
  net = net, dds = dds, mo_dds = mo_dds, dds50 = dds50,
  res = res, mo_res = mo_res, tf_results = tf_results,
  mo_tf_results = mo_tf_results, matched_tf = matched_tf,
  comparison = comparison, tf50 = tf50, sensitivity = sensitivity
), "results/analysis_checkpoint.rds")
capture.output(sessionInfo(), file = "results/sessionInfo.txt")

# Interpretation limits:
# ULM scores summarize target-gene patterns for each DE contrast.
# Their BH-adjusted enrichment p-values are distinct from donor-level TF tests.
# Regulons overlap, and activity scores do not establish causal regulation.
# Broad macrophage comparisons include differences in subtype composition.
# Unequal cell numbers affect precision even after library-size normalization.
# Thresholds and highlighted TFs are exploratory. The six-pair subset overlaps
# the seven-pair cohort, and an independent validation cohort was not analyzed.
# Score magnitudes across contrasts are descriptive, with different gene coverage.

message("Analysis outputs saved in results/.")
