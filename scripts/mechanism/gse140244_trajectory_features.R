#!/usr/bin/env Rscript
# Step 0a of the mechanism plan (NOTES.md, 23 October 2026): freeze each gene's activation
# trajectory features from the GSE140244 time course, before any census outcome is linked.
#
# GSE140244: anti-CD3/CD28-stimulated memory CD4 T cells, 0, 2, 4, 8, 12, 24, 48 and 72 h.
# The sample manifest is the frozen 22-donor table used by run_gse140244_target_gating.R, and
# normalisation repeats that script exactly: technical replicates summed per donor x time,
# edgeR TMM, log2 CPM with prior.count 0.5. One addition: filterByExpr on time groups, because
# slopes of barely detected genes are noise.
#
# Loadings for the timing model are within-donor secant slopes (log2 CPM per hour) between
# observed time points, summarised as the donor median. They are model-free; ImpulseDE2 is not
# installed and a fitted curve is not needed for a linear (displacement x slope) model.
#   slope_rest  = (E8 - E0) / 8      primary Rest loading: the early programme up to the first
#                                    atlas time point; avoids the 0-2 h immediate-early spike
#   slope_8     = (E12 - E4) / 8     centred on 8 h
#   slope_48    = (E72 - E24) / 48   centred on 48 h
#   sensitivities, fixed now: rest_0_2, rest_0_4, late_24_48, late_48_72
# Per slope: donor median, donors used, sign consistency (share of donors agreeing with the
# median's sign) and a robust z (median / (1.4826 MAD / sqrt(n))).
#
# Usage (from paper/): Rscript scripts/mechanism/gse140244_trajectory_features.R
# Writes data/mechanism/gse140244_trajectory_features.tsv and _manifest.json

suppressPackageStartupMessages({
  library(edgeR)
  library(jsonlite)
  library(digest)
})

paper <- normalizePath(getwd(), mustWork = TRUE)
counts_path <- file.path(paper, "data/independent_validation/GSE140244",
                         "GSE140244_rnaseq_gene_counts.txt.gz")
metadata_path <- file.path(paper, "data/target_gating/gse140244_paired_donors.tsv")
out_dir <- file.path(paper, "data/mechanism")
out_tsv <- file.path(out_dir, "gse140244_trajectory_features.tsv")
out_json <- file.path(out_dir, "gse140244_trajectory_features_manifest.json")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

metadata <- read.delim(metadata_path, check.names = FALSE, stringsAsFactors = FALSE)
if (length(unique(metadata$Donor_ID)) != 22L) stop("frozen donor manifest changed")
if (anyDuplicated(metadata$ExpressionMatrix_SampleID)) stop("duplicate sample in manifest")
times <- c(0, 2, 4, 8, 12, 24, 48, 72)
if (!all(sort(unique(metadata$Time_point)) == times)) stop("unexpected time points")

raw <- read.delim(gzfile(counts_path), check.names = FALSE, stringsAsFactors = FALSE)
if (!identical(names(raw)[[1]], "GENE_ID")) stop("unexpected count-matrix identifier column")
if (!all(metadata$ExpressionMatrix_SampleID %in% names(raw))) stop("manifest sample missing")
gene_id <- sub("\\..*$", "", raw$GENE_ID)
count_matrix <- as.matrix(raw[, metadata$ExpressionMatrix_SampleID, drop = FALSE])
storage.mode(count_matrix) <- "integer"
if (any(count_matrix < 0L)) stop("negative raw count")
count_matrix <- rowsum(count_matrix, group = gene_id, reorder = FALSE)

groups <- paste(metadata$Donor_ID, metadata$Time_point, sep = "__")
group_levels <- unique(groups)
collapsed <- vapply(group_levels, function(g) {
  cols <- metadata$ExpressionMatrix_SampleID[groups == g]
  rowSums(count_matrix[, cols, drop = FALSE])
}, numeric(nrow(count_matrix)))
rownames(collapsed) <- rownames(count_matrix)
storage.mode(collapsed) <- "integer"
col_donor <- sub("__.*$", "", group_levels)
col_time <- as.numeric(sub("^.*__", "", group_levels))

dge <- DGEList(counts = collapsed)
n_genes_nonzero <- sum(rowSums(collapsed) > 0)
keep <- filterByExpr(dge, group = factor(col_time))
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- normLibSizes(dge, method = "TMM")
log_cpm <- cpm(dge, log = TRUE, prior.count = 0.5)

donors <- sort(unique(col_donor))
value_at <- function(donor, t) {
  j <- which(col_donor == donor & col_time == t)
  if (length(j) == 0L) return(rep(NA_real_, nrow(log_cpm)))
  if (length(j) > 1L) stop("more than one pseudobulk for ", donor, " at ", t, " h")
  log_cpm[, j]
}
secant <- function(t0, t1) {
  m <- vapply(donors, function(d) (value_at(d, t1) - value_at(d, t0)) / (t1 - t0),
              numeric(nrow(log_cpm)))
  m[, colSums(is.na(m)) == 0, drop = FALSE]          # donors observed at both times
}
summarise <- function(m, prefix) {
  med <- apply(m, 1, median)
  mad_ <- apply(m, 1, mad)                            # already scaled by 1.4826
  n <- ncol(m)
  agree <- rowMeans(sign(m) == sign(med))
  out <- data.frame(med, n, agree, med / (mad_ / sqrt(n)))
  names(out) <- paste0(prefix, c("", "_n_donors", "_sign_consistency", "_robust_z"))
  out
}

windows <- list(slope_rest = c(0, 8), slope_8 = c(4, 12), slope_48 = c(24, 72),
                rest_0_2 = c(0, 2), rest_0_4 = c(0, 4),
                late_24_48 = c(24, 48), late_48_72 = c(48, 72))
features <- data.frame(ensg = rownames(log_cpm), stringsAsFactors = FALSE)
for (nm in names(windows)) {
  w <- windows[[nm]]
  features <- cbind(features, summarise(secant(w[[1]], w[[2]]), nm))
}
# split-half donor medians of the primary slopes (alternate donors in sorted order), so the
# step 0b simulation can generate from one half and estimate with the other, as slopes measured
# with error would behave
halves <- list(A = donors[seq(1, length(donors), by = 2)], B = donors[seq(2, length(donors), by = 2)])
for (h in names(halves)) {
  for (nm in c("slope_rest", "slope_8", "slope_48")) {
    w <- windows[[nm]]
    m <- secant(w[[1]], w[[2]])
    m <- m[, colnames(m) %in% halves[[h]], drop = FALSE]
    features[[paste0(nm, "_half", h)]] <- apply(m, 1, median)
  }
}
# donor-median trajectory, for description only
for (t in times) {
  v <- vapply(donors, function(d) value_at(d, t), numeric(nrow(log_cpm)))
  features[[sprintf("logcpm_%02dh", t)]] <- apply(v, 1, median, na.rm = TRUE)
}
traj <- as.matrix(features[, sprintf("logcpm_%02dh", times)])
features$peak_time_h <- times[max.col(traj, ties.method = "first")]
features$trough_time_h <- times[max.col(-traj, ties.method = "first")]
features$slope_sign_change <- sign(features$slope_rest) != sign(features$slope_48)
if (anyNA(features$slope_rest) || anyNA(features$slope_48)) stop("missing primary slope")
write.table(features, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

donors_per_time <- vapply(times, function(t) sum(col_time == t), integer(1))
names(donors_per_time) <- paste0(times, "h")
manifest <- list(
  step = "mechanism plan step 0a: GSE140244 trajectory features (outcome-blind)",
  created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
  inputs = list(counts = list(path = sub(paste0(paper, "/"), "", counts_path),
                              sha256 = digest(file = counts_path, algo = "sha256")),
                metadata = list(path = sub(paste0(paper, "/"), "", metadata_path),
                                sha256 = digest(file = metadata_path, algo = "sha256"))),
  donors = length(donors), donor_pseudobulks_per_time = as.list(donors_per_time),
  genes_nonzero = n_genes_nonzero, genes_after_filterByExpr = nrow(log_cpm),
  normalisation = "replicates summed per donor x time; edgeR TMM; log2 CPM prior.count 0.5",
  windows_hours = windows,
  primary_loadings = list(Rest = "slope_rest", Stim8hr = "slope_8", Stim48hr = "slope_48"),
  slope_sign_change = "sign(slope_rest) != sign(slope_48)",
  split_halves = list(rule = "alternate donors in sorted Donor_ID order", A = halves$A, B = halves$B),
  summary = list(
    slope_sign_change_fraction = mean(features$slope_sign_change),
    slope_rest_median_abs = median(abs(features$slope_rest)),
    slope_48_median_abs = median(abs(features$slope_48)),
    rho_slope_rest_vs_slope_48 = cor(features$slope_rest, features$slope_48, method = "spearman"),
    split_half_rho = list(
      slope_rest = cor(features$slope_rest_halfA, features$slope_rest_halfB, method = "spearman"),
      slope_8 = cor(features$slope_8_halfA, features$slope_8_halfB, method = "spearman"),
      slope_48 = cor(features$slope_48_halfA, features$slope_48_halfB, method = "spearman"))),
  software = list(R = R.version.string, edgeR = as.character(packageVersion("edgeR"))),
  output = list(path = sub(paste0(paper, "/"), "", out_tsv),
                sha256 = digest(file = out_tsv, algo = "sha256"))
)
write_json(manifest, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat(sprintf("[0a] %d donors; %d genes after filter; slope sign change in %.1f%% of genes\n",
            length(donors), nrow(log_cpm), 100 * mean(features$slope_sign_change)))
cat(sprintf("     split-half Spearman: Rest %.3f, 8 h %.3f, 48 h %.3f\n",
            manifest$summary$split_half_rho$slope_rest, manifest$summary$split_half_rho$slope_8,
            manifest$summary$split_half_rho$slope_48))
cat(sprintf("     median |slope| Rest %.4f, 48 h %.4f log2/h; Spearman(Rest, 48 h) %.3f\n",
            manifest$summary$slope_rest_median_abs, manifest$summary$slope_48_median_abs,
            manifest$summary$rho_slope_rest_vs_slope_48))
