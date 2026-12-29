#!/usr/bin/env Rscript
# Run the upstream seismicGWAS 1.0.0 tutorial and export matched inputs.
# See docs/SEISMIC_PANEL.md. Upstream functions are called unmodified.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: seismic_panel.R SEISMIC_SOURCE OUTPUT")
src <- normalizePath(args[1])
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(magrittr)
  library(Matrix)
  library(speedglm)
  library(SingleCellExperiment)
})
setDTthreads(1)
stopifnot(read.dcf(file.path(src, "DESCRIPTION"), fields = "Version")[1] == "1.0.0")
scripts <- file.path("R", paste0(c(
  "sweep_sparse", "calc_specificity", "translate_gene_ids",
  "magma_file_helpers", "get_ct_trait_associations"
), ".R"))
inputs <- c("R/sysdata.rda", file.path("data", paste0(
  c("tmfacs_sce_small", "ra_magma", "t2d_magma"), ".rda"
)))
paths <- c(scripts, inputs)
sha <- function(path) {
  bytes <- readBin(path, "raw", n = file.size(path))
  digest::digest(bytes, algo = "sha256", serialize = FALSE)
}
hashes <- unname(vapply(file.path(src, paths), sha, character(1)))
expected <- c(
  "2a0c455867f51c43f4e4a66e5e14c9a172624ef20a444702f8464b9d298b8b20",
  "e65e78326527fba6ea3828ffa9fe98590f860aa8b2fc13d4e49ff2f2e66fd6d9",
  "6e5f85efdf41f826d9a11897182a8b44a5eabf575a7893f55b11d9d6cd9e05f6",
  "9ed182d7a91eb81b95e1121aa561e55758f58afcfe9f763d36431d6cf06aea96",
  "edeac447e4559ca5990ccc59ac0bb05742892aa282b561e6f128babc23b12dc7",
  "fc4cd902510bfaa9314c9f7caf8c380d1d221559d5e1fbb5023511d143132378",
  "c41bede4df656d08744cf81505661bf519d51b1c8ab85e42d6709a7da12bb0c4",
  "f5c8db287c3a72dbedfee92913aee15a1a27f7583dfdd0836fd579861a560abc",
  "0e248e2a0efc06d627976d1b352146442e98782c95bb4ad4b3b5fb8c00111b02"
)
if (!identical(hashes, expected)) {
  stop("Unexpected seismic code or data (check pinned revision and LF line endings): ",
       paste(paths[hashes != expected], collapse = ", "))
}
fwrite(data.table(path = paths, sha256 = hashes), file.path(out, "sources.tsv"), sep = "\t")
library(seismicGWAS)
stopifnot(as.character(packageVersion("seismicGWAS")) == "1.0.0")
for (f in inputs[-1]) load(file.path(src, f))
stopifnot(ncol(tmfacs_sce_small) == 4000L)

# Default filtering, normalisation and orthology mapping in the original tutorial.
mouse <- calc_specificity(tmfacs_sce_small, ct_label_col = "cluster_name")
human <- translate_gene_ids(mouse, from = "mmu_symbol")
stopifnot(!anyDuplicated(rownames(human)), !anyDuplicated(colnames(human)))
cells <- colnames(human)
counts <- table(tmfacs_sce_small$cluster_name)
fwrite(data.table(cell_type = cells, n_cells = as.integer(counts[cells])),
       file.path(out, "cells.tsv"), sep = "\t")

run_trait <- function(magma, trait) {
  magma <- as.data.frame(magma)
  last <- intersect(c("STOP", "END"), names(magma))
  stopifnot(length(last) == 1L, !anyDuplicated(magma$GENE))
  complete <- complete.cases(magma[, c("GENE", "CHR", "START", last, "NSNPS",
                                       "NPARAM", "N", "ZSTAT", "P")])
  idx <- match(as.character(magma$GENE), rownames(human))
  retained <- complete & magma$CHR %in% 1:22 & !is.na(idx)
  g <- magma[retained, ]
  w <- human[idx[retained], , drop = FALSE]
  stopifnot(identical(as.character(g$GENE), rownames(w)),
            all(is.finite(as.matrix(w))), all(w >= 0), nrow(w) > 1000L)
  message(trait, " MAGMA rows ", nrow(magma), ", matched ", nrow(g),
          ", chromosomes ", length(unique(g$CHR)))
  # Both methods receive the identical ordered gene set and specificity matrix.
  results <- rbindlist(lapply(c("linear", "spearman"), function(model) {
    x <- get_ct_trait_associations(w, g, model = model)
    stopifnot(setequal(x$cell_type, cells), nrow(x) == length(cells),
              all(is.finite(x$pvalue)), all(x$pvalue >= 0 & x$pvalue <= 1),
              all(abs(x$FDR - p.adjust(x$pvalue, "BH")) < 1e-10))
    data.table(trait = trait, model = model, n_genes = nrow(g),
               cell_type = x$cell_type, p_seismic = x$pvalue, q_bh = x$FDR)
  }))
  frame <- data.table(
    gene = as.character(g$GENE), chrom = g$CHR,
    pos = floor((as.numeric(g$START) + g[[last]]) / 2),
    z = g$ZSTAT, gene_p = g$P, log_length = log1p(g[[last]] - g$START + 1),
    log_nsnp = log1p(g$NSNPS), log_nparam = log1p(g$NPARAM), log_n = log1p(g$N)
  )
  frame <- cbind(frame, as.data.table(as.matrix(w)))
  stopifnot(identical(names(frame)[-(1:9)], cells))
  fwrite(frame, file.path(out, paste0(trait, ".tsv.gz")), sep = "\t")
  results
}
res <- rbindlist(list(run_trait(ra_magma, "ra"), run_trait(t2d_magma, "t2d")))
wide <- merge(res[model == "linear", .(trait, cell_type, n_genes, p_seismic, q_bh)],
              res[model == "spearman", .(trait, cell_type, p_spearman = p_seismic,
                                           q_spearman_bh = q_bh)],
              by = c("trait", "cell_type"))
stopifnot(nrow(wide) == 2L * length(cells))
fwrite(wide, file.path(out, "seismic.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(out, "session.txt"))
traits <- list(ra = "ra.tsv.gz", t2d = "t2d.tsv.gz")
metadata <- list(
  source = "https://github.com/ylaboratory/seismic",
  upstream_revision = "1d29b5dea9f51132c246e6587d5eb7f4c2b769c2",
  cells = cells,
  covariates = c("log_length", "log_nsnp", "log_nparam", "log_n"),
  traits = traits,
  input_sha256 = lapply(traits, function(f) sha(file.path(out, f))),
  seismic_sha256 = sha(file.path(out, "seismic.tsv")),
  source_table_sha256 = sha(file.path(out, "sources.tsv")),
  n_cells = ncol(tmfacs_sce_small), n_retained_cells = sum(counts[cells]),
  n_mouse_genes = nrow(mouse),
  n_human_genes = nrow(human), n_magma = list(ra = nrow(ra_magma), t2d = nrow(t2d_magma))
)
jsonlite::write_json(metadata, file.path(out, "metadata.json"), auto_unbox = TRUE, pretty = TRUE)
message(nrow(mouse), " mouse genes, ", nrow(human), " human genes, ",
        ncol(human), " cell types")
print(res[, .SD[1:3], by = .(trait, model)])
