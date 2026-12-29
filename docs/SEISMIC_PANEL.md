# Matched comparison with seismicGWAS

This panel compares gene-to-cell association tests using the same MAGMA
statistics, orthology mapping and cell specificity values. Both methods inherit
the seismic feature construction. This design isolates the association layer.
These tutorial examples support a reproducibility check and a comparison of
rankings. They have no independently adjudicated labels for all tissue–cell
pairs, so discovery counts cannot establish sensitivity or specificity.

## Reproduction

Use an isolated R library. Tested with R 4.4.2, SingleCellExperiment 1.26.0,
SummarizedExperiment 1.34.0, speedglm 0.3-5, Matrix 1.7-4, data.table 1.16.4,
magrittr 2.0.3, digest 0.6.37 and jsonlite 1.8.9. Install the packages listed
in the upstream DESCRIPTION under Imports plus digest and jsonlite.
Run from the CellToGWAS project root. Set SCRATCH to a writable directory
outside the repository.

```sh
mkdir -p "$SCRATCH/rlib"
export R_LIBS="$SCRATCH/rlib"
git -c core.autocrlf=false clone https://github.com/ylaboratory/seismic.git "$SCRATCH/source"
git -C "$SCRATCH/source" -c core.autocrlf=false checkout 1d29b5dea9f51132c246e6587d5eb7f4c2b769c2
R CMD INSTALL --library="$R_LIBS" "$SCRATCH/source"
Rscript --vanilla validation/seismic_panel.R "$SCRATCH/source" "$SCRATCH/results"
```

The script checks SHA-256 for five upstream R files, the gene map and three
data files. It loads the installed seismicGWAS 1.0.0 package, calls
`calc_specificity` with the tutorial's cluster labels, uses the default
mean aggregation in `translate_gene_ids` from mouse symbols to human Entrez
identifiers and calls `get_ct_trait_associations` for both linear and
Spearman tests. The script records the R session, source and output hashes.
Use the installed build from the same pinned checkout.

## Matched inputs and results

The public Tabula Muris FACS subset has 4,000 cells. Filtering leaves 3,331
cells in 50 tissue–cell groups. Specificity passes the upstream filters for
14,067 mouse genes and maps to 11,612 human identifiers. The MAGMA rows
below come from the actual bundled files. Each trait uses its own complete
autosomal intersection. No missing gene is filled with zero.

| Trait | MAGMA rows | Matched genes | Linear top group | Linear P | Linear BH < 0.05 | Spearman BH < 0.05 |
|---|---:|---:|---|---:|---:|---:|
| Rheumatoid arthritis | 18,993 | 11,162 | Fat.B cell | 6.42e-33 | 14 | 16 |
| Type 2 diabetes | 17,460 | 10,746 | Pancreas.beta cell | 1.71e-6 | 3 | 8 |

The primary upstream test uses one-sided linear regression. Spearman is a
separate sensitivity analysis. Each BH family comprises 50 cell types for a
single trait and model. The rheumatoid arthritis analysis includes the MHC.
Gene dependence and concentrated associations can strongly influence the
linear test. Cross-species mapping and a small number of cells per group
also limit biological interpretation.

The per-trait compressed TSV files contain Entrez ID, chromosome, midpoint
of the MAGMA annotation window, gene Z, gene P, four log1p covariates
(inclusive annotation span, SNP count, effective parameter count, sample
size) and 50 unmodified seismic weights. The annotation span includes mapping
windows. The covariates are available to CellToGWAS. Upstream regression
uses its own default specification. The metadata records the exact column
names. In `seismic.tsv`, `p_seismic` and `q_bh` are the linear results,
and `p_spearman` and `q_spearman_bh` are the rank results.

## Sources

- [Lai et al., Nature Communications 2025](https://doi.org/10.1038/s41467-025-63753-z)
- [Pinned software, tutorial and data](https://github.com/ylaboratory/seismic/tree/1d29b5dea9f51132c246e6587d5eb7f4c2b769c2)
- [Rheumatoid arthritis GWAS](https://doi.org/10.1038/nature12873)
- [Type 2 diabetes GWAS](https://doi.org/10.1038/s41467-018-04951-w)
