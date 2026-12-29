# Variant-level simulation with measured cell profiles

This validation utility contrasts the chromosome mixture with native MAGMA gene-property analysis. Both consume the same MAGMA gene associations and test the same lineages. There is no simulated individual cell risk outcome. Methods estimating per-SNP heritability or scoring individual cells need separate endpoints.

## Run

Use Python 3.10 or later with the checkout, NumPy, pandas and SciPy. Supply a local MAGMA 1.10 executable, PLINK 1 SNP-major reference files, a headered common SNP list with rsID first, and a six-column gene location table (Entrez ID, chromosome, one-based start, end, strand, symbol) on the reference build. Set native thread counts to one per worker. Paths below are examples on Linux.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m validation.benchmark_genotypes \
  --magma /data/magma --bfile /data/EUR489 \
  --gene-loc /data/NCBI37.3.gene.loc --hm3 /data/w_hm3.snplist \
  --profiles /data/wu --output /data/trial \
  --workers 2 --scenarios null low_N --limit 2
```

Use a fresh output directory and omit `--scenarios` and `--limit` for the full 1,683 pairs. The default runs one worker. Multiple workers use POSIX fork. A checkpoint requires matching input, executable and analysis code hashes, job definitions and Python, NumPy, pandas and SciPy versions. A protocol change requires a fresh directory. Keep the numerical libraries and thread settings fixed because eigenvectors used for simulation can vary between builds. Use one controller per directory. Each output directory includes reference genotypes and sample metadata for local computation. Keep it in the data environment and export only the intended summaries.

The profile directory contains the following.

- `weights.tsv.gz` is a tab-separated table indexed by unique measured gene symbols. Include one weight column per lineage. Choose distinct names without whitespace that do not overwrite gene fields, covariates or outputs such as `rank` and `p`. All rows are checked before panel selection. The optional `mean_expression` column must match log1p of the average of lineage means.
- `donor_profiles.npz` contains `symbols` and `cells` as vectors of unique Unicode gene and lineage labels, `eligible` (boolean donor × lineage) and `cp10k` (numeric donor × lineage × gene). Dimensions must match exactly. Use one row per distinct donor. Supply at least two lineages with at least five eligible donors each. Optional `donors` must be unique Unicode labels. Optional `n_cells` must contain integer counts matching the eligibility matrix, with at least 20 cells per eligible profile.
- For each eligible profile, divide gene counts by the **full** library total and multiply by 10,000 before discarding any genes. A subset can sum to less than 10,000. The checks allow up to 0.01 excess for rounding. The scale of a truncated matrix needs to be verified at preprocessing. Missing entries outside the eligibility mask are ignored.
- For each gene, at least one lineage must have both a mean CP10k ≥ 0.1 and detectable expression in ≥20% of eligible donors. Optional `keep` must be the corresponding boolean gene mask on the entire `symbols` axis. Weights use the lineage mean relative to the gene maximum times Tau, set to zero below 20% detection. The measured universe stays fixed across draws.

## Sampling model

Use autosomes 1–22. Labels such as `1`, `chr1` and `chr01` denote one chromosome. Match SNP IDs as text, preserving leading zeros. Select common SNPs (MAF ≥0.05, missingness <0.05, nonconstant dosage) within ±10 kb of nonoverlapping genes contained in a single 1 Mb block. Use at most 16 SNPs per gene and 120 genes per chromosome. A chromosome with fewer than 19 surviving genes fails validation. Partition empirical standardized dosage columns into independent megabase bins. Within each bin compute R, the Pearson LD matrix after mean imputation, and a spectral factor L with LLᵀ = R. Perfect LD is permitted. For independent normal noise ε, the simulated marginal statistic is

    Z = L ε + sqrt(N) R b
    b = b₀ sqrt(h² / (b₀ᵀ R b₀))

Use one random SNP per selected causal gene with an independent Gaussian effect. The full null has b = 0. Sample causal genes without replacement. The alternative starts with a probability vector that is 70% uniform and 30% uniform among genes with positive target weights at or above the 90th percentile across all panel genes. Include ties. An empty boost set or one covering every gene raises an error. Target labels cycle in input order. The enrichment is probabilistic and can involve correlated bystander annotations. This quantitative-trait summary model uses h² for the modeled variance in the selected regions. A breast cancer liability estimate would require a separate model.

| Scenarios | Draws each | N | h² | Genes |
|---|---:|---:|---:|---:|
| Null | 504 | 100,000 | 0 | 0 |
| Uniform polygenic, broad high-expression enrichment | 180 | 100,000 | 0.010 | 240 |
| Low N | 117 | 20,000 | 0.005 | 240 |
| High N | 117 | 100,000 | 0.005 | 240 |
| High h², donor resampling, collinearity, expression interference | 117 | 100,000 | 0.025 | 240 |
| Sparse | 117 | 100,000 | 0.025 | 24 |

The high-expression proxy is the upper expression quintile with Tau at or below its median. The broad enrichment scenario allocates 40% of the sampling mass to that set and 60% uniformly. For donor perturbations, resample whole donors and retain draws with at least three eligible observations per lineage. The collinearity scenario then replaces a neighboring annotation with 85% target and 15% original. Interference instead replaces broad genes' weights by 0.8 + 0.2w. The latter three use the same simulated variants as high h² within draw. Draw identifiers are the pairing unit. Both tests adjust for log1p length, SNP count and parameter count, and a quadratic in log1p mean expression. MAGMA also applies native defaults. The block P value counts the full chromosome sign orbit. Only P values and ranks are reported from this simulation.

Compare methods within each (scenario, run) pair. The 1,683 pairs share 504 draw identifiers across scenarios. The full null estimates type I error. In the null, uniform polygenic and broad enrichment scenarios the cycling target is an index for reporting, with no privileged causal lineage. Distinguish uncorrected rejection, any lineage passing Holm, correct target passing Holm and target rank.

The alternative uses the same measured profiles to define enrichment and test lineages. The positive upper decile also enters the chromosome mixture, so the design favors methods sensitive to that pattern. Donor resampling measures sensitivity within one atlas. Collinearity changes the competing lineage, leaving the marginal target test unchanged relative to donor resampling. Inspect ranks and multiplicity adjustments for that comparison. Exact enumeration counts the sign orbit. Calibration still requires chromosome sign invariance conditional on the design. Restricted annotations, reuse of the empirical LD reference for inference, omitted long-range LD and lack of case ascertainment limit transfer to other populations or studies.

