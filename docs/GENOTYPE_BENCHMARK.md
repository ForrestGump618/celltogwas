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

Use a fresh output directory and omit the last two options for the full 1,683 pairs. The default runs one worker. Multiple workers use POSIX fork. Supply matching input versions to resume completed draws. One controller per directory. Each output directory includes reference genotypes and sample metadata for local computation. Keep it in the data environment and export only the intended summaries.

The profile directory contains the following.

- `weights.tsv.gz` is a tab-separated table indexed by unique measured gene symbols. Its columns include one column per lineage. All weights must match the measured profile below.
- `donor_profiles.npz` contains arrays `symbols` and `cells` of unique Unicode gene and lineage labels, `eligible` (boolean donor × lineage), and `cp10k` (donor × lineage × gene). Each eligible row is normalized to 10,000 using all original counts. Missing entries outside the mask are ignored. Keep at least five eligible donors per lineage. For the Wu panel, each eligible profile has at least 20 cells. Inclusion requires CP10k ≥ 0.1 and nonzero expression in ≥20% of donors in at least one lineage. The reference is fixed across runs. Weights use the lineage mean relative to the gene maximum times Tau, set to zero below 20% detection.

## Sampling model

Select common SNPs (MAF ≥0.05, missingness <0.05) within ±10 kb of nonoverlapping genes contained in a single 1 Mb block. Use at most 16 SNPs per gene and 120 genes per chromosome. A chromosome with fewer than 19 surviving genes fails validation. Partition empirical standardized dosage columns into independent megabase bins. Within each bin compute R, the Pearson LD matrix after mean imputation, and a spectral factor L with LLᵀ = R. Perfect LD is permitted. For independent normal noise ε, the simulated marginal statistic is

    Z = L ε + sqrt(N) R b
    b = b₀ sqrt(h² / (b₀ᵀ R b₀))

Use one random SNP per selected causal gene with an independent Gaussian effect. The full null has b = 0. Sample causal genes without replacement. The alternative starts with a probability vector that is 70% uniform and 30% uniform within the target's top decile by measured weight. Target labels cycle in input order. The enrichment is probabilistic and can involve correlated bystander annotations. The simulation is a quantitative-trait summary model. Its h² is the modeled variance in the selected regions, not a breast cancer liability estimate.

| Scenarios | Draws each | N | h² | Genes |
|---|---:|---:|---:|---:|
| Null | 504 | 100,000 | 0 | 0 |
| Uniform polygenic, broad high-expression enrichment | 180 | 100,000 | 0.010 | 240 |
| Low N | 117 | 20,000 | 0.005 | 240 |
| High N | 117 | 100,000 | 0.005 | 240 |
| High h², donor resampling, collinearity, expression interference | 117 | 100,000 | 0.025 | 240 |
| Sparse | 117 | 100,000 | 0.025 | 24 |

The high-expression proxy is the upper expression quintile with Tau at or below its median. The broad enrichment scenario allocates 40% of the sampling mass to that set and 60% uniformly. For donor perturbations, resample whole donors and retain draws with at least three eligible observations per lineage. The collinearity scenario then replaces a neighboring annotation with 85% target and 15% original. Interference instead replaces broad genes' weights by 0.8 + 0.2w. The latter three use the same simulated variants as high h² within draw. Draw identifiers are the pairing unit. Both tests adjust for log1p length, SNP count and parameter count, and a quadratic in log1p mean expression. MAGMA also applies native defaults. The block P value counts the full chromosome sign orbit. Only P values and ranks are reported from this simulation.

The full null estimates type I error. Uniform polygenic and broad enrichment stress tests are different from the zero-effect null. Distinguish uncorrected rejection, any lineage passing Holm, correct target passing Holm and target rank. Compare methods within each draw. The thin annotation, empirical LD reference reused for inference, approximately independent blocks, omitted long-range LD, lack of case ascertainment, restriction to measured genes and one donor atlas all limit transfer to other populations or studies. Do not infer universal superiority.

