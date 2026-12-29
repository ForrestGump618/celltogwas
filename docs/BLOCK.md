# Chromosome sign randomization and separate exploratory ranking

Use a complete, measured autosomal background. Every row needs a unique gene ID,
chromosome, nonnegative integer position in one genome build, gene-level association
strength Z (for instance MAGMA ZSTAT), nonnegative cell weights and all nominated
covariates. Include zero weights. Z is not the signed effect of an allele. Data
selection, expression estimation and gene mapping precede this analysis.

## Three prespecified working models

For chromosome b, form a full matrix of intercept and centered nuisance columns X.
The same transform H acts on X, the response and all weight functions before fitting.

- Default H is identity. Correlation can be arbitrary within a chromosome under
  the sign symmetry assumption below.
- With `--correlation-bp L`, the first row is unchanged. Each later row is
  (v_i − a_i v_{i−1}) / sqrt(1 − a_i²), with a_i = 0.5 exp(−gap_i/L).
  This is the innovation transform for a Gaussian Markov working model with
  unit marginal variances. Gaps are differences of sorted start coordinates.
  The 0.5 cap avoids singularities at shared start positions. The 100 kb
  sensitivity analysis uses a working distance scale, not estimated LD.
- With `--magma-raw file.genes.raw`, match MAGMA 1.10 NSAMP MAC records before
  subsetting. Each tail of length k describes the k preceding records within
  the chromosome, oldest to newest. The format follows the public
  [PoPS parser](https://github.com/FinucaneLab/pops/blob/master/pops.py).
  Retain excluded records in positional indexing. Fail on missing, duplicate,
  chromosome- or Z-discordant genes. Match the intended reference, build,
  annotation and trait upstream. For correlation C and smallest eigenvalue m,
  choose the smallest shrinkage a ≥ 0.10 such that (1−a)m + a ≥ 0.10.
  Apply H = [(1−a)C + aI]^(-1/2) using a symmetric eigendecomposition.
  This preserves the orientation of the original gene axes better than an
  arbitrary eigenbasis rotation. Dense matrices cost O(sum n_b²) memory and
  O(sum n_b³) factorization time. Inspect the reported minimum eigenvalues,
  shrinkage and numbers of nonzero pairs. This uses upstream estimated
  gene correlations and does not reproduce the MAGMA property test.

Specify the primary working model in advance. Selecting the smallest P from
these analyses requires an additional multiplicity correction.

## Scores

Let Q contain the nonredundant left singular vectors of column-normalized HX,
and M = I − QQᵀ. Require at least four remaining degrees of freedom per
chromosome. Normalize each whole-genome weight column by its maximum. Use
u_f = MHf(w) and r = MHz. Use t = r / (median |r| / 0.67448975), with RMS
fallback for near-zero scale. The five chromosome contributions are

| Weight function f | Evidence | Coefficient |
|---|---|---:|
| w | r | 0.35 |
| w | clip(t, −1.5, 1.5) | 0.20 |
| w² | r | 0.15 |
| positive w at or above its global 90th percentile, including ties | r | 0.15 |
| w⁴ | sign(t) min(4, max(0, abs(t) − 2)) | 0.15 |

Take the inner product of evidence with u_f. For each kernel scale its vector
of chromosome contributions to unit Euclidean norm, mapping zero to zero.
Combine with the fixed coefficients and normalize again, giving c. Report
T = sum c_b. The coefficients are design choices, not estimates of optimality.
Use a relative dot-product tolerance of 1e−11 against the product of vector
norms to avoid converting exact orthogonality into a normalized floating-point
artifact. An all-zero program has P = 1 and an unidentified slope.

The per-kernel P values are diagnostics. The primary test is the fixed
mixture. The output includes the number of chromosomes with nonzero linear
information, the largest information share and the effective count
(sum I_b)² / sum I_b². The minimum deleted score removes the strongest
contribution with scales fixed. It is an influence diagnostic, not a refitted
leave-one-chromosome-out test.

## Inference and limitations

For a fixed program the joint chromosome score vectors must be distributionally
invariant to independent sign flips, conditional on all fixed inputs. A sufficient
model is chromosome-specific linear nuisance means and mutually independent,
centrally symmetric error vectors within each chromosome. Projection is
chromosome-local. The evidence transforms are odd and all normalization factors
are invariant. This gives a valid sign orbit under that model. Unknown variance,
unequal chromosome sizes and within-chromosome correlation alone do not invalidate
it. Skewed gene statistics, residual population structure, cross-chromosome
dependence and misspecified nuisance means can break it. A mere zero linear
slope does not imply symmetry. See [Hemerik, Goeman & Finos](https://doi.org/10.1111/rssb.12369)
for related score sign-flipping theory. This implementation uses a different
chromosome-local mixture.

For the one-sided positive alternative, T(flipped) ≥ T(observed) exactly when
the sum of the flipped contributions is ≤ 0. Include the identity and ties.
Default sampling draws B uniform sign vectors plus the identity, enumerating
small orbits when they fit the budget (up to 16 chromosomes).
`--exact-p` splits the chromosome list in two, enumerates both lists of subset
sums, sorts one and binary-searches it for each complementary threshold. This
counts all 2^b configurations in O(b 2^ceil(b/2)) work per test with batched
memory. It supports up to 26 chromosomes and uses an inclusive 1e−11 tolerance.
For 22 chromosomes the resolution is 1 / 4,194,304. Concentrated information
can give much coarser attainable P. At least five chromosomes are required.

The optional marginal slope interval uses only the linear component, with a
common untransformed-weight effect β under the working model. After projection
write S_b = u_bᵀ r_b and I_b = u_bᵀ u_b. For each flipped subset A the
contrast is sum_A(S_b − βI_b). Thus one can invert each tail using order
statistics of sum_A S_b / sum_A I_b. Zero-denominator subsets count as ties
at every slope. For N configurations use the (floor(.025N)+1)st smallest and
largest ratios, assigning opposite infinities for always-tied rows. Undo
weight normalization. Infinite endpoints reflect insufficient information.
**Even with exact P, intervals use the separate permutation budget.** The
linear interval is marginal and does not invert the mixture test.

Holm controls family-wise error and BY controls FDR across the requested cells
when marginal P values are valid. BH is exploratory. Multiple traits need
additional adjustment. The comparison runner treats all trait × cell tests
within each panel as a family per method. A significant program need not
identify a causal cell or gene.

## Prioritization

`program_features` adjusts the genome-wide expression weights and association
strength for an intercept and nuisance covariates. It constructs 16 partial
correlations from four weight powers (0.5, 1, 2, 4) and four evidence views
(linear, bounded, midrank, positive excess). Four further features are
ridge coefficients from the joint normalized continuous programs U, computed
as (UᵀU + I)^(-1) UᵀY. Rank ties use 11 decimals after RMS scaling.

Each trait standardizes its features across cell types. For anchor versus
remaining-cell feature differences d, training minimizes

    weighted mean log(1 + exp(−dᵀθ)) + 0.05 ||θ||² / 2

with equal weight per family, then per trait, then per pair. Damped Newton
updates use a backtracking line search. Held-out families never contribute
to the training contrasts of their fold. Shared samples, genes, correlated
phenotypes and related anchors can remain. Other cells are comparison targets,
not certified negatives. `rank-gene` emits relative priorities and ranks only.
They depend on the cell roster. The supplied deployment model is fitted after
cross-validation on all 38 anchored traits. Evaluate new traits with disjoint
data and compatible specificity definitions. Do not use that model to assess
training performance or to select unadjusted tests.

Use `--equal-weights` instead of `--model` for a training-free comparator.
It averages the 20 within-trait standardized columns (population SD, constant
columns contribute zero). An optional `--contributions-output terms.tsv` works
with either mode. The terms sum to each priority, up to rounding. They are
correlated descriptors, so they do not quantify independent biological effects.
Both modes depend on the complete cell roster. Equal weighting was added after
inspecting this benchmark. Evaluate on fresh traits before choosing by accuracy.

## Reproduction

Run from the source root with one BLAS thread per worker. Use Linux shell
syntax below. Paths to the separate seismic and breast inputs are described in
[SEISMIC_PANEL.md](SEISMIC_PANEL.md) and [BREAST_PANEL.md](BREAST_PANEL.md).
See [PUBLIC_PANEL.md](PUBLIC_PANEL.md) for public downloads and exact digests.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m validation.benchmark_block --output ../runs/simulation --workers 6
python -m validation.benchmark_block --output ../runs/confirmation --seed 5910043 --workers 8
python -m validation.audit_iid --output ../runs/iid --workers 8
python -m validation.public_panel --root ../panel --download
python -m validation.compare_block --panel public --root ../panel --output ../runs/exact
python -m validation.evaluate_ranking --root ../panel --tests ../runs/exact --output ../runs/ranking
python -m validation.compare_block --panel seismic --root ../seismic/installed --output ../runs/seismic
python -m validation.compare_block --panel breast --root ../breast --output ../runs/breast
python -m validation.compare_reference --root ../breast --output ../runs/ref_final
python -m validation.audit_block --root ../runs --output ../runs/audit
```

The core and these public numerical benchmarks use NumPy and pandas. Breast
input preparation also requires PyArrow, MAGMA and local gene summaries.
The seismic comparator requires R with the documented upstream dependencies.
