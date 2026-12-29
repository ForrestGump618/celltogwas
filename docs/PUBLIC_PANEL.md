# Public multi-trait validation panel

This panel asks whether known biological relationships rank highly across
54 human cell groups. It has no individual-level data, experimental ground
truth or independent replication guarantee. A comparison on this panel uses
published MAGMA gene scores for all methods. It does not run scDRS or
re-estimate SNP-level association from genotypes.

## Rebuild

Run from the source tree with NumPy and pandas installed. Choose a cache
outside the repository. The download flag fetches only missing files.

```sh
python -m validation.public_panel --root ../panel --download
python -m validation.public_panel --root ../panel
```

The script verifies all four SHA-256 digests before reading any data.
The HPA and UCSC URLs are mutable. If their content changes, use the cached
matching release for exact reproduction. A new release needs a separate
analysis with documented mapping and coverage. The output consists of
`panel.tsv.gz` and `manifest.json`. The latter names the cell, covariate
and trait columns and records sources, checksums, software versions, exclusions
and reference groups. The build on Python 3.12.11, NumPy 2.2.5 and pandas
3.1.2 yielded compressed SHA-256
`f24c995021ab0d55c061a5e9513437603207acbf9364de2b83c4111e50652641` twice.
Compression or numeric formatting may vary across environments.

## Public sources and common background

- The [scDRS data release](https://figshare.com/articles/dataset/scDRS_data_release_030122/19312583)
  supplies the 74 traits in `supp_table/trait_info.tsv` and the MAGMA v1.08
  ZSTAT matrix in `gene_annotation.zip`. We use the original gene-level
  association strengths. They carry no allelic direction. See the
  [authors' repository](https://github.com/martinjzhang/scDRS_paper).
- The [Human Protein Atlas 26.0](https://www.proteinatlas.org/about/download)
  supplies single-cell type group RNA nCPM. We transformed the values into
  group specificity weights and covariates as described below. See
  [HPA licensing and attribution](https://www.proteinatlas.org/about/licence).
- [UCSC hg19 refGene](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz)
  supplies gene coordinates. Among canonical autosomes, retain only symbols
  with one chromosome, one strand and one connected union of transcript spans.
  Position is the minimum zero-based start on either strand. Gene length is
  maximum end minus minimum start. These coordinates approximate genomic
  position and span for the block analysis. They do not recover the variant
  windows used by the original MAGMA run.

| Filter | Genes remaining |
| --- | ---: |
| HPA Ensembl IDs | 20,162 |
| One-to-one HPA symbols | 20,141 |
| All 54 group records present | 18,649 |
| At least one positive nCPM | 18,570 |
| MAGMA matrix before filtering | 19,427 |
| Finite ZSTAT in all 74 traits | 13,107 |
| Above plus unambiguous autosomal coordinates | 13,045 |
| Exact symbol intersection with eligible HPA genes | 12,470 |

There were 1,506 missing renal nephron group records before the symbol filter.
We do not fill missing expression or association scores with zero. Matching
uses exact, case-sensitive symbols without guessed aliases. The common
background may favor well-measured loci and loses genes with changed symbols.
There are zero retained starts in hg19 chr6 [25,000,000, 35,000,000).
Removing that interval again would not test sensitivity to the MHC.

For each gene, divide its nCPM profile by its peak and multiply by Tau,
the sum of one minus relative expression across groups divided by 53.
All methods receive the same expression weights. Prespecified covariates
are log1p gene length, log1p mean nCPM, their individual squares, and
the fraction of groups with positive measured nCPM. SNP counts, local LD
scores and donor uncertainty are unavailable in this input.

## Biological plausibility checks

We fixed the following groups from phenotype names and the HPA vocabulary
before computing enrichment. Codes follow the scDRS trait table.

| Family | Trait codes | HPA groups |
| --- | --- | --- |
| Erythroid | MCH, RBC, RDW | erythrocytes |
| Platelet | PLT | megakaryocytes, platelets |
| Lymphocyte | LYM | b-cells, t-cells, nk-cells |
| Monocyte | MONO | mononuclear phagocytes |
| Immune | CD, Celiac, IBD, SLE, MS, PBC, RA, UC, AIT, T1D | b-cells, t-cells, dendritic cells, mononuclear phagocytes |
| Neuronal | ADHD, BP, MDD, SCZ, Intel, VNR, Reaction time | neuronal cells |
| Vascular | DBP, SBP, HTN | smooth muscle cells, endothelial cells |
| Hepatic | ALT, TC, HDL, LDL, SHBG, TBIL, TG | hepatocytes |
| Glycaemic | FG, Glucose, T2D | pancreatic islet cells |
| Pigment | Hair color | pigment cells |
| Adipose | WHR | adipocytes |

These are incomplete positive references for 38 traits. The remaining
36 traits contribute to the full screen only. Unmarked groups can be relevant.
The UK Biobank traits overlap in participants, and related phenotypes share
genetic architecture. Treat the 11 families as descriptive summaries.
Multiple plausible groups give more chances to achieve a high best rank.
Keep ties explicit in comparisons and retain unfavorable families.
