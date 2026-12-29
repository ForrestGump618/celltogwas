"""Checks for matching competitive gene-property inputs to gene score summaries."""

import numpy as np
import pandas as pd
import pytest

from validation.breast_panel import by_gene, check_results, design, measured, read_scores


def test_score_matching_and_genomic_order(tmp_path):
    raw, out = tmp_path / "x.genes.raw", tmp_path / "x.genes.out"
    raw.write_text(
        "# VERSION = 110\n# COVAR = NSAMP MAC\n"
        "90 1 12345 33456 8 3 1000 0.5 1.69034\n"
        "77 1 45678 66789 4 2 1200 0.3 -2.11034 0.305\n"
    )
    out.write_text(
        "GENE CHR START STOP NSNPS NPARAM N ZSTAT P\n"
        "90 1 12345 33456 8 3 1000 1.6903 0.045\n"
        "77 1 45678 66789 4 2 1200 -2.1103 0.983\n"
    )
    genes = pd.DataFrame(
        {"chrom": ["1", "1"], "start": [55678, 22345], "end": [56789, 23456], "cell": [1, 0]},
        index=["77", "90"],
    )
    scores = read_scores(out, raw)
    frame = design(genes, scores, ["cell"])
    assert frame.gene.tolist() == ["77", "90"]
    assert frame.pos.tolist() == [55677, 22344]
    assert frame.z.tolist() == [-2.11034, 1.69034]
    assert frame.log_length.iloc[0] == pytest.approx(np.log1p(1112))
    with pytest.raises(ValueError, match="positions"):
        design(genes.assign(start=genes.start + 1), scores, ["cell"])
    raw.write_text(raw.read_text().replace("77 1", "75 1"))
    with pytest.raises(ValueError, match="mismatch"):
        read_scores(out, raw)


def test_missing_is_distinct_from_zero():
    frame = pd.DataFrame({"gene": ["a", "b", "c"], "value": [0.0, np.nan, np.inf]})
    assert measured(by_gene(frame, "gene"), ["value"]).index.tolist() == ["a"]
    with pytest.raises(ValueError, match="Duplicate"):
        by_gene(frame.assign(gene="x"), "gene")


def test_magma_checks_full_name_and_matching_background(tmp_path):
    gsa = tmp_path / "x.gsa.out"
    gsa.write_text(
        "# TOTAL_GENES = 200\nVARIABLE TYPE NGENES BETA BETA_STD SE P FULL_NAME\n"
        "Short COVAR 200 0.1 0.01 0.2 0.32 OriginalName\n"
    )
    table = check_results(gsa, ["OriginalName"], 200)
    assert table.cell_type.tolist() == ["OriginalName"]
    assert table.p_magma.tolist() == [0.32]
    for names, size in [(["Short"], 200), (["OriginalName"], 250)]:
        with pytest.raises(ValueError, match="unmatched"):
            check_results(gsa, names, size)
