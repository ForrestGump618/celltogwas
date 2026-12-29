"""Offline checks for the public panel's missingness and locus definitions."""

import numpy as np
import pandas as pd
import pytest

from validation.public_panel import ANCHORS, anchor_maps, check_files, coordinates, expression_frame


def test_anchor_sets_prespecified_and_validated():
    codes = {f"id_{c}": c for traits, _ in ANCHORS.values() for c in traits}
    cells = sorted({c for _, groups in ANCHORS.values() for c in groups})
    anchors, families = anchor_maps(codes, cells)
    assert len(anchors) == 38
    assert len(set(families.values())) == 11
    assert anchors["id_LDL"] == ["hepatocytes"]
    assert anchors["id_PLT"] == ["megakaryocytes", "platelets"]
    with pytest.raises(ValueError, match="Missing HPA group"):
        anchor_maps(codes, cells[1:])
    with pytest.raises(ValueError, match="unique"):
        anchor_maps({**codes, "duplicate": "LDL"}, cells)


def test_loci_require_one_strand_chromosome_and_connected_span():
    ref = pd.DataFrame(
        [
            ["chr1", "+", 2, 4, "gene1"],
            ["chr1", "+", 7, 9, "gene1"],
            ["chr1", "+", 1, 8, "gene1"],
            ["chr4", "-", 1, 2, "disjoint"],
            ["chr4", "-", 5, 6, "disjoint"],
            ["chr2", "-", 1, 4, "opposite"],
            ["chr2", "+", 1, 4, "opposite"],
            ["chr1", "+", 1, 4, "multi"],
            ["chr2", "+", 1, 4, "multi"],
            ["chrY", "-", 0, 9, "sex"],
        ],
        columns=["chrom", "strand", "start", "end", "gene"],
    )
    loci = coordinates(ref)
    assert list(loci.index) == ["gene1"]
    assert loci.loc["gene1", "pos"] == 1
    assert loci.loc["gene1", "log_length"] == pytest.approx(np.log1p(8))


def test_no_imputation_or_symbol_collapse():
    hpa = pd.DataFrame(
        [
            ["a", "A", "x", 1],
            ["a", "A", "y", 0],
            ["b", "B", "x", 1],
            ["c", "C", "x", 0],
            ["c", "C", "y", 0],
            ["d", "D", "x", 1],
            ["d", "D", "y", 1],
            ["e", "D", "x", 1],
            ["e", "D", "y", 1],
        ],
        columns=["Gene", "Gene name", "Cell type group", "nCPM"],
    )
    counts = {}
    result = expression_frame(hpa, counts)
    assert result.index.tolist() == ["A"]
    assert result.loc["A", "y"] == 0
    assert counts["missing_hpa_by_group"] == {"y": 1}
    assert counts["hpa_unique_symbols"] == 3
    assert counts["hpa_complete_unique_symbols"] == 2


def test_reject_corrupt_cache(tmp_path):
    (tmp_path / "gene_annotation.zip").write_bytes(b"truncated")
    with pytest.raises(ValueError, match="SHA256"):
        check_files(tmp_path, download=False)
