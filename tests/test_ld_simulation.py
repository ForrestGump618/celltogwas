"""Small deterministic checks for the variant-level validation protocol."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from validation import benchmark_genotypes as ld


def test_plink_dosages():
    codes = ld.dosage_lookup()
    np.testing.assert_equal(codes[0b11100100], [0, np.nan, 1, 2])
    np.testing.assert_equal(codes[0b00011011], [2, 1, np.nan, 0])
    assert np.isnan(codes).sum() == 256


def test_duplicate_coordinates_and_boundaries():
    result = ld.partition_blocks([1, 1, 1, 1, 2, 22], [22, 22, 999999, 1000000, 1, 21])
    assert [a.tolist() for a in result] == [[0, 1, 2], [3], [4], [5]]


@pytest.mark.parametrize(
    ("chrom", "bp"),
    [
        ([1], [1, 2]),
        ([2, 1], [1, 2]),
        ([1, 1], [2, 1]),
        ([1, 23], [3, 9]),
        ([1], [0]),
        ([1], [1.1]),
    ],
)
def test_bad_coordinates(chrom, bp):
    with pytest.raises(ValueError):
        ld.partition_blocks(chrom, bp)


def test_allele_projection_and_h2_scaling():
    R = np.array([[1.0, 0.7], [0.7, 1.0]])
    L = np.linalg.cholesky(R)
    b = np.array([1.0, 0])
    eps = np.array([0.25, -0.4])
    noise = ld.project_signal(R, L, b, 0, 100, eps)
    np.testing.assert_allclose(noise, L @ eps)
    s = ld.project_signal(R, L, b, 0.01, 100, eps) - noise
    np.testing.assert_allclose(s, [1, 0.7])
    for N, h in [(100, 0.04), (400, 0.01)]:
        np.testing.assert_allclose(ld.project_signal(R, L, b, h, N, eps) - noise, 2 * s)
    assert np.array_equal(b, [1.0, 0])
    with pytest.raises(ValueError):
        ld.project_signal(R, L, b * 0, 0.02, 100, eps)


def test_equal_donor_weight_and_shared_genes():
    cp = np.array([[[4.0, 5.0], [0.0, 5.0]], [[2.0, 5.0], [0.0, 5.0]]])
    w, expr, tau = ld.profile(cp, np.ones((2, 2), bool))
    np.testing.assert_allclose(tau, [1, 0])
    np.testing.assert_allclose(w, [[1, 0], [0, 0]])
    np.testing.assert_allclose(expr, np.log1p([1.5, 5]))


def test_paired_protocol():
    jobs = ld.jobs_by_draw(list(ld.SCENARIOS))
    assert len(jobs) == 504
    assert sum(map(len, jobs)) == 1683
    assert jobs[-1] == [("null", 503, 100000, 0.0)]
    assert len(ld.jobs_by_draw(["low_N", "high_N"], 2)) == 2
    for options in [[], ["null", "null"]]:
        with pytest.raises(ValueError):
            ld.jobs_by_draw(options)


def test_checkpoint_can_reject_corruption(tmp_path, monkeypatch):
    monkeypatch.setattr(ld, "MODEL", SimpleNamespace(D=tmp_path), raising=False)
    p = tmp_path / "draw_0000.tsv"
    rows = [("null", 0, "Block", 0.18), ("null", 0, "MAGMA", 0.20)]
    pd.DataFrame(rows, columns=["scenario", "run", "method", "p"]).to_csv(p, sep="\t", index=False)
    p.with_suffix(".sha256").write_text(ld.digest(p))
    jobs = ld.jobs_by_draw(["null"], 1)[0]
    assert ld.run_draw(jobs) == p
    p.write_text(p.read_text().replace("0.18", "0.38"))
    with pytest.raises(ValueError, match="Checksum"):
        ld.run_draw(jobs)
    p.write_text(p.read_text().splitlines()[0] + "\n")
    with pytest.raises(ValueError, match="Incomplete"):
        ld.run_draw(jobs)


def profiles(n=3):
    cp = np.random.default_rng(78111).exponential(size=(6, 3, n))
    # Simulate a subset of genes, normalized before subsetting.
    cp *= 2000 / cp.sum(axis=2, keepdims=True)
    cp[0, 0] = np.nan
    el = np.ones((6, 3), dtype=bool)
    el[0, 0] = False
    return {
        "cp10k": cp,
        "eligible": el,
        "cells": np.array(["A", "B", "C"]),
        "symbols": np.array([f"G{i}" for i in range(n)]),
        "donors": np.array([f"d{i}" for i in range(6)]),
        "n_cells": el.astype(int) * 20,
        "keep": np.ones(n, dtype=bool),
    }


def write_profiles(path, data):
    np.savez_compressed(path / "donor_profiles.npz", **data)
    el = data["eligible"]
    cp = np.where(el[:, :, None], data["cp10k"], 0)
    weights, expr, _ = ld.profile(cp, el)
    w = pd.DataFrame(weights, columns=data["cells"], index=data["symbols"])
    w["mean_expression"] = expr
    w.iloc[::-1].to_csv(path / "weights.tsv.gz", sep="\t")


def test_subset_preserves_full_library_normalization_and_mask(tmp_path):
    data = profiles()
    write_profiles(tmp_path, data)
    labels, cells, el, cp = ld.load_profiles(tmp_path)
    assert cells == ["A", "B", "C"]
    assert labels.tolist() == ["G2", "G1", "G0"]
    np.testing.assert_allclose(cp[el], data["cp10k"][el][:, ::-1])
    np.testing.assert_equal(cp[~el], 0)


@pytest.mark.parametrize(
    ("key", "invalid", "error"),
    [
        ("cp10k", np.ones((1, 3, 3)), "cp10k"),
        ("cp10k", np.ones((6, 1, 3)), "cp10k"),
        ("cp10k", np.ones((6, 3, 2)), "cp10k"),
        ("cp10k", np.full((6, 3, 3), 5000), "exceeds"),
        ("cp10k", np.full((6, 3, 3), np.nan), "Invalid donor"),
        ("eligible", np.ones((6, 1), dtype=bool), "eligible"),
        ("eligible", np.ones((4, 3), dtype=bool), "five eligible"),
        ("n_cells", np.full((6, 3), 19), "n_cells"),
        ("donors", np.array(["d1"] * 6), "donors"),
        ("symbols", np.array(["G1", "G2", "G1"]), "symbols"),
        ("cells", np.array(["A", "", "C"]), "cells"),
        ("cells", np.array(["A", "rank", "C"]), "non-reserved"),
        ("keep", np.array([True, False, True]), "keep"),
    ],
)
def test_invalid_profile_inputs(tmp_path, key, invalid, error):
    data = profiles()
    write_profiles(tmp_path, data)
    data[key] = invalid
    np.savez_compressed(tmp_path / "donor_profiles.npz", **data)
    with pytest.raises(ValueError, match=error):
        ld.load_profiles(tmp_path)


def test_weight_genes_require_both_thresholds_in_one_lineage(tmp_path):
    data = profiles()
    del data["keep"]
    cp = data["cp10k"]
    # Mean >=0.1 in C (one of six donors), frequent detection only in B.
    cp[:, :, 0] = [0, 0.05, 0]
    cp[0, 2, 0] = 1
    write_profiles(tmp_path, data)
    with pytest.raises(ValueError, match="same lineage"):
        ld.load_profiles(tmp_path)
    # Detectable in one of five eligible A donors, mean exactly 0.1.
    cp[1, 0, 0] = 0.5
    write_profiles(tmp_path, data)
    ld.load_profiles(tmp_path)


@pytest.mark.parametrize("column", ["A", "mean_expression"])
def test_mismatched_weight_values(tmp_path, column):
    write_profiles(tmp_path, profiles())
    path = tmp_path / "weights.tsv.gz"
    weights = pd.read_csv(path, sep="\t", index_col=0)
    weights.loc["G1", column] += 0.2
    weights.to_csv(path, sep="\t")
    with pytest.raises(ValueError, match="mean_expression|Weights disagree"):
        ld.load_profiles(tmp_path)


def test_sparse_target_boost_excludes_tied_zero_genes():
    y = np.zeros(418)
    y[:20] = 1
    p = ld.target_probabilities(y)
    np.testing.assert_allclose(p[:20], 0.70 / 418 + 0.30 / 20)
    np.testing.assert_allclose(p[20:], 0.70 / 418)
    assert p.sum() == pytest.approx(1)
    for flat in (np.zeros(418), np.ones(418)):
        with pytest.raises(ValueError, match="Target"):
            ld.target_probabilities(flat)


def test_bim_mixed_chromosomes_and_numeric_ids(tmp_path):
    pytest.importorskip("scipy.sparse")
    # One marker per gene on all autosomes. An extra X row is first so that
    # resetting BIM row indices would pick a monomorphic marker from the BED.
    n = 22 * 19
    data = profiles(n)
    write_profiles(tmp_path, data)
    pos = np.tile(np.arange(19) * 41000 + 40000, 22)
    ids = [f"{i:05d}" for i in range(n)]
    chrom = np.repeat(np.arange(1, 23), 19)
    genes = pd.DataFrame(
        {
            "gene": np.arange(1, n + 1),
            "chrom": chrom,
            "start": pos - 100,
            "end": pos + 100,
            "strand": "+",
            "symbol": data["symbols"],
        }
    )
    genes.to_csv(tmp_path / "gene.loc", sep="\t", index=False, header=False)
    markers = pd.DataFrame(
        {
            "chr": ["X", *[f"chr{c:02d}" for c in chrom]],
            "id": ["99999", *ids],
            "cm": 0,
            "bp": [100, *pos],
            "a1": "A",
            "a2": "G",
        }
    )
    markers.to_csv(tmp_path / "source.bim", sep="\t", index=False, header=False)
    markers[["id"]].to_csv(tmp_path / "hm3", sep="\t", index=False)
    (tmp_path / "source.bed").write_bytes(b"\x6c\x1b\x01\x00\x00" + bytes([248, 194]) * n)
    (tmp_path / "source.fam").write_text("".join(f"0 {i} 0 0 1 -9\n" for i in range(8)))
    args = SimpleNamespace(
        output=tmp_path,
        bfile=tmp_path / "source",
        profiles=tmp_path,
        gene_loc=tmp_path / "gene.loc",
        hm3=tmp_path / "hm3",
        magma=tmp_path / "unused",
    )
    model = ld.initialize(args)
    assert model.snpids.tolist() == ids
    assert len(model.rows) == n
    assert model.cp.shape == (6, 3, n)
