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
