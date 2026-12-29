"""Real LD and donor resampling stress tests. Run as python -m validation.benchmark_genotypes."""

import argparse
import hashlib
import json
import multiprocessing as mp
import shutil
import subprocess
import tempfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from celltogwas import run_block_gene_enrichment
from celltogwas.adaptive import _holm
from validation.breast_panel import check_results, read_scores

covs = ["log_length", "log_nsnp", "log_nparam", "expr", "expr_sq"]
SEED = 150412
SCENARIOS = {
    "null": (504, 100000, 0.0),
    "polygenic_background": (180, 100000, 0.01),
    "housekeeping": (180, 100000, 0.01),
    "low_N": (117, 20000, 0.005),
    "high_N": (117, 100000, 0.005),
    "high_h2": (117, 100000, 0.025),
    "donor_boot": (117, 100000, 0.025),
    "collinear": (117, 100000, 0.025),
    "hk_interference": (117, 100000, 0.025),
    "sparse": (117, 100000, 0.025),
}


def dosage_lookup():
    """PLINK 1 SNP-major little-endian two-bit calls. Use count of A2 for unsigned tests."""
    return np.array([0.0, np.nan, 1.0, 2.0])[
        np.right_shift(np.arange(256)[:, None], [0, 2, 4, 6]) & 3
    ]


def partition_blocks(chrom, positions):
    """Partition sorted SNPs by autosome and Mb. Reject noncontiguous repeated blocks."""
    chrom = np.asarray(chrom)
    positions = np.asarray(positions)
    if chrom.ndim != 1 or positions.shape != chrom.shape or not len(positions):
        raise ValueError("Expected nonempty SNP chromosome and position vectors of equal length")
    for values in (chrom, positions):
        if values.dtype.kind not in "iu" or (values <= 0).any():
            raise ValueError("Positive integer coordinates required")
    if (
        np.any(chrom > 22)
        or np.any(np.diff(chrom.astype(float)) < 0)
        or np.any((chrom[1:] == chrom[:-1]) & (positions[1:] < positions[:-1]))
    ):
        raise ValueError("Expected sorted autosomes with sorted coordinates")
    cuts = (
        np.flatnonzero(
            (chrom[1:] != chrom[:-1]) | (positions[1:] // 1000000 != positions[:-1] // 1000000)
        )
        + 1
    )
    return np.split(np.arange(len(positions)), cuts)


def project_signal(R, L, b, h2, N, noise):
    """Standardized summary Z with noise covariance R and genetic variance h2."""
    if N <= 0 or not 0 <= h2 < 1:
        raise ValueError("Expected N > 0 and 0 <= h2 < 1")
    var = b @ (R @ b)
    if h2 and (not np.isfinite(var) or var <= 0):
        raise ValueError("Nonpositive genetic variance")
    effect = b * np.sqrt(h2 / var) if h2 else np.zeros_like(b)
    return L @ noise + np.sqrt(N) * (R @ effect)


def profile(cp, el):
    x = cp.sum(axis=0) / el.sum(axis=0)[:, None]
    det = (cp > 0).sum(axis=0) / el.sum(axis=0)[:, None]
    w = x / np.maximum(1e-12, x.max(axis=0))
    tau = np.clip((1 - w).sum(axis=0) / (len(w) - 1), 0, 1)
    return (w * tau * (det >= 0.2)).T, np.log1p(x.mean(axis=0)), tau


def initialize(args):
    D = args.output

    def prefix(ext):
        return Path(str(args.bfile) + "." + ext)

    rng = np.random.default_rng(SEED)
    w = pd.read_csv(args.profiles / "weights.tsv.gz", sep="\t", index_col=0)
    g = pd.read_csv(
        args.gene_loc,
        sep=r"\s+",
        header=None,
        names=["gene", "chrom", "start", "end", "strand", "symbol"],
        dtype={"gene": str, "chrom": str},
        keep_default_na=False,
    )
    g = g[g.chrom.isin(map(str, range(1, 23)))]
    g = g[~g.symbol.duplicated(False) & ~g.gene.duplicated(False) & g.symbol.isin(w.index)].copy()
    g["chrom"] = g.chrom.astype(int)
    g = g.sort_values(["chrom", "start"])
    snp = pd.read_csv(prefix("bim"), sep=r"\s+", names=["chr", "id", "cm", "bp", "a1", "a2"])
    hm3 = pd.read_csv(args.hm3, sep=r"\s+").iloc[:, 0]
    marker_count = len(snp)
    snp = snp[snp.id.isin(hm3) & ~snp.id.duplicated(False)]
    fam = prefix("fam")
    n = len(fam.read_text().splitlines())
    if n < 3:
        raise ValueError("At least three reference subjects are required")
    size = (n + 3) // 4
    with prefix("bed").open("rb") as binary:
        if (
            binary.read(3) != b"\x6c\x1b\x01"
            or prefix("bed").stat().st_size != 3 + size * marker_count
        ):
            raise ValueError("BED must be SNP-major and conform to FAM and BIM")
    m = np.memmap(prefix("bed"), dtype=np.uint8, mode="r", offset=3).reshape(-1, size)
    codes = dosage_lookup()
    chroms = []
    for c, b in g.groupby("chrom"):
        s = snp[snp.chr == c].sort_values("bp")
        pos = s.bp.to_numpy()
        ok = -1
        candidates = []
        for r in b.itertuples():
            lo, hi = r.start - 10000, r.end + 10000
            if lo <= ok or lo // 1000000 != hi // 1000000:
                continue
            k = np.arange(np.searchsorted(pos, lo), np.searchsorted(pos, hi, side="right"))
            if not len(k):
                continue
            selected = s.index.values[k]
            X = codes[m[selected]].reshape(len(k), -1)[:, :n]
            maf = np.nanmean(X, axis=1) * 0.5
            use = np.flatnonzero((maf >= 0.05) & (maf <= 0.95) & (np.isnan(X).mean(axis=1) < 0.05))
            if not len(use):
                continue
            if len(use) > 16:
                use = np.sort(rng.choice(use, 16, replace=False))
            X = X[use].copy()
            X = np.nan_to_num(X - np.nanmean(X, axis=1, keepdims=True))
            X /= np.linalg.norm(X, axis=1, keepdims=True)
            assert np.isfinite(X).all()
            candidates.append((r, selected[use], X))
            ok = hi
        take = np.sort(rng.choice(len(candidates), min(len(candidates), 120), replace=False))
        if len(take) < 19:
            raise ValueError(f"Only {len(take)} genes on chromosome {c}")
        chroms.extend([candidates[i] for i in take])
    rows = g.loc[[r.Index for r, _, _ in chroms]].reset_index(drop=True)
    if rows.chrom.nunique() != 22:
        raise ValueError("Missing autosomes")
    rows["nsnp"] = [len(j) for _, j, _ in chroms]
    sel = np.concatenate([j for r, j, x in chroms])
    assert len(np.unique(sel)) == len(sel)
    chosen = snp.loc[sel]
    chosen.to_csv(D / "ref.bim", sep="\t", index=False, header=False)
    shutil.copyfile(fam, D / "ref.fam")
    (D / "ref.bed").write_bytes(b"\x6c\x1b\x01" + m[sel].tobytes())
    snpids = chosen.id.to_numpy(str)
    with (D / "sim.genes.annot").open("w") as f:
        f.write("# window_up = 10000\n# window_down = 10000\n")
        for r, j, _ in chroms:
            f.write(
                f"{r.gene}\t{r.chrom}:{r.start - 10000}:{r.end + 10000}\t"
                + "\t".join(snp.loc[j].id)
                + "\n"
            )
    import scipy.sparse as sp

    X = np.concatenate([x for _, _, x in chroms])
    mats = []
    roots = []
    for ids in partition_blocks(chosen.chr, chosen.bp):
        block = X[ids] @ X[ids].T
        val, vec = np.linalg.eigh(block)
        roots.append(vec * np.sqrt(val.clip(min=0)))
        mats.append(block)
    R = sp.block_diag(mats, format="csr")
    L = sp.block_diag(roots, format="csr")
    assert np.max(np.abs((L @ L.T - R).data), initial=0) < 1e-8
    with np.load(args.profiles / "donor_profiles.npz", allow_pickle=False) as source:
        data = {k: source[k] for k in ("eligible", "cp10k", "cells", "symbols")}
    ix = pd.Index(data["symbols"]).get_indexer(rows.symbol)
    if ix.min() < 0:
        raise ValueError("Profile missing a required gene")
    el = data["eligible"]
    if el.dtype.kind != "b" or el.ndim != 2 or el.shape[1] < 2 or el.sum(axis=0).min() < 5:
        raise ValueError("Expected at least two lineages with five eligible donors per lineage")
    cp = np.where(el[:, :, None], data["cp10k"][:, :, ix].astype(float), 0)
    if not np.isfinite(cp).all() or np.any(cp < 0):
        raise ValueError("Invalid donor expression")
    weights, m, tau = profile(cp, el)
    cells = list(data["cells"].astype(str))
    np.testing.assert_allclose(weights, w.loc[rows.symbol, cells].values, atol=5e-6)
    rows[cells] = weights
    rows["expr"] = m
    rows["tau"] = tau
    rows.to_csv(D / "sim_genes.tsv", sep="\t", index=False, float_format="%.8g")
    gind = np.repeat(np.arange(len(rows)), rows.nsnp.to_numpy())
    pairs = sp.triu(R, k=1).tocoo()
    report = {
        "n": n,
        "genes": len(rows),
        "snps": len(sel),
        "blocks": len(mats),
        "linked_pairs_r2_gt_02": int((pairs.data**2 > 0.2).sum()),
        "cross_gene_pairs_r2_gt_02": int(
            ((pairs.data**2 > 0.2) & (gind[pairs.row] != gind[pairs.col])).sum()
        ),
        "max_corr": float(np.triu(np.corrcoef(weights.T), 1).max()),
    }
    print(report)
    (D / "sim_audit.json").write_text(json.dumps(report, indent=2))
    return SimpleNamespace(
        R=R,
        L=L,
        rows=rows,
        snpids=snpids,
        cells=cells,
        cp=cp,
        el=el,
        weights=weights,
        m=m,
        tau=tau,
        exe=args.magma,
        D=D,
    )


def simulate(job, model, cache, d):
    from scipy.stats import norm

    R, L, rows, snpids, cells, cp, el, weights, m, tau, exe, D = (
        model.R,
        model.L,
        model.rows,
        model.snpids,
        model.cells,
        model.cp,
        model.el,
        model.weights,
        model.m,
        model.tau,
        model.exe,
        model.D,
    )
    scenario, i, N, h2 = job
    rng = np.random.default_rng(SEED + i)
    target = i % len(cells)
    y = weights[:, target]
    W = weights.copy()
    expr = m.copy()
    boot = np.random.default_rng(SEED + 5000 + i)
    if scenario in ["donor_boot", "collinear", "hk_interference"]:
        for _ in range(100):
            take = boot.integers(0, len(el), len(el))
            if el[take].sum(axis=0).min() >= 3:
                break
        else:
            raise ValueError("No bootstrap with three observations per lineage")
        W, expr, _ = profile(cp[take], el[take])
    if scenario == "collinear":
        other = (target + 1) % len(cells)
        W[:, other] = 0.85 * W[:, target] + 0.15 * W[:, other]
    # Background is gene-uniform, one random SNP per causal gene.
    w = np.ones(len(y)) / len(y)
    if scenario in ["polygenic_background", "null"]:
        p = w
    elif scenario == "housekeeping":
        hk = (m >= np.quantile(m, 0.8)) & (tau <= np.median(tau))
        if not hk.any():
            raise ValueError("No broad high-expression genes")
        p = 0.6 * w + 0.4 * hk / hk.sum()
    else:
        # A positive gene has elevated chance of affecting the trait, not a chosen causal allele direction.
        q = y >= np.quantile(y, 0.9)
        p = 0.70 * w + 0.30 * q / q.sum()
    count = 24 if scenario == "sparse" else 240
    genes = rng.choice(len(y), count, replace=False, p=p)
    offsets = np.r_[0, rows.nsnp.to_numpy().cumsum()[:-1]]
    ix = offsets[genes] + rng.integers(rows.nsnp.to_numpy()[genes])
    b = np.zeros(len(snpids))
    b[ix] = rng.standard_normal(count)

    if scenario == "hk_interference":
        broad = (m >= np.quantile(m, 0.8)) & (tau <= np.median(tau))
        W[broad, :] = 0.8 + 0.2 * W[broad, :]
    z = project_signal(R, L, b, h2, N, rng.standard_normal(len(b)))
    if not np.isfinite(z).all():
        raise ValueError("Nonfinite simulated Z")
    key = (N, hashlib.sha256(z.tobytes()).hexdigest())
    d = d / key[1]
    d.mkdir(exist_ok=True)
    path = d / "data.tsv"
    pp = np.maximum(1e-290, 2 * norm.sf(np.abs(z)))
    if key not in cache:
        path.write_text(
            "SNP\tP\n" + "".join(f"{s}\t{v:.10g}\n" for s, v in zip(snpids, pp, strict=True))
        )
        cmd = [
            exe,
            "--bfile",
            D / "ref",
            "--pval",
            path,
            f"N={N}",
            "--gene-annot",
            D / "sim.genes.annot",
            "--out",
            d / "gene",
        ]
        with (d / "gene.console").open("w") as f:
            subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=True)
        cache.add(key)
    q = read_scores(d / "gene.genes.out", d / "gene.genes.raw").loc[rows.gene]
    np.testing.assert_array_equal(q.NSNPS.values, rows.nsnp.values)
    frame = pd.DataFrame(
        dict(
            gene=rows.gene,
            chrom=rows.chrom.astype(str),
            pos=rows.start - 1,
            z=q.ZSTAT.values,
            log_length=np.log1p(rows.end - rows.start + 1),
            log_nsnp=np.log1p(q.NSNPS.values),
            log_nparam=np.log1p(q.NPARAM.values),
            expr=expr,
            expr_sq=expr**2,
        )
    )
    frame[cells] = W
    a = (
        run_block_gene_enrichment(
            frame,
            cell_types=cells,
            covariates=covs,
            n_permutations=199,
            exact_p=True,
            magma_raw=d / "gene.genes.raw",
        )
        .table.set_index("cell_type")
        .loc[cells]
    )
    frame[["gene", *covs, *cells]].to_csv(d / "cov.tsv", sep="\t", index=False)
    cmd = [
        exe,
        "--gene-results",
        d / "gene.genes.raw",
        "--gene-covar",
        d / "cov.tsv",
        "missing-values=drop",
        "--model",
        "direction-covar=greater",
        "condition-residualize=" + ",".join(covs),
        "--out",
        d / "prop",
    ]
    with (d / "prop.console").open("w") as f:
        subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=True)
    other = check_results(d / "prop.gsa.out", cells, len(frame)).set_index("cell_type").loc[cells]
    result = []
    for key, pv in [("Block", a.p_block.to_numpy()), ("MAGMA", other.p_magma.to_numpy())]:
        result.append(
            dict(
                scenario=scenario,
                run=i,
                N=N,
                h2=h2,
                method=key,
                target=cells[target],
                n_causal=count if h2 else 0,
                p=pv[target],
                any_holm=(_holm(pv) <= 0.05).any(),
                target_holm=_holm(pv)[target] <= 0.05,
                rank=1 + (pv < pv[target]).sum() + 0.5 * ((pv == pv[target]).sum() - 1),
                all_nominal=(pv <= 0.05).mean(),
                **dict(zip(cells, pv, strict=True)),
            )
        )
    return result


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(4 * 1024 * 1024), b""):
            sha.update(part)
    return sha.hexdigest()


def jobs_by_draw(scenarios, limit=None):
    if not scenarios or len(set(scenarios)) != len(scenarios) or (limit is not None and limit < 1):
        raise ValueError("Use distinct scenarios and a positive limit")
    count = max(SCENARIOS[key][0] for key in scenarios)
    return [
        [(key, i, N, h) for key in scenarios for n, N, h in [SCENARIOS[key]] if i < n]
        for i in range(min(count, limit or count))
    ]


def run_draw(jobs):
    path = MODEL.D / f"draw_{jobs[0][1]:04d}.tsv"
    if path.is_file():
        old = pd.read_csv(path, sep="\t", keep_default_na=False)
        expected = {(name, i, m) for name, i, _, _ in jobs for m in ["Block", "MAGMA"]}
        if (
            len(old) != len(expected)
            or set(zip(old.scenario, old.run, old.method, strict=True)) != expected
        ):
            raise ValueError(f"Incomplete checkpoint: {path}")
        if digest(path) != path.with_suffix(".sha256").read_text().strip():
            raise ValueError(f"Checksum mismatch: {path}")
        return path
    result = []
    cache = set()
    with tempfile.TemporaryDirectory(dir=MODEL.D) as temp:
        for job in jobs:
            result.extend(simulate(job, MODEL, cache, Path(temp)))
    tmp = path.with_suffix(".pending")
    pd.DataFrame(result).to_csv(tmp, index=False, sep="\t")
    path.with_suffix(".sha256").write_text(digest(tmp))
    tmp.replace(path)
    return path


def main():
    import scipy

    import celltogwas.block as block

    global MODEL
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["magma", "bfile", "gene-loc", "hm3", "profiles", "output"]:
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--scenarios", nargs="+", choices=list(SCENARIOS), default=list(SCENARIOS))
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Expected at least one worker")
    if args.workers > 1 and "fork" not in mp.get_all_start_methods():
        parser.error("Parallel mode requires POSIX fork")
    jobs = jobs_by_draw(args.scenarios, args.limit)
    args.magma = args.magma.resolve()
    args.output = args.output.resolve()
    output = args.output
    output.mkdir(exist_ok=True, parents=True)
    files = [
        args.magma,
        args.hm3,
        args.gene_loc,
        args.profiles / "weights.tsv.gz",
        args.profiles / "donor_profiles.npz",
        *[Path(str(args.bfile) + "." + x) for x in ["bim", "bed", "fam"]],
        Path(__file__),
        Path(block.__file__),
        Path(__file__).with_name("breast_panel.py"),
    ]
    cfg = dict(
        sha256=[digest(p) for p in files],
        jobs=jobs,
        numpy=np.__version__,
        pandas=pd.__version__,
        scipy=scipy.__version__,
    )
    meta = json.dumps(cfg, indent=2)
    protocol = output / "benchmark.json"
    if protocol.exists():
        if protocol.read_text() != meta:
            raise ValueError("Protocol changed; choose an empty directory")
    elif any(output.iterdir()):
        raise ValueError("Expected empty benchmark directory")
    else:
        protocol.write_text(meta)
    MODEL = initialize(args)
    if args.workers == 1:
        paths = list(map(run_draw, jobs))
    else:
        with mp.get_context("fork").Pool(args.workers) as pool:
            paths = list(pool.imap(run_draw, jobs))
    out = pd.concat([pd.read_csv(p, sep="\t", keep_default_na=False) for p in paths])
    out.sort_values(["scenario", "run", "method"]).to_csv(
        output / "simulations.tsv", sep="\t", index=False
    )
    print(f"Completed {len(out) // 2} paired comparisons")


if __name__ == "__main__":
    main()
