#!/usr/bin/env python
"""SpaRWalk v4-dev | Step 1b: GRNBoost2 importance per cell type, averaged over repeated runs.

For each target gene, arboreto's GRNBoost2 regressor (stochastic gradient boosting with
early stopping; arboreto.core SGBM settings) is fitted on the cell type's TFs, giving one
importance per (TF, target). The full fit is repeated with different random seeds (default
20 runs) and importances are averaged (a pair absent from a run counts as 0). Pairs with zero
mean importance are not written. Dask is bypassed: targets are parallelised with joblib and
arboreto.core.infer_partial_network is called directly (same algorithm and settings).
Output: <tag>_importance.tsv.gz with columns tf, target, importance, n_runs_nonzero, and
<tag>_grnboost2_meta.txt (status=ok, run settings).
A cell type with fewer than 2 candidate TFs after the step-1a gene filter cannot be modelled:
it gets an empty importance table (header only) and status=fewer_than_2_tfs in its meta file,
so that the runner gives it no GRN (no propagation) instead of stopping on a missing file.
"""
import argparse, gzip, os, sys, time
import numpy as np, pandas as pd
from scipy.io import mmread
from joblib import Parallel, delayed
from arboreto import core as ac

IMPORTANCE_COLUMNS = ["tf", "target", "importance", "n_runs_nonzero"]


def mtx_n_rows(path):
    """Row count (cells) from a Matrix Market header; works for matrices with 0 columns."""
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith("%"):
                return int(line.split()[0])
    return -1


def one_target(tf_mat, tf_names, gene, y, seed):
    df = ac.infer_partial_network(regressor_type="GBM", regressor_kwargs=ac.SGBM_KWARGS,
                                  tf_matrix=tf_mat, tf_matrix_gene_names=tf_names,
                                  target_gene_name=gene, target_gene_expression=y,
                                  include_meta=False, early_stop_window_length=ac.EARLY_STOP_WINDOW_LENGTH,
                                  seed=seed)
    return df


def run_celltype(indir, tag, outdir, n_runs, n_jobs, base_seed, max_targets):
    mtx = os.path.join(indir, f"{tag}_cells_x_genes.mtx")
    genes = [g.strip() for g in open(os.path.join(indir, f"{tag}_genes.txt"))]
    tfs = [g.strip() for g in open(os.path.join(indir, f"{tag}_tfs.txt")) if g.strip()]
    gidx = {g: i for i, g in enumerate(genes)}
    tfs = [t for t in tfs if t in gidx]
    if len(tfs) < 2:
        # Not modelled: empty importance table + reason, read by the runner as "no GRN".
        pd.DataFrame(columns=IMPORTANCE_COLUMNS).to_csv(
            os.path.join(outdir, f"{tag}_importance.tsv.gz"), sep="\t", index=False, compression="gzip")
        with open(os.path.join(outdir, f"{tag}_grnboost2_meta.txt"), "w") as fh:
            fh.write(f"status=fewer_than_2_tfs\ncells={mtx_n_rows(mtx)}\ngenes={len(genes)}\ntfs={len(tfs)}\npairs=0\n")
        print(f"[{tag}] fewer than 2 TFs ({len(tfs)}): not modelled, wrote an empty importance table (no GRN)", flush=True)
        return
    X = mmread(mtx).tocsc()
    Xd = X.toarray().astype(np.float32)
    tf_mat = Xd[:, [gidx[t] for t in tfs]]
    targets = genes if max_targets <= 0 else list(pd.Series(genes).sample(n=min(max_targets, len(genes)), random_state=base_seed))
    acc = {}; nz = {}
    t0 = time.time()
    for r in range(n_runs):
        seed = base_seed + r
        res = Parallel(n_jobs=n_jobs, batch_size=8)(
            delayed(one_target)(tf_mat, tfs, g, Xd[:, gidx[g]], seed) for g in targets)
        for df in res:
            if df is None or len(df) == 0:
                continue
            for tf, tg, imp in zip(df["TF"].values, df["target"].values, df["importance"].values):
                if imp > 0:
                    k = (tf, tg); acc[k] = acc.get(k, 0.0) + float(imp); nz[k] = nz.get(k, 0) + 1
        print(f"[{tag}] run {r + 1}/{n_runs} done ({time.time() - t0:.0f}s, pairs so far {len(acc)})", flush=True)
    out = pd.DataFrame([(k[0], k[1], v / n_runs, nz[k]) for k, v in acc.items()],
                       columns=IMPORTANCE_COLUMNS)
    out = out[out.tf != out.target].sort_values(["target", "importance"], ascending=[True, False])
    out.to_csv(os.path.join(outdir, f"{tag}_importance.tsv.gz"), sep="\t", index=False, compression="gzip")
    with open(os.path.join(outdir, f"{tag}_grnboost2_meta.txt"), "w") as fh:
        fh.write(f"status=ok\ncells={Xd.shape[0]}\ngenes={len(genes)}\ntfs={len(tfs)}\ntargets={len(targets)}\nruns={n_runs}\nbase_seed={base_seed}\n"
                 f"regressor=GBM\nkwargs={ac.SGBM_KWARGS}\nearly_stop_window={ac.EARLY_STOP_WINDOW_LENGTH}\npairs={len(out)}\nseconds={time.time() - t0:.0f}\n")
    print(f"[{tag}] wrote {len(out)} pairs", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--in-dir", required=True); p.add_argument("--out-dir", required=True)
    p.add_argument("--cell-types", default="", help="comma-separated tags; default: all in export_summary.tsv")
    p.add_argument("--runs", type=int, default=20); p.add_argument("--n-jobs", type=int, default=32)
    p.add_argument("--seed", type=int, default=20261104)
    p.add_argument("--max-targets", type=int, default=0, help=">0 only for smoke tests")
    a = p.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    summ = pd.read_csv(os.path.join(a.in_dir, "export_summary.tsv"), sep="\t")
    tags = [t for t in a.cell_types.split(",") if t] or list(summ.tag)
    for tag in tags:
        run_celltype(a.in_dir, tag, a.out_dir, a.runs, a.n_jobs, a.seed, a.max_targets)
