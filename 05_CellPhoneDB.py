"""Topic-restricted CellPhoneDB analysis of spatial bins."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

TYPES = ("Fibro_Grem1", "Macro_Spp1")
N = 50000
SEED = 42


def select(weights, abundance, xy, section, n=N):
    """Require a neighbor of the other label within the same section and topic."""
    mask = weights > 0.15
    labels = abundance.argmax(axis=1)
    valid = mask & (abundance.max(axis=1) >= 0.1)
    near = np.zeros(len(valid), dtype=bool)
    for slide in np.unique(section):
        idx = np.flatnonzero(valid & (section == slide))
        groups = [idx[labels[idx] == i] for i in range(2)]
        if any(len(g) == 0 for g in groups):
            continue
        for i, g in enumerate(groups):
            distances = cKDTree(xy[groups[1-i]]).query(xy[g], k=1)[0]
            near[g] = distances < 250.0
    pools = [np.flatnonzero(near & (labels == i)) for i in range(2)]
    total = int(near.sum())
    if total < n:
        raise ValueError(f"Only {total} eligible bins for {n} requested")
    nf = n * len(pools[0]) // total
    if not 0 < nf < n:
        raise ValueError("Both cell labels must be represented")
    rng = np.random.RandomState(SEED)
    chosen = np.concatenate([rng.choice(g, size=k, replace=False)
                             for g, k in zip(pools, (nf, n - nf))])
    audit = dict(topic_bins=int(mask.sum()), assigned=int(valid.sum()), neighbors=total)
    for i, name in enumerate(TYPES):
        audit.update({name + "_assigned": int((valid & (labels == i)).sum()),
                      name + "_neighbors": len(pools[i]),
                      name + "_sampled": int((labels[chosen] == i).sum())})
    return chosen, np.array(TYPES)[labels[chosen]], audit


def read_abundance(a, path):
    if path:
        table = pd.read_csv(path, index_col=0)
    else:
        table = a.obsm["q05_cell_abundance_w_sf"]
        if not isinstance(table, pd.DataFrame):
            table = pd.DataFrame(table, index=a.obs_names, columns=a.uns["mod"]["factor_names"])
    if not table.index.is_unique or set(a.obs_names) != set(table.index):
        raise ValueError("Abundance rows must match the spatial bins")
    table = table.loc[a.obs_names]
    cols = []
    for cell in TYPES:
        names = [c for c in table if c == cell or c.endswith("_" + cell)]
        if len(names) != 1:
            raise ValueError(f"Expected one abundance column for {cell}")
        cols.extend(names)
    return table[cols].to_numpy(float)


def human_matrix(x, genes, mapping):
    """Exclude ambiguous mouse symbols and combine counts before normalization."""
    m = mapping[["mouse", "human"]].dropna().drop_duplicates()
    m = m[(m.mouse != "") & (m.human != "")]
    m = m[~m.mouse.duplicated(keep=False) & m.mouse.isin(genes)]
    if m.empty:
        raise ValueError("No matched mouse symbols")
    codes, symbols = pd.factorize(m.human, sort=True)
    projection = sparse.csr_matrix((np.ones(len(m), np.float32),
                                   (genes.get_indexer(m.mouse), codes)),
                                  shape=(len(genes), len(symbols)))
    x = sparse.csr_matrix(x, dtype=np.float32)
    if not np.isfinite(x.data).all() or (x.data < 0).any() or (x.data != np.rint(x.data)).any():
        raise ValueError("Supply nonnegative raw UMI counts")
    mapped = x @ projection
    totals = np.asarray(mapped.sum(axis=1)).ravel()
    if np.any(totals == 0):
        raise ValueError("Sample contains bins with zero mapped counts")
    normalized = mapped.multiply((1e4 / totals)[:, None])
    return normalized.T.tocsr(), symbols


def bh(values):
    p = np.asarray(values, float)
    ok = np.isfinite(p)
    if ((p[ok] < 0) | (p[ok] > 1)).any():
        raise ValueError("Invalid P value")
    idx = np.flatnonzero(ok)[np.argsort(p[ok])]
    q = np.full(p.shape, np.nan)
    adjusted = p[idx] * len(idx) / np.arange(1, len(idx)+1)
    q[idx] = np.minimum(1, np.minimum.accumulate(adjusted[::-1])[::-1])
    return q


def run_cpdb(args, folder, meta, counts):
    from cellphonedb.src.core.methods import cpdb_statistical_analysis_method as method
    res = method.call(cpdb_file_path=str(args.database), meta_file_path=str(meta),
                      counts_file_path=str(counts), counts_data="hgnc_symbol",
                      output_path=str(folder), threshold=.1, iterations=1000,
                      debug_seed=SEED, threads=8, pvalue=.05, subsampling=False)
    p = res["pvalues"]
    rows = []
    for pair in ("|".join(TYPES), "|".join(reversed(TYPES))):
        tab = p[["id_cp_interaction", "interacting_pair", pair]].copy()
        tab = tab.rename(columns={pair: "pvalue"})
        tab["pair"] = pair
        rows.append(tab)
    tests = pd.concat(rows, ignore_index=True)
    tests["FDR"] = bh(tests.pvalue)
    tests.to_csv(folder / "all_tests.csv", index=False)
    hits = tests[tests.FDR < .05].sort_values("FDR")
    hits.to_csv(folder / "significant.csv", index=False)
    if not hits.empty:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        names = hits.interacting_pair.unique()[:25]
        fig, ax = plt.subplots(figsize=(7, 8))
        for i, pair in enumerate(tests.pair.unique()):
            z = hits[(hits.pair == pair) & hits.interacting_pair.isin(names)]
            ax.scatter(np.full(len(z), i), pd.Index(names).get_indexer(z.interacting_pair),
                       s=22, c=-np.log10(z.FDR.clip(lower=.001)), vmin=1, vmax=3,
                       cmap="viridis")
        ax.set_yticks(range(len(names)), names)
        ax.set_xticks([0, 1], tests.pair.unique(), rotation=20, ha="right")
        ax.set_xlim(-.5, 1.5)
        fig.colorbar(ax.collections[0], ax=ax, label="−log10 FDR (capped at 3)")
        fig.savefig(folder / "interactions.pdf", bbox_inches="tight")
        plt.close(fig)


def main():
    import anndata as ad
    p = argparse.ArgumentParser()
    p.add_argument("--input", default="results/adata_stamp_12.h5ad")
    p.add_argument("--abundance", type=Path)
    p.add_argument("--section", default="library_id")
    p.add_argument("--mapping", default="data/mouse_human_orthologs.csv")
    p.add_argument("--database", default="cpdb_database/cellphonedb_v5.zip")
    p.add_argument("--prepare-only", action="store_true")
    p.add_argument("--topics", nargs=2, default=["Topic6", "Topic7"])
    units = p.add_mutually_exclusive_group(required=True)
    units.add_argument("--coordinates-um", action="store_true")
    units.add_argument("--scale", help="CSV with section and um_per_unit")
    args = p.parse_args()
    a = ad.read_h5ad(args.input)
    if not a.obs_names.is_unique or not a.var_names.is_unique or a.obs[args.section].isna().any():
        raise ValueError("Check bin IDs, genes and section identifiers")
    section = a.obs[args.section].astype(str).to_numpy()
    xy = np.asarray(a.obsm["spatial"], dtype=float)[:, :2].copy()
    if args.scale:
        # The conversion factor must refer to the same coordinate frame as obsm spatial.
        scale = pd.read_csv(args.scale, dtype={"section": str}).set_index("section").um_per_unit
        factors = scale.loc[section].to_numpy(float)
        if not scale.index.is_unique or np.any(factors <= 0):
            raise ValueError("One positive scale per section required")
        xy *= factors[:, None]
    q = read_abundance(a, args.abundance)
    mapping = pd.read_csv(args.mapping)
    if not np.isfinite(xy).all() or not np.isfinite(q).all() or (q < 0).any():
        raise ValueError("Check coordinates and abundance")
    for topic in args.topics:
        folder = Path("results/CellPhoneDB") / topic
        folder.mkdir(exist_ok=True, parents=True)
        weights = a.obs[topic].to_numpy(float)
        if not np.isfinite(weights).all():
            raise ValueError("Invalid topic weights")
        idx, labels, stats = select(weights, q, xy, section)
        pd.DataFrame([stats]).to_csv(folder / "selection.csv", index=False)
        ids = a.obs_names[idx]
        meta = folder / f"{topic.lower()}_spatial_sampled_meta.txt"
        counts = folder / f"{topic.lower()}_spatial_sampled_counts.txt"
        pd.DataFrame({"Cell": ids, "cell_type": labels}).to_csv(meta, sep="\t", index=False)
        matrix, symbols = human_matrix(a.layers["counts"][idx], a.var_names, mapping)
        with counts.open("w") as handle:
            for start in range(0, len(symbols), 64):
                block = slice(start, start+64)
                frame = pd.DataFrame(matrix[block].toarray(), index=symbols[block], columns=ids)
                frame.to_csv(handle, sep="\t", header=start == 0, index_label="Gene")
        if not args.prepare_only:
            run_cpdb(args, folder, meta, counts)


if __name__ == "__main__":
    main()
