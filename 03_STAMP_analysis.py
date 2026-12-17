"""Prepare 8-um bins, fit the reference and summarize spatial programs."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import squidpy as sq
import sctm

p = argparse.ArgumentParser()
p.add_argument("--device", default="cuda:0")
p.add_argument("--enrich", action="store_true")
args = p.parse_args()
out = Path("results")
out.mkdir(exist_ok=True)
a = sc.read_h5ad("data/spatial.h5ad")
if not a.obs_names.is_unique or not a.var_names.is_unique or a.obs["sample"].isna().any():
    raise ValueError("Check sample labels, bin IDs and mouse gene symbols")
sc.pp.filter_cells(a, min_genes=50)
sc.pp.filter_cells(a, min_counts=100)
keep = pd.Index(Path("data/genes.txt").read_text().splitlines())
a = a[:, a.var_names.isin(keep)].copy()
if "library_id" not in a.obs:
    a.obs["library_id"] = a.obs["sample"]
a.obs["library_id"] = a.obs["library_id"].astype("category")
if a.obs["library_id"].isna().any():
    raise ValueError("Missing section IDs")
a.obs["sample"].value_counts().to_csv(out / "bin_counts.csv")
a.layers["counts"] = a.X.copy()
sq.gr.spatial_neighbors(a, library_key="library_id", coord_type="grid", n_rings=2)


def features(n):
    sctm.pp.batch_highly_variable_genes(a, n_top_genes=n, layer="counts",
                                       subset=False, batch_key="library_id")
    ids = a.var_names[a.var.highly_variable]
    if len(ids) != n:
        raise ValueError("Check batch HVG selection")
    pd.Series(ids, name="gene").to_csv(out / f"hvg_{n}.csv", index=False)
    return ids

def topic_maps(weights, beta):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    topics = sorted(weights.columns, key=lambda t: int(t.replace("Topic", "").strip()))
    colors = {t: plt.get_cmap("tab20")(i) for i, t in enumerate(topics)}
    calls = weights.idxmax(axis=1).rename("Type")
    sample = a.obs["library_id"]
    pd.concat([sample, calls], axis=1).to_csv(out / "Type_annotations.csv")
    pd.crosstab(sample, calls, normalize="index").to_csv(out / "topic_fractions.csv")
    weights.groupby(sample, observed=True).mean().to_csv(out / "mean_topic_weights.csv")
    signatures = {t: beta[t].nlargest(100).index for t in topics}
    pd.DataFrame(signatures).to_csv(out / "topic_signature_genes.csv", index=False)

    with PdfPages(out / "spatial_topics.pdf") as pdf:
        for slide in sample.unique():
            mask = (sample == slide).to_numpy()
            xy = np.asarray(a.obsm["spatial"])[mask, :2]
            labels = calls[mask].to_numpy()
            fig, ax = plt.subplots(figsize=(11, 8))
            for t in topics:
                pts = xy[labels == t]
                if len(pts):
                    ax.scatter(*pts.T, c=[colors[t]], s=1, linewidths=0,
                               label=t, rasterized=True)
            ax.invert_yaxis()
            ax.set_aspect("equal")
            ax.axis("off")
            ax.set_title(str(slide))
            ax.legend(loc="center left", bbox_to_anchor=(1, .5), ncol=2,
                      markerscale=6, frameon=False)
            pdf.savefig(fig, bbox_inches="tight", dpi=300)
            plt.close(fig)

def fit(ids, k, seed, file):
    sctm.seed.seed_everything(seed)
    model = sctm.stamp.STAMP(a[:, ids], k, layer="counts", mode="sign",
                             categorical_covariate_keys=["library_id"], gene_likelihood="poisson")
    model.train(device=args.device, early_stop=True, batch_size=8192)
    beta = model.get_feature_by_topic()
    beta.to_csv(out / file)
    w = model.get_cell_by_topic()
    if set(w.columns) != set(beta.columns) or len(w.columns) != k:
        raise ValueError("Topic labels do not agree between weights and beta")
    if not w.index.equals(a.obs_names):
        raise ValueError("Check STAMP bin identifiers")
    a.obs[w.columns] = w
    w.to_csv(out / "weights.csv.gz")
    model.save(str(out / "model.pt"))
    topic_maps(w, beta)

fit(features(6000), 12, 0, "beta_12topics.csv")
a.write_h5ad(out / "adata_stamp_12.h5ad")

# Section-specific centroids in native image units.
from scipy.spatial.distance import pdist, squareform
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
beta_cols = pd.read_csv(out / "beta_12topics.csv", index_col=0, nrows=0).columns
topic = a.obs[beta_cols].idxmax(axis=1).rename("topic")
sample = a.obs["library_id"].rename("sample")
xy = pd.DataFrame(np.asarray(a.obsm["spatial"])[:, :2], index=a.obs_names, columns=["x","y"])
centers = xy.groupby([sample, topic], observed=True).mean()
centers.to_csv(out / "centers.csv")
for slide, c in centers.groupby(level=0, observed=True):
    names = c.index.get_level_values(1)
    d = pd.DataFrame(squareform(pdist(c)), index=names, columns=names)
    d.to_csv(out / f"distance_{slide}.csv")
    fig, ax = plt.subplots(figsize=(7, 6))
    fig.colorbar(ax.imshow(d, cmap="viridis"), ax=ax)
    ax.set_xticks(range(len(d)), names, rotation=90)
    ax.set_yticks(range(len(d)), names)
    fig.savefig(out / f"distance_{slide}.pdf", bbox_inches="tight")
    plt.close(fig)

beta = pd.read_csv(out / "beta_12topics.csv", index_col=0)
sc.pp.normalize_total(a, target_sum=10000)
sc.pp.log1p(a)
scores = pd.DataFrame({"sample": sample, "topic": topic})
for t in beta:
    sc.tl.score_genes(a, beta[t].nlargest(100).index.tolist(), ctrl_size=100,
                      score_name=t, use_raw=False)
    scores[t] = a.obs[t]
scores.to_csv(out / "bin_scores.csv.gz")

# Report both the sample and the assigned niche for each aggregate.
scores.groupby(["sample", "topic"], observed=True).size().to_csv(out / "niche_sizes.csv")
means = scores.groupby("sample", observed=True)[list(beta)].mean()
means.to_csv(out / "signature_scores_by_sample.csv")
fig, ax = plt.subplots(figsize=(10, 4))
limit = max(np.abs(means.to_numpy()).max(), 1e-8)
im = ax.imshow(means, aspect="auto", cmap="RdBu_r", vmin=-limit, vmax=limit)
ax.set_xticks(range(len(means.columns)), means.columns, rotation=60)
ax.set_yticks(range(len(means)), means.index)
fig.colorbar(im, ax=ax, label="Mean signature score")
fig.savefig(out / "signature_scores.pdf", bbox_inches="tight")
plt.close(fig)

# Online enrichment is optional and does not affect niche calculations.
if args.enrich:
    import gseapy as gp
    from matplotlib.backends.backend_pdf import PdfPages
    libraries = ["GO_Biological_Process_2023", "GO_Molecular_Function_2023",
                 "GO_Cellular_Component_2023", "KEGG_2019_Mouse"]
    sets = {t: beta[t].nlargest(100).index.tolist() for t in beta}
    for file in Path("results/gene_lists").glob("*.txt"):
        if file.stat().st_size:
            sets["DE_" + file.stem] = file.read_text().splitlines()
    summary = []
    with PdfPages(out / "enrichment.pdf") as pdf:
        for name, genes in sets.items():
            for library in libraries:
                res = gp.enrichr(gene_list=genes, gene_sets=library, organism="Mouse", outdir=None)
                tab = res.results.sort_values("Adjusted P-value")
                tab.to_csv(out / f"{name}_{library}.csv", index=False)
                hit = tab[tab["Adjusted P-value"] < .05]
                summary.append([name, library, len(hit)])
                if hit.empty:
                    continue
                top = hit.head(10).iloc[::-1]
                fig, ax = plt.subplots(figsize=(8, 5))
                ax.barh(top.Term, -np.log10(top["Adjusted P-value"].clip(lower=1e-300)),
                        color="#357a81")
                ax.set(title=f"{name} | {library}", xlabel="−log10 adjusted P")
                pdf.savefig(fig, bbox_inches="tight")
                plt.close(fig)
    pd.DataFrame(summary, columns=["signature", "library", "significant_terms"]).to_csv(
        out / "enrichment_summary.csv", index=False)
