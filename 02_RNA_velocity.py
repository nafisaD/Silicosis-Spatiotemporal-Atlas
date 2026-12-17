"""Optional monocyte and macrophage RNA velocity."""
import pandas as pd
import scanpy as sc
import scvelo as scv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

a = sc.read_h5ad("data/velocity.h5ad")
xy = pd.read_csv("results/myeloid_umap.csv", index_col=0)
if not a.obs_names.is_unique or not xy.index.is_unique or not xy.index.isin(a.obs_names).all():
    raise ValueError("Align sample-prefixed monocyte and macrophage barcodes")
if not {"spliced", "unspliced"}.issubset(a.layers):
    raise ValueError("Both spliced and unspliced counts are required")
a = a[xy.index].copy()
a.obsm["X_umap"] = xy.to_numpy()
a.obs["celltype"] = pd.read_csv("results/obs.csv", index_col=0).loc[xy.index, "celltype"]
scv.pp.filter_and_normalize(a, min_shared_counts=20, n_top_genes=2000)
scv.pp.moments(a, n_pcs=30, n_neighbors=30)
scv.tl.recover_dynamics(a)
scv.tl.velocity(a, mode="dynamical")
scv.tl.velocity_graph(a)
scv.pl.velocity_embedding_stream(a, basis="umap", color="celltype", show=False)
plt.savefig("results/velocity.pdf", bbox_inches="tight")

# Save per-cell estimates on the same coordinates used for the stream plot.
scv.tl.velocity_confidence(a)
fields = ["celltype", "velocity_length", "velocity_confidence"]
a.obs[fields].join(xy).to_csv("results/velocity_cells.csv")
a.obs.groupby("celltype", observed=True)[fields[1:]].median().to_csv(
    "results/velocity_medians.csv")
scv.pl.scatter(a, basis="umap", color="velocity_confidence", show=False)
plt.savefig("results/velocity_confidence.pdf", bbox_inches="tight")
plt.close("all")
a.write_h5ad("results/velocity.h5ad")
