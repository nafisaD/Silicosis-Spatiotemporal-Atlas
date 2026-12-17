"""Estimate cell-type signatures and spatial abundance."""
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import matplotlib
matplotlib.use("Agg")
import torch
from cell2location.models import Cell2location, RegressionModel

out = Path("results")
device = "gpu" if torch.cuda.is_available() else "cpu"
counts = scipy.io.mmread(out / "counts.mtx").T.tocsr()
obs = pd.read_csv(out / "obs.csv", index_col=0)
var = pd.read_csv(out / "var.csv", index_col=0)
ref = ad.AnnData(counts, obs=obs, var=var)
RegressionModel.setup_anndata(ref, batch_key="orig.ident", labels_key="celltype")
reg = RegressionModel(ref)
reg.train(max_epochs=500, accelerator=device, batch_size=2500, train_size=1)
ref = reg.export_posterior(ref, sample_kwargs=dict(num_samples=1000, batch_size=2500,
                                                   accelerator=device))
reg.save(str(out / "reference_model"), overwrite=True)
types = ref.uns["mod"]["factor_names"]
cols = [f"means_per_cluster_mu_fg_{t}" for t in types]
sig = ref.varm.get("means_per_cluster_mu_fg", ref.var)[cols].copy()
sig.columns = types
sig.to_csv(out / "signatures.csv")
a = ad.read_h5ad(out / "adata_stamp_12.h5ad")
genes = np.intersect1d(a.var_names, sig.index)
a = a[:, genes].copy()
Cell2location.setup_anndata(a, batch_key="library_id", layer="counts")
model = Cell2location(a, cell_state_df=sig.loc[genes], N_cells_per_location=10,
                      detection_alpha=20)
model.train(max_epochs=10000, batch_size=8192, train_size=1, accelerator=device, devices=1)
model.save(str(out / "mapping_model"), overwrite=True)
a = model.export_posterior(a, sample_kwargs=dict(num_samples=200, batch_size=1024,
                                                 accelerator=device))
abundance = pd.DataFrame(np.asarray(a.obsm["q05_cell_abundance_w_sf"]),
                         index=a.obs_names, columns=a.uns["mod"]["factor_names"])
abundance.to_csv(out / "abundance.csv.gz")

topic = a.obs[[f"Topic{i}" for i in range(1, 13)]].idxmax(axis=1).rename("topic")
abundance.groupby([a.obs["library_id"], topic], observed=True).mean().to_csv(
    out / "niche_abundance.csv")

# Additional posterior summaries and sample-specific QC.
for key in ["means", "q95"]:
    field = f"{key}_cell_abundance_w_sf"
    if field in a.obsm:
        values = pd.DataFrame(np.asarray(a.obsm[field]), index=a.obs_names,
                              columns=abundance.columns)
        values.to_csv(out / f"abundance_{key}.csv.gz")
        del values
abundance.groupby(a.obs["sample"], observed=True).mean().to_csv(out / "abundance_by_sample.csv")
ref.obs["celltype"].value_counts().to_csv(out / "reference_counts.csv")

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

for tag, fit in [("reference", reg), ("mapping", model)]:
    fit.plot_history(1)
    plt.savefig(out / f"{tag}_history.pdf", bbox_inches="tight")
    plt.close("all")

selected = [x for x in abundance if x.startswith(
    ("Macro_Spp1", "Fibro_Grem1", "Fibro_Dcn", "Neutrophil", "AT1", "AT2"))]
with PdfPages(out / "spatial_abundance.pdf") as pdf:
    for cell in selected:
        vmax = max(float(abundance[cell].quantile(.992)), 1e-8)
        for slide in a.obs["sample"].unique():
            mask = (a.obs["sample"] == slide).to_numpy()
            xy = np.asarray(a.obsm["spatial"])[mask, :2]
            fig, ax = plt.subplots(figsize=(8, 7))
            pts = ax.scatter(*xy.T, c=abundance.loc[mask, cell], s=1, cmap="magma",
                             vmin=0, vmax=vmax, linewidths=0, rasterized=True)
            ax.invert_yaxis()
            ax.set_aspect("equal")
            ax.axis("off")
            ax.set_title(f"{slide} | {cell}")
            fig.colorbar(pts, ax=ax, label="Posterior 5th percentile")
            pdf.savefig(fig, bbox_inches="tight", dpi=300)
            plt.close(fig)
