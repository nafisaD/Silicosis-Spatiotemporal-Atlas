# Single-cell and spatial transcriptomics of mouse silicosis

This repository contains R and Python scripts for selected analyses in *Spatiotemporal Dynamics of Proinflammatory, Profibrotic, and Epithelial Niches During Nodule Maturation in Mouse Silicosis*.

## Data availability

- Single-cell RNA sequencing — [GSE338761](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE338761)
- Visium HD spatial transcriptomics — [GSE338837](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE338837)

## Analysis scripts

| Script | Analysis |
|---|---|
| `01_scRNA_analysis.R` | Quality control, clustering, cell-type composition and differential expression |
| `02_RNA_velocity.py` | RNA velocity in monocytes and macrophages |
| `03_STAMP_analysis.py` | Spatial topic modeling, signature scoring and enrichment analysis |
| `04_cell2location.py` | Spatial mapping of cell-type abundance |
| `05_CellPhoneDB.py` | Ligand–receptor analysis in Topics 6 and 7 |

## Usage

Run the scripts in numerical order from the repository root. Supply the input data and cell annotations in `data/`. Outputs are written to `results/`.

For CellPhoneDB, specify the abundance table and the coordinate scale for each tissue section.

```bash
python3 05_CellPhoneDB.py --abundance results/abundance.csv.gz --scale data/scale.csv
```

If coordinates are already in micrometers, replace `--scale data/scale.csv` with `--coordinates-um`.
