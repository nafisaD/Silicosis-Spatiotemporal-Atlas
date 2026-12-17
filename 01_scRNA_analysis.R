library(Seurat)
library(harmony)
dir.create("results", showWarnings = FALSE)
out <- "results"
samples <- list.dirs("data/10x", full.names = FALSE, recursive = FALSE)
labels <- read.csv("data/cells.csv", row.names = 1, check.names = FALSE)
stopifnot(length(samples) > 1, all(c("celltype","lineage") %in% names(labels)))
library(ggplot2)
library(patchwork)
set.seed(123)

# Use archived classifications unless a per-library parameter table is supplied.
params <- if (file.exists("data/doublet_params.csv")) {
  read.csv("data/doublet_params.csv", row.names = 1)
} else NULL

classify <- function(x, id) {
  if (is.null(params)) return(labels[colnames(x), "classification"])
  stopifnot(id %in% rownames(params))
  cfg <- params[id, ]
  stopifnot(cfg$nExp > 0, cfg$nExp < ncol(x), cfg$pK > 0, cfg$pK < 1,
            cfg$pN > 0, cfg$pN < 1, cfg$pcs >= 2)
  # A v3 RNA assay supports the slot-based DoubletFinder 2.0.3 interface.
  z <- CreateSeuratObject(LayerData(x, assay = "RNA", layer = "counts"),
                          assay = "RNA", project = id)
  if ("doubletFinder_v3" %in% getNamespaceExports("DoubletFinder")) {
    z[["RNA"]] <- as(z[["RNA"]], "Assay")
  }
  z <- NormalizeData(z)
  z <- FindVariableFeatures(z, nfeatures = 2000)
  z <- RunPCA(ScaleData(z), npcs = max(30, cfg$pcs))
  fn <- if ("doubletFinder_v3" %in% getNamespaceExports("DoubletFinder")) {
    getExportedValue("DoubletFinder", "doubletFinder_v3")
  } else getExportedValue("DoubletFinder", "doubletFinder")
  z <- fn(z, PCs = seq_len(cfg$pcs), pN = cfg$pN, pK = cfg$pK,
          nExp = cfg$nExp, sct = FALSE)
  name <- grep("^DF.classifications", names(z[[]]), value = TRUE)
  stopifnot(length(name) == 1)
  as.character(z[[]][colnames(x), name])
}

qc <- list()
qc_stats <- function(x) {
  data.frame(cells = ncol(x), median_genes = median(x$nFeature_RNA),
             median_UMI = median(x$nCount_RNA), median_mito = median(x$mito))
}

if (is.null(params)) stopifnot("classification" %in% names(labels))
objects <- list()
for (id in samples) {
  counts <- Read10X(file.path("data/10x", id))
  if (is.list(counts)) counts <- counts[["Gene Expression"]]
  x <- CreateSeuratObject(counts, project = id, min.cells = 5, min.features = 300)
  x <- RenameCells(x, add.cell.id = id)
  x$orig.ident <- id
  if (!any(grepl("^mt-", rownames(x)))) stop("Check mouse gene symbols")
  x$time <- sub("_.*", "", id)
  x$mito <- PercentageFeatureSet(x, pattern = "^mt-")
  initial <- qc_stats(x)
  x <- subset(x, subset = nFeature_RNA > 800 & mito < 15)
  calls <- classify(x, id)
  stopifnot(all(calls %in% c("Singlet","Doublet")))
  objects[[id]] <- x[, calls == "Singlet"]
  qc[[id]] <- data.frame(sample = id, stage = c("initial","QC","singlets"),
                         rbind(initial, qc_stats(x), qc_stats(objects[[id]])))
}
write.csv(do.call(rbind, qc), "results/QC_summary.csv", row.names = FALSE)
objects <- unname(objects)
x <- JoinLayers(merge(objects[[1]], y = objects[-1]))
rm(objects)
anno <- labels[colnames(x), c("celltype","lineage")]
stopifnot(!anyNA(anno), all(nzchar(anno$celltype)), all(nzchar(anno$lineage)))
x <- AddMetaData(x, anno)
cluster <- function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, nfeatures = 2000)
  x <- RunPCA(ScaleData(x))
  x <- RunHarmony(x, "orig.ident", lambda = 0.5, theta = 1)
  x <- RunUMAP(x, reduction = "harmony", dims = 1:20)
  x <- FindNeighbors(x, reduction = "harmony", dims = 1:20)
  FindClusters(x, resolution = 0.2, algorithm = 1)
}
set.seed(123)
x <- cluster(x)
write.csv(FindAllMarkers(x, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25),
          "results/cluster_markers.csv")
Idents(x) <- "celltype"
write.csv(table(x$orig.ident, x$celltype), "results/cell_counts.csv")
saveRDS(x, "results/scRNA.rds")
m <- LayerData(x, assay = "RNA", layer = "counts")
Matrix::writeMM(m, "results/counts.mtx")
write.csv(x[[]][colnames(m), c("orig.ident","celltype","lineage","time")], "results/obs.csv")
write.csv(data.frame(gene = rownames(m), row.names = rownames(m)), "results/var.csv")
if (file.exists("data/contrasts.csv")) {
  tab <- read.csv("data/contrasts.csv")
  stopifnot(all(c("case","control","celltype") %in% names(tab)))
  dir.create("results/gene_lists", showWarnings = FALSE)
  write.csv(tab, "results/contrasts.csv", row.names = FALSE)
  for (i in seq_len(nrow(tab))) {
    # Use ALL for comparisons of cell types. Otherwise compare time points.
    group <- tab$celltype[i]
    if (group == "ALL") {
      y <- x
      Idents(y) <- "celltype"
    } else {
      y <- x[, x$celltype == group]
      Idents(y) <- "time"
    }
    case <- tab$case[i]
    control <- tab$control[i]
    deg <- FindMarkers(y, ident.1 = case, ident.2 = control,
                       min.pct = 0, logfc.threshold = 0)
    deg$FDR_BH <- p.adjust(deg$p_val, method = "BH")
    label <- make.names(paste(i, group, case, "vs", control, sep = "_"))
    write.csv(deg, file.path(out, paste0("DE_", label, ".csv")))
    for (direction in c("up","down")) {
      sign <- if (direction == "up") 1 else -1
      hit <- which(deg$FDR_BH < 0.05 & sign * deg$avg_log2FC > 0)
      writeLines(rownames(deg)[hit], file.path(out, "gene_lists",
                  paste0(label, "_", direction, ".txt")))
    }
  }
}

# Atlas by manual annotation, independent of cluster numbering
save_plot <- function(p, name, w = 10, h = 6) {
  ggsave(file.path(out, paste0(name, ".pdf")), p, width = w, height = h,
         limitsize = FALSE)
}
overview <- DimPlot(x, group.by = "lineage", raster = TRUE) +
            DimPlot(x, group.by = "time", raster = TRUE)
save_plot(overview, "atlas", 15, 6)
save_plot(DimPlot(x, group.by = "celltype", raster = TRUE), "celltypes", 14, 9)
save_plot(VlnPlot(x, features = c("nFeature_RNA","nCount_RNA","mito"),
                  group.by = "orig.ident", pt.size = 0), "QC_singlets", 16, 5)
panels <- list(
  myeloid = c("Ly6c2","Ccr2","Cx3cr1","C1qa","Ear1","Siglecf","Marco","Spp1","Mmp12","Il1b"),
  fibroblast = c("Col1a1","Col3a1","Dcn","Pdgfra","Grem1","Loxl1","Thbs1","Acta2"),
  epithelial = c("Epcam","Pdpn","Ager","Hopx","Sftpc","Sftpb","Abca3","Foxj1","Scgb1a1","Clu","Krt8","Cldn18")
)
markers <- unique(c(unlist(panels), "Pecam1","Cdh5","Cd3d","Cd79a","Nkg7","S100a8","Csf3r"))
save_plot(DotPlot(x, features = intersect(markers, rownames(x))) + RotatedAxis(),
          "canonical_markers", 17, 10)

# Keep counts and denominators for both pooled time points and individual libraries.
composition <- function(y, prefix) {
  for (key in c("orig.ident", "time")) {
    counts <- table(group = y[[]][[key]], celltype = y$celltype)
    counts <- counts[rowSums(counts) > 0, , drop = FALSE]
    tab <- as.data.frame(counts)
    tab$fraction <- as.vector(prop.table(counts, margin = 1))
    file <- paste(prefix, key, sep = "_")
    write.csv(tab, file.path(out, paste0(file, ".csv")), row.names = FALSE)
    p <- ggplot(tab, aes(group, fraction, fill = celltype)) +
      geom_col() + theme_classic() + labs(x = NULL, y = "Cell fraction") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    save_plot(p, file, 12, 7)
  }
}
composition(x, "atlas_composition")

# Subset membership can be provided explicitly for nonstandard label names.
groups <- if ("subset" %in% names(labels)) {
  labels[colnames(x), "subset"]
} else {
  t <- x$celltype
  ifelse(grepl("^(Mono_|Macro_)", t), "myeloid",
    ifelse(grepl("^Fibro_", t), "fibroblast",
      ifelse(grepl("^(AT1|AT2|Basal|Ciliated|Club|Transitional|Epi)", t), "epithelial", "other")))
}
for (name in names(panels)) {
  ids <- colnames(x)[which(groups == name)]
  if (!length(ids)) {
    warning("Check cell labels for ", name)
    next
  }
  y <- cluster(x[, ids])
  write.csv(FindAllMarkers(y, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25),
            file.path(out, paste0(name, "_cluster_markers.csv")))
  Idents(y) <- "celltype"
  save_plot(DimPlot(y, raster = TRUE, group.by = "celltype") +
            DimPlot(y, raster = TRUE, group.by = "time"), paste0(name, "_umap"), 15, 6)
  genes <- intersect(panels[[name]], rownames(y))
  if (length(genes)) {
    save_plot(DotPlot(y, features = genes) + RotatedAxis(), paste0(name, "_markers"))
    save_plot(FeaturePlot(y, features = head(genes, 8), ncol = 4, raster = TRUE),
              paste0(name, "_expression"), 15, 8)
  }
  composition(y, paste0(name, "_composition"))
  write.csv(Embeddings(y, "umap"), file.path(out, paste0(name, "_umap.csv")))
}
