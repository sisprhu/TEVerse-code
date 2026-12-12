# Read a gene-TE Seurat object containing counts, sample labels and a spectral reduction.
library(Seurat)
library(WGCNA)
library(hdWGCNA)
library(clusterProfiler)

set.seed(42)
tissue <- "adrenal"
celltype <- "Adrenal_Cortical_Cell"
input_dir <- file.path("inputs", tissue)
output_dir <- file.path("outputs/08_te_gene_coexpression", tissue)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
obj <- readRDS(file.path(input_dir, "gene_te_seurat.rds"))
term2gene <- read.delim("inputs/reference/term2gene.tsv", header = FALSE)

# Normalize counts and identify cell-type markers.
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
Idents(obj) <- obj$standard_anno
markers <- FindAllMarkers(obj, test.use = "wilcox", min.pct = 0.01, logfc.threshold = 0.25)
write.table(markers, file.path(output_dir, "markers.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# Select features detected in at least 5% of cells in any annotated cell type.
counts <- SeuratObject::LayerData(obj, layer = "counts", assay = "RNA")
features <- character()
for (label in unique(obj$standard_anno)) {
  cells <- which(obj$standard_anno == label)
  detected <- Matrix::rowSums(counts[, cells, drop = FALSE] > 0)
  features <- union(features, rownames(counts)[detected >= round(0.05 * length(cells))])
}

# Build metacells within sample and cell type using the supplied spectral reduction.
obj <- SetupForWGCNA(obj, wgcna_name = "acc", features = features)
obj <- MetacellsByGroups(
  obj, group.by = c("sample", "standard_anno"), reduction = "spectral",
  k = 25, max_shared = 10, ident.group = "standard_anno", min_cells = 50,
  wgcna_name = "acc"
)
obj <- NormalizeMetacells(obj, wgcna_name = "acc")
obj <- SetDatExpr(obj, group_name = celltype, group.by = "standard_anno",
                  assay = "RNA", layer = "data", use_metacells = TRUE, wgcna_name = "acc")

# Evaluate soft powers and construct the cell-type network.
# Set block sizes according to network size and available memory.
sft <- pickSoftThreshold(
  GetDatExpr(obj, wgcna_name = "acc"), powerVector = c(1:10, seq(12, 30, 2)),
  networkType = "signed", corFnc = "bicor", blockSize = 30000
)
if (is.na(sft$powerEstimate)) stop("No soft power met the selection criterion")
obj <- SetPowerTable(obj, sft[[2]], wgcna_name = "acc")
obj <- ConstructNetwork(obj, tom_name = "acc", maxBlockSize = 35000,
                        tom_outdir = output_dir, wgcna_name = "acc",
                        overwrite_tom = TRUE, useDiskCache = FALSE)

# Calculate module eigengenes and feature connectivity.
if (tissue %in% c("bile_duct", "cortex", "retina")) {
  obj <- ModuleEigengenes(obj, wgcna_name = "acc")
} else {
  obj <- ModuleEigengenes(obj, group.by.vars = "sample", wgcna_name = "acc")
}
obj <- ModuleConnectivity(obj, group.by = "standard_anno", group_name = celltype, wgcna_name = "acc")
obj <- ResetModuleNames(obj, new_name = paste0(celltype, "-M"), wgcna_name = "acc")
modules <- GetModules(obj, wgcna_name = "acc")
write.table(modules, file.path(output_dir, "modules.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
saveRDS(obj, file.path(output_dir, "network.rds"))

# Test GO and TE-subfamily over-representation within each non-grey module.
background <- intersect(unique(modules$gene_name), unique(term2gene[[2]]))
terms <- unique(term2gene[term2gene[[2]] %in% background, , drop = FALSE])
for (module in setdiff(unique(modules$module), "grey")) {
  genes <- intersect(modules$gene_name[modules$module == module], background)
  if (!length(genes)) next
  enrichment <- enricher(gene = genes, universe = background, TERM2GENE = terms,
                         pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)
  write.table(as.data.frame(enrichment), file.path(output_dir, paste0(module, "_ora.tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
}
