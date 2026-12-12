# Rank gene/TE markers and run gene-set enrichment for each cell type.
library(fgsea)
library(BiocParallel)

set.seed(42)
tissue <- "adrenal"
output_dir <- file.path("outputs/08_te_gene_coexpression", tissue, "gsea")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
markers <- read.delim(file.path("outputs/08_te_gene_coexpression", tissue, "markers.tsv"))
term2gene <- read.delim("inputs/reference/term2gene_bp_te.tsv", header = FALSE)
pathways <- split(term2gene[[2]], term2gene[[1]])

for (celltype in unique(markers$cluster)) {
  selected <- markers[markers$cluster == celltype, ]
  positive <- selected$p_val[is.finite(selected$p_val) & selected$p_val > 0]
  if (!length(positive)) next
  ranking <- -log10(pmax(selected$p_val, min(positive))) * sign(selected$avg_log2FC)
  stats <- setNames(ranking, selected$gene)
  stats <- sort(stats[is.finite(stats) & !duplicated(names(stats))], decreasing = TRUE)
  result <- fgsea(pathways = pathways, stats = stats, minSize = 10,
                  maxSize = max(lengths(pathways)), nPermSimple = 5000,
                  BPPARAM = SerialParam())
  result$leadingEdge <- vapply(result$leadingEdge, paste, collapse = ";", FUN.VALUE = "")
  filename <- paste0(gsub("[^A-Za-z0-9_-]", "_", celltype), "_fgsea.tsv")
  write.table(result, file.path(output_dir, filename), sep = "\t", row.names = FALSE, quote = FALSE)
}
