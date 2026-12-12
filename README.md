# TEVerse analysis code

Analysis code accompanying the TEVerse single-nucleus multiomic atlas, covering reference preparation, gene and transposable element (TE) quantification, chromatin accessibility, and downstream analyses.

## Repository structure

| Directory | Analysis |
|---|---|
| [00_reference](00_reference/) | L1 sequence preparation and reference construction |
| [01_preprocessing](01_preprocessing/) | Cell Ranger ARC and STARsolo read processing |
| [02_quality_control](02_quality_control/) | RNA and ATAC quality control and doublet filtering |
| [03_snrna_processing](03_snrna_processing/) | Gene expression clustering |
| [04_te_quantification](04_te_quantification/) | Locus-level TE quantification with Stellarscope |
| [05_te_clustering](05_te_clustering/) | TE and gene–TE embeddings and benchmarking |
| [06_atac_processing](06_atac_processing/) | Peak calling, clustering, and TE-subfamily enrichment |
| [07_joint_integration](07_joint_integration/) | Joint integration of expression and accessibility |
| [08_te_gene_coexpression](08_te_gene_coexpression/) | TE–gene co-expression networks and functional enrichment |
| [09_peak_te_links](09_peak_te_links/) | Metacells, accessibility topic models, peak–TE associations, and cCRE annotation |
| [10_motif_enrichment](10_motif_enrichment/) | Motif enrichment in TE-associated peaks |
| [11_pseudotime](11_pseudotime/) | Trajectory inference and pseudotime-associated TE expression |
| [12_cross_tissue](12_cross_tissue/) | Cross-tissue integration and TE-subfamily GSVA |

## Software

Main tools include Cell Ranger ARC, STAR, Stellarscope, Scanpy, SnapATAC2, Harmony, scIB, Seurat/hdWGCNA, SEACells, pycisTopic, SCENIC+, HOMER, monocle3-python, Scanorama, and GSEApy. Package imports and tool commands are listed in the corresponding scripts.
