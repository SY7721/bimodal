# Code and data: fast-switching cross-talk and transcriptional bimodality

Code and processed data for:

> Sheng Y., Jiao F. **Fast-Switching Cross-Talk Mechanisms Dominate Transcriptional Bimodality: Genome-Wide Insights from Transcriptomic Data.** *Nucleic Acids Research* (accepted).

Archived version: https://doi.org/10.6084/m9.figshare.35471746  
Latest version: https://github.com/SY7721/bimodal

## Contents

Run each script from inside its own folder, because input paths are relative. Options (dataset, sample size, comparison) are set by the variables `kk`, `nn`, `sample`, `model` or `i` at the top of each script.

| Folder | Script | Produces |
|---|---|---|
| `data/` | – | Shared input: allele-level mRNA distributions, fitted parameters, counts of bimodal genes, gene lists, Supplementary Table S1 |
| `fig2b/` | `roc.m` | Simulated counts for the ROC analysis (slow; results provided as `*.csv.gz`) |
| | `fig2b.R` | Fig. 2b |
| `fig2c_fig2d_figS3/` | `sample_fit_p.m` | Simulation and refitting at each sample size (slow; results provided as `*_bimodal_fit.xlsx`) |
| | `fig2c_fig2d_figS3.m` | Fig. 2c, Fig. 2d, Fig. S3 |
| `fig3_fig4_fig6_figS7/` | `fit_method.m` | Fits of the six models to all genes (slow; results provided as `data/*_fitmethod_nofixp.csv`) |
| | `fig3b_fig3d.m` | Fig. 3b, Fig. 3d |
| | `fig3c/mouse_roc.m` | Measured and simulated counts for Fig. 3c (results provided as `fig3c/*_expression.csv` and `fig3c/*_expression1.csv`) |
| | `fig3c/fig3c.R` | Fig. 3c |
| | `fig3e.m` | Fig. 3e |
| | `fig4a.R` | Fig. 4a |
| | `fig4b_4c_4d.m` | Fig. 4b–d |
| | `fig6a_figS7.m`, `fig6b.m`, `fig6c_6d.m` | Fig. 6, Fig. S7 |
| | `fig6a_distributions.m` | Fig. 6a, example distributions of *Sdhc* and *Kcmf1* |
| `fig3a_fig5_figS6/` | `fig3a_fig5a_figS6.R` | Fig. 3a, Fig. 5a, Fig. S6 (GO and KEGG tables exported from DAVID are provided) |
| | `fig5b.R`, `fig5e.R` | Fig. 5b, Fig. 5e |
| | `fig5c.R`, `fig5d.R` | H3K4me3 domain width; promoter width |
| | `promoter_width.R` | Promoter widths from CAGE data (results provided as `promoter_width/*.Rdata`) |
| `figS1/` | `figS1.m` | Fig. S1 |
| `figS4/` | `figS4.m` | Fig. S4 |

Gene names in the first column or row of each table are mouse gene symbols. A few symbols were converted to dates by spreadsheet software (for example, `2-Mar` is March2). All rates are in units of the mRNA degradation rate unless stated otherwise.

## Requirements

- MATLAB R2019a or later with the Statistics and Machine Learning Toolbox.
- R 4.x with: readr, readxl, dplyr, tidyr, stringr, ggplot2, ggpubr, patchwork, pROC.
- For Fig. 4a: Seurat, SeuratObject, SeuratWrappers, monocle3, SingleCellExperiment, SummarizedExperiment, tradeSeq, igraph, Matrix.
- For Fig. 5c, 5e and `promoter_width.R`: GenomicRanges, IRanges, GenomicFeatures, GenomeInfoDb, rtracklayer, AnnotationDbi, CAGEr, org.Mm.eg.db, TxDb.Mmusculus.UCSC.mm10.knownGene, BSgenome.Mmusculus.UCSC.mm10.

## Files to download separately

| File | Needed by | Source |
|---|---|---|
| `ESM_kd.xls` | `fig4b_4c_4d.m` | Supplementary Table 2 of Herzog et al. (2017), https://doi.org/10.1038/nmeth.4435. Rename it to `ESM_kd.xls` and place it in `fig3_fig4_fig6_figS7/`. |
| `gencode.vM25.annotation.gtf.gz` | `fig5c.R` | GENCODE mouse release M25, https://www.gencodegenes.org/mouse/release_M25.html. Place it in `fig3a_fig5_figS6/`. |
| `*_counts.csv` (4 files) | `fig4a.R`, `fig3c/mouse_roc.m` | Allele-level UMI counts from Larsson et al. (2019), see below. |

**Mouse allele-level UMI counts.** Download the four files from the `data/` folder of https://github.com/sandberg-lab/txburst at commit `71bc10b` (https://github.com/sandberg-lab/txburst/tree/71bc10b61051d833fc6fe9b7384c3a53b2364f9b/data), rename them as follows, and place them in `data/`:

| Source file | Rename to |
|---|---|
| `SS3_c57_UMIs_concat.csv` | `Fibroblasts_c57_counts.csv` |
| `SS3_cast_UMIs_concat.csv` | `Fibroblasts_cast_counts.csv` |
| `SS3_c57_UMIs_mESC.csv` | `Embryonic_c57_counts.csv` |
| `SS3_cast_UMIs_mESC.csv` | `Embryonic_cast_counts.csv` |

`SS3_c57_UMIs_mESC.csv` was replaced in the source repository in April 2024; this study used the earlier version at the commit above.

## Third-party data

| Data | Files | Source |
|---|---|---|
| Allele-resolved scRNA-seq, mouse fibroblasts and ES cells | processed tables in `data/`, `fig3c/`, `figS4/` (raw count tables not included, see above) | Larsson et al. (2019) *Nature* 565, 251–254, https://doi.org/10.1038/s41586-018-0836-1 |
| scGRO-seq burst kinetics | `41586_2024_7517_MOESM4_ESM.xlsx` | Mahat et al. (2024) *Nature* 631, 216–223, https://doi.org/10.1038/s41586-024-07517-7. Included unmodified under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/) |
| H3K27ac HiChIP loops | `loop/` | GEO GSE113339; Di Giacomo et al. (2019) *Nat. Cell Biol.* 21, 1179–1190 |
| H3K4me3 ChIP-seq peaks | `peak/` | ENCODE files ENCFF357JNZ (fibroblasts), ENCFF671UNN (ES cells) |
| CAGE profiles | `promoter_width/*.bed.gz` | FANTOM5 samples CNhs12130, CNhs14091, CNhs14092, CNhs14093 |
| Core promoter motifs | `EPD_data/` | EPDnew; Dreos et al. (2017) *Nucleic Acids Res.* 45, D51–D55 |
| Yeast CTT1 smFISH | `figS1/CTT1_0.4M_NaCl.xlsx` | Li and Neuert (2019) *Sci. Data* 6, 94 |
| *E. coli* Plac/ara | `figS1/Ecoli.xlsx` | Golding et al. (2005) *Cell* 123, 1025–1036 |
| HIV-1 LTR smFISH | `figS1/HIV.xlsx` | Tantale et al. (2021) *Nat. Commun.* 12, 4503 |

## Licence

The code written for this study is released under the MIT licence (see `LICENSE`). The licence does not cover third-party data, which remain subject to the terms of their original sources.

