library(readxl)
library(CAGEr)
library(dplyr)
library(GenomicRanges)
library(GenomicFeatures)
library(AnnotationDbi)
library(org.Mm.eg.db)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(BSgenome.Mmusculus.UCSC.mm10)
# from CAGE dataset
## MEF
my_genes_1 <- read_excel("../data/gene_names.xlsx", sheet = "F c57")
b1 <- my_genes_1[, 5] %>% pull() %>% na.omit() %>% as.character()
rm(my_genes_1)
my_genes_1 <- read_excel("../data/gene_names.xlsx", sheet = "F cast")
b2 <- my_genes_1[, 5] %>% pull() %>% na.omit() %>% as.character()
all_genes <- union(b1, b2)
rm(my_genes_1,  b1, b2)

gene_map <- AnnotationDbi::select(
  org.Mm.eg.db,
  keys = all_genes,
  keytype = "SYMBOL",
  columns = c(
    "SYMBOL",
    "ENTREZID"
  )
)
gene_map <- gene_map %>%
  as.data.frame() %>%
  filter(
    !is.na(ENTREZID)
  ) %>%
  distinct(
    SYMBOL,
    ENTREZID
  )
gene_map$ENTREZID <- as.character(
  gene_map$ENTREZID
)

txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
tx_by_gene <- transcriptsBy(
  txdb,
  by = "gene"
)
keep_entrez <- intersect(
  gene_map$ENTREZID,
  names(tx_by_gene)
)
tx_selected <- tx_by_gene[
  keep_entrez
]
tss_list <- promoters(
  tx_selected,
  upstream = 0,
  downstream = 1
)
g_tss <- unlist(
  tss_list,
  use.names = FALSE
)

tss_entrez <- rep(
  names(tss_list),
  lengths(tss_list)
)
stopifnot(
  length(tss_entrez) == length(g_tss)
)
mcols(g_tss)$ENTREZID <- as.character(
  tss_entrez
)
mcols(g_tss)$gene_name <- gene_map$SYMBOL[
  match(
    mcols(g_tss)$ENTREZID,
    gene_map$ENTREZID
  )
]
tss_key <- paste(
  mcols(g_tss)$gene_name,
  as.character(seqnames(g_tss)),
  start(g_tss),
  as.character(strand(g_tss)),
  sep = "_"
)
g_tss <- g_tss[
  !duplicated(tss_key)
]
mcols(g_tss) <- DataFrame(
  gene_name = mcols(g_tss)$gene_name,
  ENTREZID = mcols(g_tss)$ENTREZID
)
names(g_tss) <- mcols(g_tss)$gene_name
annotated_tss_table <- data.frame(
  gene_name = mcols(g_tss)$gene_name,
  ENTREZID = mcols(g_tss)$ENTREZID,
  chr = as.character(seqnames(g_tss)),
  TSS = start(g_tss),
  strand = as.character(strand(g_tss))
)

mef_file <- "promoter_width/MEF_CNhs12130.bed.gz"
CAGEset.MEF <- CAGEexp(
  genomeName = "BSgenome.Mmusculus.UCSC.mm10",
  inputFiles = mef_file,
  inputFilesType = "bedctss",
  sampleLabels = "MEF_CNhs12130")

CAGEset.MEF <- getCTSS(
  CAGEset.MEF
)
plotReverseCumulatives(
  CAGEset.MEF,
  fitInRange = c(5, 1000)
)
CAGEset.MEF <- normalizeTagCount(
  CAGEset.MEF,
  method = "powerLaw",
  fitInRange = c(5, 1000),
  alpha = 1.15,
  T = 10^6
)
CAGEset.MEF <- filterLowExpCTSS(
  CAGEset.MEF,
  threshold = 1,
  thresholdIsTpm = TRUE,
  nrPassThreshold = 1
)
CAGEset.MEF <- distclu(
  CAGEset.MEF,
  maxDist = 20,
  keepSingletonsAbove = 5
)
tagClustersGR(
  CAGEset.MEF,
  sample = "MEF_CNhs12130"
)
CAGEset.MEF <- cumulativeCTSSdistribution(
  CAGEset.MEF,
  clusters = "tagClusters"
)
CAGEset.MEF <- quantilePositions(
  CAGEset.MEF,
  clusters = "tagClusters",
  qLow = 0.1,
  qUp = 0.9
)
results.MEF <- tagClustersGR(
  CAGEset.MEF,
  sample = "MEF_CNhs12130",
  qLow = 0.1,
  qUp = 0.9
)
plotInterquantileWidth(
  CAGEset.MEF,
  clusters = "tagClusters",
  tpmThreshold = 3,
  qLow = 0.1,
  qUp = 0.9
)
g_tss_window <- promoters(
  g_tss,
  upstream = 1000,
  downstream = 1001
)
overlap_index <- findOverlaps(
  results.MEF,
  g_tss_window,
  ignore.strand = FALSE
)
cluster_index <- queryHits(
  overlap_index
)
tss_index <- subjectHits(
  overlap_index
)
dominant_ctss <- mcols(results.MEF)$dominant_ctss
promoter_width_MEF_all <- data.frame(gene_name = mcols(g_tss)$gene_name[
  tss_index ],
  ENTREZID = mcols(g_tss)$ENTREZID[ tss_index ],
  chr = as.character( seqnames(results.MEF)[cluster_index] ),
  strand = as.character( strand(results.MEF)[cluster_index]),
  annotated_TSS = start( g_tss)[tss_index],
  promoter_start = start(results.MEF)[cluster_index],
  promoter_end = end(results.MEF)[cluster_index],
  dominant_CTSS = start(dominant_ctss)[cluster_index],
  promoter_score = as.numeric(mcols(results.MEF)$score[cluster_index]),
  nr_CTSS = as.integer(mcols(results.MEF)$nr_ctss[cluster_index]),
  q_0.1 = as.integer(mcols(results.MEF)$q_0.1[cluster_index]),
  q_0.9 = as.integer(mcols(results.MEF)$q_0.9[cluster_index]),
  width = as.numeric(mcols(results.MEF)$interquantile_width[cluster_index]
  )
)
promoter_width_MEF_all <- promoter_width_MEF_all %>% distinct()
promoter_width_MEF_all <- promoter_width_MEF_all %>%
  arrange(
    gene_name,
    annotated_TSS,
    desc(promoter_score)
  )
promoter_width_MEF_all <- promoter_width_MEF_all %>%
  mutate(
    distance_to_annotated_TSS =
      abs(
        dominant_CTSS -
          annotated_TSS
      )
  )
promoter_width_MEF <- promoter_width_MEF_all %>%group_by(
  gene_name) %>%slice_max(order_by = promoter_score,
                          n = 1,
                          with_ties = FALSE) %>%ungroup()
promoter_width_MEF <- promoter_width_MEF %>%
  mutate(
    shape = ifelse(
      width > 15,
      "broad",
      "sharp"
    )
  )
save(promoter_width_MEF, file='promoter_width/promoter_width_MEF.Rdata')

## ESC
my_genes_1 <- read_excel("../data/gene_names.xlsx", sheet = "E c57")
b1 <- my_genes_1[, 5] %>% pull() %>% na.omit() %>% as.character()
rm(my_genes_1)
my_genes_1 <- read_excel("../data/gene_names.xlsx", sheet = "E cast")
b2 <- my_genes_1[, 5] %>% pull() %>% na.omit() %>% as.character()
all_genes <- union(b1, b2)
rm(my_genes_1,  b1, b2)

gene_map <- AnnotationDbi::select(
  org.Mm.eg.db,
  keys = all_genes,
  keytype = "SYMBOL",
  columns = c(
    "SYMBOL",
    "ENTREZID"
  )
)
gene_map <- gene_map %>%
  as.data.frame() %>%
  filter(
    !is.na(ENTREZID)
  ) %>%
  distinct(
    SYMBOL,
    ENTREZID
  )
gene_map$ENTREZID <- as.character(
  gene_map$ENTREZID
)

txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
tx_by_gene <- transcriptsBy(
  txdb,
  by = "gene"
)
keep_entrez <- intersect(
  gene_map$ENTREZID,
  names(tx_by_gene)
)
tx_selected <- tx_by_gene[
  keep_entrez
]
tss_list <- promoters(
  tx_selected,
  upstream = 0,
  downstream = 1
)
g_tss <- unlist(
  tss_list,
  use.names = FALSE
)

tss_entrez <- rep(
  names(tss_list),
  lengths(tss_list)
)
stopifnot(
  length(tss_entrez) == length(g_tss)
)
mcols(g_tss)$ENTREZID <- as.character(
  tss_entrez
)
mcols(g_tss)$gene_name <- gene_map$SYMBOL[
  match(
    mcols(g_tss)$ENTREZID,
    gene_map$ENTREZID
  )
]
tss_key <- paste(
  mcols(g_tss)$gene_name,
  as.character(seqnames(g_tss)),
  start(g_tss),
  as.character(strand(g_tss)),
  sep = "_"
)
g_tss <- g_tss[
  !duplicated(tss_key)
]
mcols(g_tss) <- DataFrame(
  gene_name = mcols(g_tss)$gene_name,
  ENTREZID = mcols(g_tss)$ENTREZID
)
names(g_tss) <- mcols(g_tss)$gene_name
annotated_tss_table <- data.frame(
  gene_name = mcols(g_tss)$gene_name,
  ENTREZID = mcols(g_tss)$ENTREZID,
  chr = as.character(seqnames(g_tss)),
  TSS = start(g_tss),
  strand = as.character(strand(g_tss))
)

esc_file_1 <- "promoter_width/ES_CNhs14091_rep1.bed.gz"
esc_file_2 <- "promoter_width/ES_CNhs14092_rep2.bed.gz"
esc_file_3 <- "promoter_width/ES_CNhs14093_rep3.bed.gz"
esc_files <- c(
  esc_file_1,
  esc_file_2,
  esc_file_3
)
CAGEset.ESC <- CAGEexp(
  genomeName = "BSgenome.Mmusculus.UCSC.mm10",
  inputFiles = esc_files,
  inputFilesType = "bedctss",
  sampleLabels = c(
    "mESC_rep1",
    "mESC_rep2",
    "mESC_rep3"
  )
)
CAGEset.ESC <- getCTSS( CAGEset.ESC )
sampleLabels(CAGEset.ESC)
plotCorrelation2(CAGEset.ESC,
  samples = "all",
  tagCountThreshold = 1,
  applyThresholdBoth = FALSE,
  method = "pearson"
)
CAGEset.ESC <- mergeSamples(
  CAGEset.ESC,
  mergeIndex = c(1, 1, 1),
  mergedSampleLabels = "mESC"
)
plotReverseCumulatives(
  CAGEset.ESC,
  fitInRange = c(5, 1000)
)
CAGEset.ESC <- normalizeTagCount(
  CAGEset.ESC,
  method = "powerLaw",
  fitInRange = c(5, 1000),
  alpha = 1.16,
  T = 10^6
)
CAGEset.ESC <- filterLowExpCTSS(
  CAGEset.ESC,
  threshold = 1,
  thresholdIsTpm = TRUE,
  nrPassThreshold = 1
)
CAGEset.ESC <- distclu(
  CAGEset.ESC,
  maxDist = 20,
  keepSingletonsAbove = 5
)
CAGEset.ESC <- cumulativeCTSSdistribution(
  CAGEset.ESC,
  clusters = "tagClusters"
)
CAGEset.ESC <- quantilePositions(
  CAGEset.ESC,
  clusters = "tagClusters",
  qLow = 0.1,
  qUp = 0.9
)
results.ESC <- tagClustersGR(
  CAGEset.ESC,
  sample = "mESC",
  qLow = 0.1,
  qUp = 0.9
)
plotInterquantileWidth(
  CAGEset.ESC,
  clusters = "tagClusters",
  tpmThreshold = 3,
  qLow = 0.1,
  qUp = 0.9
)
g_tss_window <- promoters(
  g_tss,
  upstream = 1000,
  downstream = 1001
)
overlap_index <- findOverlaps(
  results.ESC,
  g_tss_window,
  ignore.strand = FALSE
)
cluster_index <- queryHits(
  overlap_index
)
tss_index <- subjectHits(
  overlap_index
)
promoter_width_ESC_all <- data.frame(gene_name = mcols(g_tss)$gene_name[ tss_index],
  ENTREZID = mcols(g_tss)$ENTREZID[tss_index ],
  chr = as.character(seqnames(results.ESC)[cluster_index]),
  strand = as.character(strand(results.ESC)[cluster_index]),
  annotated_TSS = start(g_tss )[tss_index],
  promoter_start = start(results.ESC)[cluster_index],
  promoter_end = end( results.ESC )[cluster_index],
  dominant_CTSS = start( mcols(results.ESC)$dominant_ctss[ cluster_index]),
  promoter_score = as.numeric( mcols(results.ESC)$score[cluster_index]),
  nr_CTSS = as.integer(mcols(results.ESC)$nr_ctss[cluster_index]),
  q_0.1 = as.integer(mcols(results.ESC)$q_0.1[cluster_index]),
  q_0.9 = as.integer( mcols(results.ESC)$q_0.9[ cluster_index ]),
  width = as.numeric(mcols(results.ESC)$interquantile_width[ cluster_index ] )
  )
promoter_width_ESC_all <- promoter_width_ESC_all %>%
  distinct()
promoter_width_ESC_all <- promoter_width_ESC_all %>%
  mutate(distance_to_TSS = abs(dominant_CTSS - annotated_TSS) ) %>%
  arrange(gene_name,
    distance_to_TSS,
    desc(promoter_score)
  )
promoter_width_ESC <- promoter_width_ESC_all %>%
  group_by(
    gene_name
  ) %>%
  slice_max(
    order_by = promoter_score,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup()
promoter_width_ESC <- promoter_width_ESC %>%
  mutate(
    shape = ifelse(
      width > 15,
      "broad",
      "sharp"
    )
  )
save(promoter_width_ESC, file='promoter_width/promoter_width_ESC.Rdata')
