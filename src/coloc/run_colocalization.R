library(coloc)
library(data.table)
library(dplyr)
library(stringr)

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 4:6) {
    stop("Usage: Rscript run_colocalization.R <loci.csv> <gwas.csv> <eqtl_dir> <output.csv> [gwas_type] [gwas_sdY]")
}
loci.path <- args[1]
gwas.path <- args[2]
eqtl.path <- args[3]
save.path <- args[4]

# BCX2 methods: inverse-normal transformed continuous blood phenotypes.
# https://pmc.ncbi.nlm.nih.gov/articles/PMC7480402/ (study-level analyses)
# coloc requires type=quant and sdY=1 for standardized traits.
gwas_trait_metadata <- function(path, type = NULL, sdY = NULL) {
    trait <- sub("_GWAS\\.csv$", "", basename(path))
    quantitative <- paste0("bcx_", c("mon", "lym", "neu", "wbc", "mchc", "rbc",
        "mcv", "mpv", "plt", "hct", "hgb", "mch", "eos", "bas"))
    binary <- paste0("bbj_", c("ra", "asthma", "atopy"))
    if (is.null(type)) {
        if (trait %in% quantitative) {
            type <- "quant"
            sdY <- 1
        } else if (trait %in% binary) {
            type <- "cc"
        } else {
            stop("Unknown GWAS trait; explicitly supply type and sdY for quantitative traits")
        }
    }
    if (!type %in% c("cc", "quant")) stop("GWAS type must be cc or quant")
    if (type == "quant" && (length(sdY) != 1 || !is.finite(sdY) || sdY <= 0)) {
        stop("Quantitative GWAS requires a finite positive sdY")
    }
    list(type = type, sdY = if (type == "quant") sdY else NULL)
}
gwas.metadata <- gwas_trait_metadata(gwas.path,
    if (length(args) >= 5) args[5] else NULL,
    if (length(args) >= 6) as.numeric(args[6]) else NULL)
message("GWAS trait type: ", gwas.metadata$type,
    "; sdY: ", if (is.null(gwas.metadata$sdY)) "not applicable" else gwas.metadata$sdY)

posterior.prob <- 0.70

# read loci
loci <- fread(loci.path) %>%
    mutate(
        chr = str_replace(chrom, "chr", ""),
        snp = GWAS_snp,
        gene = ensembl
    ) %>%
    dplyr::select(chr, gene, start, end)
n.loci <- nrow(loci)

# read gwas data
gwas <- fread(gwas.path)
#  SNP Z CHR POS MAF BETA SE
# Cache the exact existing per-chromosome subsets once. This preserves row
# order and all statistical inputs while avoiding a full GWAS scan per locus.
gwas.by.chr <- split(gwas[!is.na(BETA) & !is.na(SE)],
                     gwas[!is.na(BETA) & !is.na(SE)]$CHR)

# initialize results df
# Using new nomenclature: original (S), traceC (C), traceCB (T)
results <- tibble(
    chr = character(),
    gene = character(),
    start = numeric(),
    end = numeric(),
    nsnp_eqtl = numeric(),
    nsnp_gwas = numeric(),
    n_snp_coloc = numeric(),
    p_original = numeric(),
    p_traceC = numeric(),
    p_traceCB = numeric(),
    pp_h0_original = numeric(),
    pp_h1_original = numeric(),
    pp_h2_original = numeric(),
    pp_h3_original = numeric(),
    pp_h0_traceC = numeric(),
    pp_h1_traceC = numeric(),
    pp_h2_traceC = numeric(),
    pp_h3_traceC = numeric(),
    pp_h0_traceCB = numeric(),
    pp_h1_traceCB = numeric(),
    pp_h2_traceCB = numeric(),
    pp_h3_traceCB = numeric()
)

n.coloc.genes <- 0
for (i in seq_len(n.loci)) {
    loci.data <- loci[i, ]

    # read eqtl data of target gene
    eqtl.file <- file.path(
        eqtl.path,
        paste0("chr", loci.data$chr),
        paste0(loci.data$gene, ".parquet")
    )
    if (!file.exists(eqtl.file)) {
        next
    }
    eqtl.gene <- as.data.table(arrow::read_parquet(eqtl.file))
    n.snp.eqtl <- nrow(eqtl.gene)

    # get gwas data of target locus
    gwas.locus <- gwas.by.chr[[as.character(loci.data$chr)]]
    if (is.null(gwas.locus)) gwas.locus <- gwas[0, ]
    n.snp.gwas <- nrow(gwas.locus)

    # get common snps
    snp.common <- intersect(eqtl.gene$RSID, gwas.locus$SNP)
    n.snp.coloc <- length(snp.common)

    # coloc
    if (n.snp.coloc > 10) {
        n.coloc.genes <- n.coloc.genes + 1
        results <- results %>%
            add_row(
                chr = loci.data$chr,
                gene = loci.data$gene,
                start = loci.data$start,
                end = loci.data$end,
                nsnp_eqtl = n.snp.eqtl,
                nsnp_gwas = n.snp.gwas,
                n_snp_coloc = n.snp.coloc
            )
        gwas.coloc <-
            gwas.locus %>%
            filter(SNP %in% snp.common) %>%
            distinct(SNP, .keep_all = TRUE) %>%
            arrange(SNP)

        eqtl.coloc <-
            eqtl.gene %>%
            filter(RSID %in% snp.common) %>%
            distinct(RSID, .keep_all = TRUE) %>%
            arrange(RSID)

        # Mapping: original -> S, traceC -> C, traceCB -> T
        targets <- c("original", "traceC", "traceCB")
        suffixes <- c("S", "C", "T")

        for (j in seq_along(targets)) {
            target <- targets[j]
            suffix <- suffixes[j]
            
            target.coloc.res <- coloc.abf(
                dataset1 = list(
                    beta = gwas.coloc$BETA,
                    varbeta = gwas.coloc$SE^2,
                    snp = gwas.coloc$SNP,
                    type = gwas.metadata$type,
                    sdY = gwas.metadata$sdY
                ),
                dataset2 = list(
                    beta = eqtl.coloc[[paste0("TAR_", suffix, "BETA")]],
                    varbeta = eqtl.coloc[[paste0("TAR_", suffix, "SE")]]^2,
                    snp = eqtl.coloc$RSID,
                    sdY = 1,
                    type = "quant"
                )
            )
            
            results[n.coloc.genes, paste0("p_", target)] <-
                target.coloc.res$summary[["PP.H4.abf"]]
            results[n.coloc.genes, paste0("pp_h0_", target)] <-
                target.coloc.res$summary[["PP.H0.abf"]]
            results[n.coloc.genes, paste0("pp_h1_", target)] <-
                target.coloc.res$summary[["PP.H1.abf"]]
            results[n.coloc.genes, paste0("pp_h2_", target)] <-
                target.coloc.res$summary[["PP.H2.abf"]]
            results[n.coloc.genes, paste0("pp_h3_", target)] <-
                target.coloc.res$summary[["PP.H3.abf"]]
        }
    }
}
# delete rows with NA
results <- results %>% filter(!is.na(p_original))

# find genes with high posterior probability in 3 methods
for (method in c("original", "traceC", "traceCB")) {
    n.method.coloc <-
        sum(results[[paste0("p_", method)]] > posterior.prob)
    print(paste0(method, ": ", n.method.coloc))
}
# find number of row where original != traceC
n.cross.sign <- sum(results$p_original != results$p_traceC)
print(paste0("candidate genes: ", n.loci, ", available genes: ", n.coloc.genes, ", cross-significant genes: ", n.cross.sign))
print(
    results %>%
        select(chr, gene, n_snp_coloc, p_original, p_traceC, p_traceCB),
    n = Inf
)

results.loci <- results %>%
    mutate(chr = as.integer(chr)) %>%
    arrange(chr, gene)

write.csv(results.loci, save.path, row.names = FALSE, quote = FALSE)
