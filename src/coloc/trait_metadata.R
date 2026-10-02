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
