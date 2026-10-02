source("src/coloc/trait_metadata.R")
library(coloc)
stopifnot(identical(gwas_trait_metadata("bcx_mon_GWAS.csv"), list(type="quant",sdY=1)))
stopifnot(identical(gwas_trait_metadata("bbj_ra_GWAS.csv"), list(type="cc",sdY=NULL)))
stopifnot(inherits(try(gwas_trait_metadata("unknown.csv"),silent=TRUE),"try-error"))
stopifnot(inherits(try(gwas_trait_metadata("x", "quant", 0),silent=TRUE),"try-error"))
# Independent Wakefield ABF formula and type-specific prior variance.
z <- c(1, 2, 4); v <- c(.01,.02,.03)
for (kind in c("quant","cc")) {
    w <- if (kind=="quant") .15^2 else .2^2
    expected <- .5 * (log(v/(v+w)) + z^2*w/(v+w))
    actual <- coloc:::approx.bf.estimates(z,v,type=kind,sdY=1)$lABF
    stopifnot(max(abs(expected-actual)) < 1e-12)
}
cat("Trait metadata and independent ABF tests passed\n")
