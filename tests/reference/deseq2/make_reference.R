# Reference results for tests/test_de_engines.py.
# Run: pixi run --manifest-path benchmarks/r/pixi.toml Rscript tests/reference/deseq2/make_reference.R tests/reference/deseq2
suppressPackageStartupMessages(library(DESeq2))
dir <- commandArgs(trailingOnly = TRUE)[1]
counts <- as.matrix(read.csv(file.path(dir, "counts.csv"), row.names = 1, check.names = FALSE))
col <- read.csv(file.path(dir, "coldata.csv"), row.names = 1, stringsAsFactors = TRUE)
run <- function(name, keep, design, a, b) {
  cd <- droplevels(col[keep, , drop = FALSE])
  cd$group <- relevel(cd$group, ref = b)
  cd$purity <- as.numeric(scale(cd$purity))
  dds <- DESeq(DESeqDataSetFromMatrix(counts[, keep], cd, design), quiet = TRUE)
  r <- results(dds, contrast = c("group", a, b), alpha = 0.05)
  write.csv(signif(as.data.frame(r), 10), file.path(dir, paste0(name, ".csv")))
}
all <- rep(TRUE, ncol(counts))
two <- col$group %in% c("alpha", "beta")
small <- two & (ave(seq_along(col$group), col$group, FUN = seq_along) <= 4)
run("two_group", two, ~group, "alpha", "beta")          # reference is not the first level
run("small", small, ~group, "beta", "alpha")            # four samples per group
run("covariates", all, ~batch + purity + group, "beta", "alpha")
run("three_level", all, ~group, "gamma", "beta")        # reference is not the first level
writeLines(c(R.version.string, paste("DESeq2", packageVersion("DESeq2"))), file.path(dir, "versions.txt"))
