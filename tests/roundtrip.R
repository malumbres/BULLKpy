# Used by tests/test_r_bridge.py: load an export, write back what R holds, and run the three engines.
args <- commandArgs(trailingOnly = TRUE)
out <- normalizePath(args[2])
source(file.path(args[1], "load_into_r.R"), chdir = TRUE)
stopifnot(exists("se"), exists("dge"), exists("dds"))
stopifnot(identical(dimnames(se), list(genes, samples)), identical(dimnames(dds), dimnames(se)), identical(dimnames(dge), dimnames(se)))
stopifnot(identical(names(SummarizedExperiment::colData(se)), names(col_data)))
describe <- function(d) lapply(d, function(x) list(class = class(x), levels = levels(x), values = as.character(x)))
jsonlite::write_json(
  list(genes = rownames(dds), samples = colnames(dds), counts = unname(as.matrix(DESeq2::counts(dds))),
       col_data = describe(as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)), col_names = names(col_data),
       row_data = describe(row_data), row_names = names(row_data)),
  file.path(out, "r.json"), null = "null", na = "null", digits = NA, auto_unbox = FALSE)
suppressMessages({
  library(DESeq2); library(edgeR); library(limma)
  write.csv(as.data.frame(results(DESeq(dds, quiet = TRUE), contrast = c("type", "b", "a"))), file.path(out, "deseq2.csv"))
  X <- model.matrix(~ type, col_data)
  y <- calcNormFactors(dge)
  fit <- glmQLFit(estimateDisp(y, X), X)
  write.csv(topTags(glmQLFTest(fit, coef = "typeb"), n = Inf)$table, file.path(out, "edger.csv"))
  write.csv(topTable(eBayes(lmFit(voom(y, X), X)), coef = "typeb", number = Inf), file.path(out, "limma.csv"))
})
