#!/usr/bin/env Rscript
# Run from the repository root with Rscript tests.R.
source("rnaseq.R")

expect_error <- function(expr, pattern) {
  problem <- tryCatch({force(expr); NULL}, error = identity)
  if (!inherits(problem, "error") || !grepl(pattern, conditionMessage(problem)))
    stop("Expected an error matching ", pattern)
}

out <- tempfile("fish-rnaseq-")
totals <- main(c("--demo", out))
stopifnot(nrow(totals) == 2, all(totals$denominator == "control"))
file_in <- function(name) file.path(out, "inputs", name)
dat <- read_inputs(file_in("counts.csv"), file_in("samples.csv"))
stopifnot(identical(colnames(dat$x), rownames(dat$meta)),
          identical(as.character(dat$meta$condition),
                    rep(c("control", "dietA", "dietB"), each = 4)),
          length(make_pairs(letters[1:6], "--all")) == 15L)
expect_error(make_pairs(c("control", "dietA"), "absent"), "Unknown reference")
expect_error(main(c("--demo", out)), "new output")

for (i in seq_len(nrow(totals))) {
  folder <- file.path(out, paste0(totals$numerator[i], "_vs_control"))
  genes <- read.csv(file.path(folder, "genes.csv"))
  stopifnot(sum(genes$call == "up") == totals$up[i],
            sum(genes$call == "down") == totals$down[i],
            nrow(genes) == 2000L, file.size(file.path(folder, "volcano.pdf")) > 0)
  first <- totals$numerator[i] == "dietA"
  direction <- if (first) "up" else "down"
  signal <- if (first) 1:60 else 61:120
  expected <- if (first) "SignalA" else "SignalB"
  idx <- match(sprintf("gene%04d", signal), genes$gene_id)
  ora <- read.csv(file.path(folder, paste0("ora_", direction, ".csv")))
  stopifnot(sum(genes$call[idx] == direction) >= 45L,
            ora$term[1] == expected, ora$padj[1] < 0.05)
}
stopifnot(file.size(file.path(out, "pca.pdf")) > 0,
          file.size(file.path(out, "session.txt")) > 0)

bad <- tempfile(fileext = ".csv")
sheet <- dat$meta
sheet$sample_id[1] <- "other"
write.csv(sheet, bad, row.names = FALSE)
expect_error(read_inputs(file_in("counts.csv"), bad), "Sample IDs differ")
sheet$sample_id[1] <- sheet$sample_id[2]
write.csv(sheet, bad, row.names = FALSE)
expect_error(read_inputs(file_in("counts.csv"), bad), "must be unique")
counts_table <- read.csv(file_in("counts.csv"))
counts_table[1, 2] <- 1.25
write.csv(counts_table, bad, row.names = FALSE)
expect_error(read_inputs(bad, file_in("samples.csv")), "integer counts")
message("Demo signals, annotations, contrasts and input checks passed.")
