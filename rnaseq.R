#!/usr/bin/env Rscript
# Bulk fish RNA-seq, from raw gene counts to condition contrasts.
# Run "Rscript rnaseq.R --demo" for a self-contained synthetic feeding trial.

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

alpha <- 0.01
lfc_cutoff <- 2
seed <- 2031L

check_ids <- function(x, label) {
  if (!length(x) || anyNA(x) || any(!nzchar(trimws(x))) ||
      any(trimws(x) != x) || anyDuplicated(x)) {
    stop(label, " must be unique, nonempty and free of surrounding whitespace.")
  }
}

read_inputs <- function(count_file, sample_file) {
  # Read identifiers as text to preserve leading zeroes.
  read_text <- function(path) {
    read.csv(path, check.names = FALSE, colClasses = "character",
             stringsAsFactors = FALSE, row.names = NULL, na.strings = "")
  }
  tab <- read_text(count_file)
  meta <- read_text(sample_file)
  if (ncol(tab) < 3L || names(tab)[1] != "gene_id")
    stop("Expected gene_id followed by sample columns in counts.csv.")
  if (!identical(names(meta), c("sample_id", "condition")))
    stop("Expected exactly sample_id,condition in samples.csv. Design is ~ condition.")

  check_ids(tab$gene_id, "Gene IDs")
  samples <- names(tab)[-1]
  check_ids(samples, "Count matrix sample IDs")
  check_ids(meta$sample_id, "Metadata sample IDs")
  if (!setequal(samples, meta$sample_id))
    stop("Sample IDs differ between the matrix and metadata.")
  meta <- meta[match(samples, meta$sample_id), , drop = FALSE]
  if (anyNA(meta$condition) || any(!grepl("^[A-Za-z][A-Za-z0-9]*$", meta$condition)))
    stop("Condition labels must start with a letter and use only letters and digits.")
  meta$condition <- factor(meta$condition)
  if (nlevels(meta$condition) < 2L || any(table(meta$condition) < 2L))
    stop("Provide at least two conditions with at least two independent samples each.")
  rownames(meta) <- meta$sample_id

  x <- as.matrix(tab[, -1, drop = FALSE])
  rownames(x) <- tab$gene_id
  suppressWarnings(storage.mode(x) <- "double")
  if (any(!is.finite(x)) || any(x < 0 | x > .Machine$integer.max | x != floor(x)))
    stop("Use finite, non-negative integer counts within R's integer range.")
  storage.mode(x) <- "integer"
  x <- x[rowSums(x) >= 10, , drop = FALSE]
  if (nrow(x) < 2L || any(colSums(x) == 0))
    stop("Too few genes or an empty sample after filtering.")
  if (!any(rowSums(x > 0) == ncol(x)))
    stop("No gene is positive in every sample. Review size factor estimation.")
  stopifnot(identical(colnames(x), rownames(meta)))
  list(x = x, meta = meta)
}

simulate_trial <- function(path) {
  set.seed(seed)
  group <- rep(c("control", "dietA", "dietB"), each = 4)
  samples <- sprintf("tank%02d", seq_along(group))
  genes <- sprintf("gene%04d", 1:2000)
  mu <- outer(exp(runif(length(genes), log(40), log(800))),
              runif(length(group), 0.8, 1.2))
  mu[1:60, group == "dietA"] <- 12 * mu[1:60, group == "dietA"]
  mu[61:120, group == "dietB"] <- mu[61:120, group == "dietB"] / 12
  x <- matrix(rnbinom(length(mu), mu = as.vector(mu), size = 20),
              nrow = length(genes), dimnames = list(genes, samples))
  meta <- data.frame(sample_id = samples, condition = group)
  write.csv(data.frame(gene_id = genes, x), file.path(path, "counts.csv"), row.names = FALSE)
  # Shuffle the sheet to exercise ID matching on every demo run.
  write.csv(meta[sample(nrow(meta)), ], file.path(path, "samples.csv"), row.names = FALSE)
  sets <- list(SignalA = genes[1:60], SignalB = genes[61:120],
               Background1 = genes[121:220], Background2 = genes[221:320],
               Background3 = genes[321:420], Background4 = genes[421:520])
  lines <- vapply(names(sets), function(id) {
    paste(c(id, "synthetic", sets[[id]]), collapse = "\t")
  }, character(1))
  writeLines(lines, file.path(path, "sets.gmt"))
}

read_sets <- function(path) {
  rows <- readLines(path, warn = FALSE)
  parts <- strsplit(rows[nzchar(trimws(rows))], "\t", fixed = TRUE)
  if (!length(parts) || any(lengths(parts) < 3L))
    stop("GMT needs a term ID, a description and at least one gene per line.")
  ids <- vapply(parts, function(x) x[1], character(1))
  check_ids(ids, "Term IDs")
  sets <- lapply(parts, function(x) {
    genes <- trimws(x[-c(1, 2)])
    unique(genes[nzchar(genes)])
  })
  names(sets) <- ids
  sets
}

# One-sided over-representation test. Keep zero-hit terms in the BH family.
overlap_test <- function(res, sets, direction) {
  eligible <- res$gene_id[is.finite(res$padj)]
  universe <- intersect(eligible, unique(unlist(sets, use.names = FALSE)))
  selected <- intersect(universe, res$gene_id[res$call == direction])
  members <- lapply(sets, intersect, y = universe)
  members <- members[lengths(members) >= 10 & lengths(members) <= 500]
  if (!length(members)) {
    warning("No terms with 10-500 eligible genes. Check the annotation IDs.")
    return(NULL)
  }
  hits <- lapply(members, intersect, y = selected)
  p <- phyper(lengths(hits) - 1, lengths(members), length(universe) - lengths(members),
              length(selected), lower.tail = FALSE)
  tab <- data.frame(term = names(members), direction = direction,
                    hits = lengths(hits), selected = length(selected),
                    term_size = lengths(members), background = length(universe),
                    pvalue = p, padj = p.adjust(p, method = "BH"),
                    genes = vapply(hits, paste, character(1), collapse = "|"))
  tab[order(tab$padj, tab$pvalue), ]
}

ranked_enrichment <- function(res, sets, path) {
  keep <- is.finite(res$stat) & is.finite(res$pvalue)
  score <- sort(setNames(res$stat[keep], res$gene_id[keep]), decreasing = TRUE)
  set.seed(seed)
  g <- as.data.frame(fgsea::fgseaMultilevel(pathways = sets, stats = score,
                                             minSize = 10, maxSize = 500, nproc = 1))
  if (!nrow(g)) {
    warning("GSEA returned no pathways.")
    return(invisible(NULL))
  }
  g$leadingEdge <- vapply(g$leadingEdge, paste, character(1), collapse = "|")
  write.csv(g[order(g$padj), ], file.path(path, "gsea.csv"), row.names = FALSE)
}

save_pca <- function(dds, path) {
  vsd <- varianceStabilizingTransformation(dds, blind = FALSE)
  pc <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
  pct <- round(100 * attr(pc, "percentVar"), 1)
  write.csv(pc, file.path(path, "pca.csv"), row.names = FALSE)
  p <- ggplot(pc, aes(PC1, PC2, colour = condition)) +
    geom_point(size = 3) +
    geom_text(aes(label = name), nudge_y = 0, vjust = -0.95, size = 3, check_overlap = TRUE) +
    scale_colour_viridis_d(end = 0.85) +
    scale_x_continuous(expand = expansion(mult = 0.16)) +
    scale_y_continuous(expand = expansion(mult = 0.16)) +
    labs(title = "Sample relationships", colour = "Condition",
         x = sprintf("PC1 (%.1f%%)", pct[1]), y = sprintf("PC2 (%.1f%%)", pct[2])) +
    theme_classic(base_size = 12) + theme(legend.position = "bottom")
  ggsave(file.path(path, "pca.pdf"), p, width = 8, height = 6)
}

save_volcano <- function(res, label, path) {
  show <- res[is.finite(res$padj) & is.finite(res$log2FoldChange), ]
  show$score <- -log10(pmax(show$padj, .Machine$double.xmin))
  show <- show[order(show$call != "other"), ]
  p <- ggplot(show, aes(log2FoldChange, score, colour = call)) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 2, colour = "grey65") +
    geom_hline(yintercept = -log10(alpha), linetype = 2, colour = "grey65") +
    geom_point(alpha = 0.7, size = 1.4) +
    scale_colour_manual(values = c(down = "#1967A2", other = "#A7B3BC", up = "#C64F20")) +
    labs(title = label, x = "Log2 fold change", y = "-log10 adjusted p-value", colour = NULL) +
    theme_classic(base_size = 12) + theme(legend.position = "bottom")
  ggsave(file.path(path, "volcano.pdf"), p, width = 7, height = 5)
}

run_contrast <- function(pair, dds, out, sets, gsea) {
  path <- file.path(out, paste(pair, collapse = "_vs_"))
  if (!dir.create(path)) stop("Cannot create ", path)
  r <- results(dds, contrast = c("condition", pair), alpha = alpha, pAdjustMethod = "BH")
  res <- data.frame(gene_id = rownames(r), as.data.frame(r), row.names = NULL)
  keep <- is.finite(res$padj) & res$padj < alpha & is.finite(res$log2FoldChange)
  res$call <- "other"
  res$call[!is.finite(res$padj)] <- "unavailable"
  res$call[keep & res$log2FoldChange > lfc_cutoff] <- "up"
  res$call[keep & res$log2FoldChange < -lfc_cutoff] <- "down"
  res <- res[order(res$padj, res$pvalue), ]
  write.csv(res, file.path(path, "genes.csv"), row.names = FALSE)
  save_volcano(res, paste(pair, collapse = " vs "), path)
  for (direction in c("up", "down")) {
    hit <- res[res$call == direction, ]
    write.csv(hit, file.path(path, paste0(direction, ".csv")), row.names = FALSE)
    if (!is.null(sets)) {
      ora <- overlap_test(res, sets, direction)
      if (!is.null(ora)) {
        write.csv(ora, file.path(path, paste0("ora_", direction, ".csv")), row.names = FALSE)
      }
    }
  }
  if (gsea) ranked_enrichment(res, sets, path)
  data.frame(numerator = pair[1], denominator = pair[2],
             tested = sum(is.finite(res$padj)), up = sum(res$call == "up"),
             down = sum(res$call == "down"), unavailable = sum(!is.finite(res$padj)))
}

make_pairs <- function(groups, reference) {
  if (reference == "--all") {
    return(lapply(combn(sort(groups), 2, simplify = FALSE), rev))
  }
  if (!reference %in% groups) stop("Unknown reference condition: ", reference)
  lapply(setdiff(groups, reference), function(group) c(group, reference))
}

main <- function(args) {
  gsea <- "--gsea" %in% args
  args <- args[args != "--gsea"]
  demo <- length(args) > 0L && args[1] == "--demo"
  if (gsea && !requireNamespace("fgsea", quietly = TRUE))
    stop("Install fgsea with BiocManager to use --gsea.")
  if (demo && length(args) <= 2L) {
    out <- if (length(args) == 2L) args[2] else "demo-results"
    if (file.exists(out)) stop("Choose a new output directory.")
    input <- file.path(out, "inputs")
    if (!dir.create(input, recursive = TRUE)) stop("Cannot create ", input)
    simulate_trial(input)
    args <- c(file.path(input, c("counts.csv", "samples.csv")),
              "control", out, file.path(input, "sets.gmt"))
  } else if (demo || !length(args) %in% 4:5) {
    stop("Usage: Rscript rnaseq.R --demo [out] OR ",
         "Rscript rnaseq.R counts.csv samples.csv reference|--all out [sets.gmt] [--gsea]")
  }
  dat <- read_inputs(args[1], args[2])
  pairs <- make_pairs(levels(dat$meta$condition), args[3])
  sets <- if (length(args) == 5L) read_sets(args[5]) else NULL
  if (gsea && is.null(sets)) stop("--gsea requires a GMT file.")
  out <- args[4]
  if (!demo && (file.exists(out) || !dir.create(out, recursive = TRUE)))
    stop("Choose a new, writable output directory.")
  if (args[3] != "--all")
    dat$meta$condition <- relevel(dat$meta$condition, ref = args[3])

  dds <- DESeqDataSetFromMatrix(dat$x, dat$meta, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)
  save_pca(dds, out)
  qc <- data.frame(dat$meta, filtered_library_size = colSums(dat$x),
                   size_factor = sizeFactors(dds))
  write.csv(qc, file.path(out, "samples.csv"), row.names = FALSE)
  totals <- lapply(pairs, run_contrast, dds = dds, out = out, sets = sets, gsea = gsea)
  summary_table <- do.call(rbind, totals)
  write.csv(summary_table, file.path(out, "summary.csv"), row.names = FALSE)
  writeLines(c(paste("Demo", demo), paste("Reference", args[3]),
               paste("FDR", alpha), paste("Abs log2FC cutoff", lfc_cutoff),
               paste("GSEA", gsea), paste("Seed", seed),
               capture.output(sessionInfo())), file.path(out, "session.txt"))
  print(summary_table, row.names = FALSE)
  invisible(summary_table)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
