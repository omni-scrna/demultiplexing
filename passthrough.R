#!/usr/bin/env Rscript
# No-demultiplexing module (passthrough for non-multiplexed datasets).
#
# Each pool holds a single sample, so sample_id is just pool_id and no cell
# is flagged multiplet. Doesn't need to open rawdata_h5ad at all: pool_id is
# just the prefix of called_cells_tsv's cell_id ("{pool_id}:{barcode}", set
# by ambient-data-download). Output matches the shape of other demux modules:
# (pool_id, cell_id, sample_id, multiplet) so CONCAT can treat all datasets
# the same.
#
# Note: multiplet = FALSE means "not detectable" here, not "known singlet" --
# don't use this dataset as ground truth for the DOUBLET stage.

suppressPackageStartupMessages({
  library(data.table)
})

source("src/common/cli.R")
p <- arg_parser("No-demultiplexing module (non-multiplexed datasets)")
p <- add_base_args(p)
p <- add_stage_args(p, "demultiplexing")  # --rawdata_h5ad (unused here), --called_cells_tsv
args <- parse_args(p, argv = strip_output_args())

cat(sprintf("Full command: %s\n", paste(commandArgs(trailingOnly = FALSE), collapse = " ")))
cat(sprintf("LOG: command line args\n----------------------------------\n"))
for (i in 1:length(args)) cat(sprintf("  %s: %s\n", names(args)[i], args[[i]]))
cat(sprintf("----------------------------------\n"))

main <- function() {
  dir.create(args$output_dir, showWarnings = FALSE, recursive = TRUE)

  result <- fread(args$called_cells_tsv)
  result[, pool_id := sub(":.*$", "", cell_id)]
  result[, sample_id := pool_id]
  result[, multiplet := FALSE]
  setcolorder(result, c("pool_id", "cell_id", "sample_id", "multiplet"))

  out_path <- file.path(args$output_dir, paste0(args$name, "_demultiplexed.tsv"))
  fwrite(result, out_path, sep = "\t", quote = FALSE)
  cat(sprintf("  wrote: %s\n", out_path))
}

if (sys.nframe() == 0L) {
  main()
}
