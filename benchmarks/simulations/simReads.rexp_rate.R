# Adapted from Michael Apostolides' Rsubread simulation.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script)), "short_read_utils.R"))

opt <- read_settings(c("fasta", "topdir", "rate"))
ref <- read_reference(opt)
if (!is.null(opt$seed)) set.seed(opt$seed)

# Draw one relative expression level for each non-duplicated sequence.
values <- numeric(nrow(ref))
values[!ref$duplicate] <- stats::rexp(sum(!ref$duplicate), rate = opt$rate)
write_simulation(opt, ref, values, paste0("rexp.rate_", opt$rate), "TPMs.tsv")
