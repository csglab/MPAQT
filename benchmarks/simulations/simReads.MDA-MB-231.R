# Adapted from Michael Apostolides' Rsubread simulation.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script)), "short_read_utils.R"))

opt <- read_settings(c("fasta", "topdir", "abundance"))
ref <- read_reference(opt)
abund <- read.delim(opt$abundance, check.names = FALSE, stringsAsFactors = FALSE)
if (!all(c("target_id", "tpm") %in% names(abund)) || !is.numeric(abund$tpm))
    stop("Expected kallisto columns target_id and numeric tpm.")
ids <- transcript_ids(abund$target_id)
if (!setequal(ref$target_id, ids))
    stop("The kallisto table and FASTA must contain the same versioned transcript IDs.")
# Restore FASTA order before applying the duplicate-sequence mask.
values <- abund$tpm[match(ref$target_id, ids)]
values[ref$duplicate] <- 0
if (!is.null(opt$seed)) set.seed(opt$seed)
prefix <- if (opt$pairs == 30000000L) "MDA-MB-231.TPMs.30mil.V2" else "MDA-MB-231.TPMs.V2"
write_simulation(opt, ref, values, prefix, "MDA-MB-231.TPMs.V2.tsv")
