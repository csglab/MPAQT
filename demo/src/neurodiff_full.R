# Set up the R session
library(mpaqt)
stopifnot(packageVersion("mpaqt") >= "2.5.1")
source("src/long_counts.R")
threads <- 16L
dir.create("objects", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

tx_id <- function(x) {
  x <- sub("[|].*", "", x)
  sub("[.][0-9]+(?=_PAR_Y$|$)", "", x, perl = TRUE)
}

# Build the NeuroDiff index
dir.create("work/rebuilt", recursive = TRUE, showWarnings = FALSE)
bulk_index <- mpaqt_index(
  annotation = "data/reference/gencode.v38.annotation.gtf",
  transcriptome = "data/reference/gencode.v38.transcripts.fa",
  read_length = 75L, stride = 1L, threads = threads,
  output_file = "work/rebuilt/neurodiff_index_gencode-v38_75bp.rds"
)

# Prepare short-read counts by sample
runs <- c(day0_rep1  = "SRR29713586", day0_rep2  = "SRR29713585",
          day61_rep1 = "SRR29713582", day61_rep2 = "SRR29713581")
samples <- names(runs)
nd <- "data/neurodiff"

short <- lapply(runs, function(id) {
  mpaqt_prepare_short_reads(
    index = bulk_index, paired = TRUE, threads = threads,
    fastq_1 = file.path(nd, paste0(id, "_1.fastq.gz")),
    fastq_2 = file.path(nd, paste0(id, "_2.fastq.gz")),
    output_dir = file.path("results", "counts", id)
  )
})

# Inspect the ITGB1 transcript assignments
events <- read.delim(file.path(nd, "event-isoforms.tsv"))
assay <- read.delim(file.path(nd, "qpcr.tsv"))
events[events$gene == "ITGB1", c("state", "transcript_id")]

# Calculate the nine changes in exon inclusion
exon_changes <- function(fits) {
  odds <- vapply(fits[samples], function(fit) {
    x <- tpm(fit)
    names(x) <- tx_id(names(x))
    stopifnot(!anyDuplicated(names(x)))
    amount <- x[tx_id(events$transcript_id)]
    stopifnot(all(is.finite(amount)))
    sums <- tapply(amount, list(events$event, events$state), sum)
    inc <- sums[assay$event, "include"]
    exc <- sums[assay$event, "exclude"]
    stopifnot(all(inc > 0), all(exc > 0))
    log2(inc / exc)
  }, numeric(nrow(assay)))

  delta <- rowMeans(odds[, c("day61_rep1", "day61_rep2")]) -
           rowMeans(odds[, c("day0_rep1", "day0_rep2")])
  data.frame(event = assay$event, gene = assay$symbol,
             delta = delta, qpcr = assay$observed_minus_ddCt)
}

# Fit each sample with short reads
message("Fitting NeuroDiff short reads")
bulk_sr <- lapply(short, function(s) {
  mpaqt_quant(
    index = bulk_index, sr_counts = s, lr_counts = NULL,
    normalize = "tpm", max_iter = 500L, tolerance = 1e-4,
    verbose = FALSE
  )
})
head(tpm(bulk_sr[["day0_rep1"]]))

sr_events <- exon_changes(bulk_sr)
subset(sr_events, gene == "ITGB1")
with(sr_events, cor(delta, qpcr, method = "pearson"))

# Fit the same samples with short and long reads
long <- lapply(samples, function(id) {
  read_long_counts(file.path(nd, id, "geo.counts.tsv"), bulk_index, id)
})
names(long) <- samples

message("Fitting NeuroDiff short and long reads")
bulk_joint <- Map(function(s, long_counts) {
  mpaqt_quant(
    index = bulk_index, sr_counts = s, lr_counts = long_counts,
    normalize = "tpm", max_iter = 500L, tolerance = 1e-4,
    verbose = FALSE
  )
}, short[samples], long[samples])

joint_events <- exon_changes(bulk_joint)
subset(joint_events, gene == "ITGB1")
with(joint_events, cor(delta, qpcr, method = "pearson"))

# Save the exon comparison and the sample fits
changes <- merge(
  sr_events, joint_events[c("event", "delta")],
  by = "event", suffixes = c("_sr", "_joint")
)
write.csv(changes, "results/NeuroDiff_events.csv", row.names = FALSE)

for (id in samples) {
  folder <- file.path("results", id)
  mpaqt_save_result(bulk_sr[[id]], folder, prefix = "SR")
  mpaqt_save_result(bulk_joint[[id]], folder, prefix = "SR_LR")
}
