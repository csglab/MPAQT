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

# Build the LongBench index
dir.create("work/rebuilt", recursive = TRUE, showWarnings = FALSE)
sc_index <- mpaqt_index(
  annotation = "data/reference/gencode.v44.annotation.gtf",
  transcriptome = "data/reference/gencode.v44.transcripts.fa",
  read_length = 90L, stride = 1L, threads = threads,
  output_file = "work/rebuilt/h146_index_gencode-v44_90bp.rds"
)

# Count the full short-read library
sc <- "data/h146"
labels <- file.path(sc, "clusters.csv")
head(read.csv(labels))

counts <- mpaqt_prepare_short_reads_sc(
  index = sc_index, clusters_file = labels,
  fastq_1 = file.path(sc, "R1.fastq.gz"),
  fastq_2 = file.path(sc, "R2.fastq.gz"),
  technology = "10xv3", do_umi_dedup = TRUE,
  umi_dedup_mode = "fractional_proportional",
  output_dir = "results/counts/longbench", threads = threads
)
names(counts)

# Fit and save the pooled 3′ bias profile
dir.create("work/rebuilt", recursive = TRUE, showWarnings = FALSE)
bias <- mpaqt_prequant(
  index = sc_index, sr_counts = counts[["all_clusters"]],
  positional_bias = "3p", n_bins = 50L,
  max_iter = 100L, tolerance = 0.1,
  weight_update_start = 20L, convergence_start = 25L,
  verbose = FALSE
)
mpaqt_save_prequant(bias, "work/rebuilt/h146_prequant_3p-bias.rds")

# Select the H146 short and long reads
sr <- counts[["H146"]]
lr <- read_long_counts(file.path(sc, "oarfish.counts.tsv"), sc_index, "H146")

# Load the combined prior
prior <- readRDS("objects/combined_gtex_utr.rds")

# Define score_h146()
bulk <- read.delim(file.path(sc, "bulk", "abundance.tsv"))
ref <- setNames(bulk$tpm, tx_id(bulk$target_id))
ref <- ref[grepl("^ENST[0-9]+(_PAR_Y)?$", names(ref))]
stopifnot(!anyDuplicated(names(ref)))

score_h146 <- function(fit) {
  x <- tpm(fit)
  names(x) <- tx_id(names(x))
  stopifnot(!anyDuplicated(names(x)))
  ids <- intersect(names(x), names(ref)[ref > 0])
  cor(log10(x[ids] + 0.01), log10(ref[ids] + 0.01),
      method = "pearson")
}

# Short reads with 3′ bias correction
message("Fitting H146 short reads with 3′ bias correction")
fit_sr <- mpaqt_postquant(
  index = sc_index,
  sr_counts = sr, lr_counts = NULL,
  prequant = bias, prior_model = NULL,
  do_umi_correction = TRUE, umi_correction_timing = "post",
  normalize = "tpm", max_iter = 150L, tolerance = 1,
  convergence_start = 51L,
  compute_uncertainty = FALSE, verbose = FALSE
)
score_h146(fit_sr)

# Short reads with 3′ bias and GTEx+UTR
message("Fitting H146 short reads with 3′ bias correction and the GTEx+UTR prior")
fit_sr_prior <- mpaqt_postquant(
  index = sc_index,
  sr_counts = sr, lr_counts = NULL,
  prequant = bias, prior_model = prior,
  do_umi_correction = TRUE, umi_correction_timing = "post",
  normalize = "tpm", max_iter = 150L, tolerance = 1,
  prior_start = 50L, k = 5L,
  convergence_start = 51L,
  compute_uncertainty = FALSE, verbose = FALSE
)
score_h146(fit_sr_prior)

# Long reads only
message("Fitting H146 long reads")
fit_lr <- mpaqt_postquant(
  index = sc_index,
  sr_counts = NULL, lr_counts = lr,
  prequant = NULL, prior_model = NULL,
  do_umi_correction = FALSE, umi_correction_timing = "post",
  normalize = "tpm", max_iter = 150L, tolerance = 1,
  convergence_start = 51L,
  compute_uncertainty = FALSE, verbose = FALSE
)
score_h146(fit_lr)

# Long reads with GTEx+UTR
message("Fitting H146 long reads with the GTEx+UTR prior")
fit_lr_prior <- mpaqt_postquant(
  index = sc_index,
  sr_counts = NULL, lr_counts = lr,
  prequant = NULL, prior_model = prior,
  do_umi_correction = FALSE, umi_correction_timing = "post",
  normalize = "tpm", max_iter = 150L, tolerance = 1,
  prior_start = 50L, k = 5L,
  convergence_start = 51L,
  compute_uncertainty = FALSE, verbose = FALSE
)
score_h146(fit_lr_prior)

# Short and long reads with 3′ bias and GTEx+UTR
message("Fitting H146 short and long reads with 3′ bias correction and the GTEx+UTR prior")
fit_joint <- mpaqt_postquant(
  index = sc_index,
  sr_counts = sr, lr_counts = lr,
  prequant = bias, prior_model = prior,
  do_umi_correction = TRUE, umi_correction_timing = "post",
  normalize = "tpm", max_iter = 150L, tolerance = 1,
  prior_start = 50L, k = 5L,
  convergence_start = 51L,
  compute_uncertainty = FALSE, verbose = FALSE
)
score_h146(fit_joint)

# Save and inspect the transcript matrix
fits <- list(
  sr_3p = fit_sr, sr_3p_gtex_utr = fit_sr_prior,
  lr = fit_lr, lr_gtex_utr = fit_lr_prior,
  joint_3p_gtex_utr = fit_joint
)
ids <- names(tpm(fit_joint))
ids <- ids[order(tx_id(ids), method = "radix")]
estimates <- vapply(fits, function(f) tpm(f)[ids], numeric(length(ids)))
out <- data.frame(transcript_id = tx_id(ids), estimates)
write.csv(out, "results/H146_TPM.csv", row.names = FALSE)
for (m in names(fits)) {
  mpaqt_save_result(fits[[m]], "results", prefix = m)
}
head(read.csv("results/H146_TPM.csv"))
