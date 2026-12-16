# Michael Apostolides' Poisson count simulation, adapted as a standalone script.
# Usage: Rscript simulate_long_reads.R TPMs.tsv long_reads.tsv [seed] [expected_reads]
simulate_long_reads <- function(tpm, seed = 123L, expected_reads = 200000) {
    if (!is.numeric(tpm) || !length(tpm) || any(!is.finite(tpm)) ||
        any(tpm < 0) || !is.finite(sum(tpm)) || sum(tpm) <= 0)
        stop("TPM values must be finite and nonnegative with a positive sum.")
    if (!is.numeric(expected_reads) || length(expected_reads) != 1L ||
        !is.finite(expected_reads) || expected_reads <= 0)
        stop("Specify a positive expected read count.")
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
        seed < 0 || seed > .Machine$integer.max || seed != floor(seed))
        stop("Supply an integer seed from 0 to 2147483647.")

    # Retain the original operation order and one Poisson draw per transcript.
    factor <- 1000000 / sum(tpm)
    tpm <- tpm * factor
    sim_LR <- function(TPM_i) {
        a_i <- (TPM_i / 1000000) * expected_reads
        stats::rpois(1, a_i)
    }
    set.seed(seed)
    unlist(lapply(tpm, sim_LR), use.names = FALSE)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    if (!length(args) %in% 2:4)
        stop("Usage: Rscript simulate_long_reads.R TPMs.tsv long_reads.tsv [seed] [expected_reads]")
    if (file.exists(args[2])) stop("The output file already exists.")
    truth <- read.delim(args[1], check.names = FALSE, stringsAsFactors = FALSE,
                        colClasses = "character")
    if (!"tpm" %in% names(truth)) stop("A column named tpm is required.")
    id <- truth[[1L]]
    if (names(truth)[1L] == "tpm" || anyNA(id) || any(!nzchar(trimws(id))) || anyDuplicated(id))
        stop("The first column must contain unique transcript IDs.")
    counts <- simulate_long_reads(as.numeric(truth[["tpm"]]),
        seed = if (length(args) >= 3L) as.numeric(args[3L]) else 123L,
        expected_reads = if (length(args) >= 4L) as.numeric(args[4L]) else 200000)
    write.table(data.frame(transcript_id = id, count = counts), args[2],
                sep = "\t", quote = FALSE, row.names = FALSE)
}
