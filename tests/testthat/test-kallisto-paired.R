# Paired-end bulk FASTQs must be pseudoaligned as pairs (kallisto bus --paired).
# MPAQT 2.0-2.4 omitted --paired, so kallisto counted each mate as its own read.

test_that("run_kallisto_bus adds --paired only when asked, and only for bulk pairs", {
    idx <- tempfile(fileext = ".idx")
    file.create(idx)
    on.exit(unlink(idx))
    seen <- NULL
    local_mocked_bindings(run_system_command = function(task, command, args, output_dir) {
        seen <<- args
        invisible(0L)
    })

    run_kallisto_bus(idx, c("r1.fq.gz", "r2.fq.gz"), tempdir(), technology = "bulk", paired = TRUE)
    expect_true("--paired" %in% seen)
    expect_identical(unname(utils::tail(seen, 2)), c("r1.fq.gz", "r2.fq.gz"))

    run_kallisto_bus(idx, c("r1.fq.gz", "r2.fq.gz"), tempdir(), technology = "bulk", paired = FALSE)
    expect_false("--paired" %in% seen)

    expect_error(run_kallisto_bus(idx, c("r1.fq.gz", "r2.fq.gz"), tempdir(), technology = "10xv3", paired = TRUE),
                 "bulk")
    expect_error(run_kallisto_bus(idx, "r1.fq.gz", tempdir(), technology = "bulk", paired = TRUE), "two")
})

test_that("mpaqt_prepare_short_reads counts each read pair once by default", {
    skip_if_no_tools()
    skip_if_not_installed("Biostrings")
    skip_if_not_installed("rtracklayer")
    set.seed(1)
    dir <- test_temp_dir()
    on.exit(unlink(dir, recursive = TRUE))

    # Two genes: a cassette-exon gene with three isoforms and a single-isoform gene.
    rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = "")
    exon <- list(e1 = c(1001, 1300), e2 = c(3001, 3541), e3 = c(6001, 6400), e4 = c(9001, 9800),
                 g2 = c(20001, 21500))
    chrom <- rand(25000)
    exseq <- lapply(exon, function(x) substr(chrom, x[1], x[2]))
    tx <- list(T_incl = c("e1", "e2", "e3", "e4"), T_excl = c("e1", "e3", "e4"),
               T_short = c("e3", "e4"), T_other = "g2")
    gene <- c(T_incl = "G1", T_excl = "G1", T_short = "G1", T_other = "G2")
    seqs <- vapply(tx, function(e) paste(unlist(exseq[e]), collapse = ""), "")

    gtf <- file.path(dir, "toy.gtf")
    lines <- unlist(lapply(names(tx), function(t) {
        attr <- sprintf('gene_id "%s"; gene_type "protein_coding"; gene_name "%s"; transcript_id "%s"; transcript_type "protein_coding";',
                        gene[[t]], gene[[t]], t)
        ex <- exon[tx[[t]]]
        c(sprintf("chrT\ttest\ttranscript\t%d\t%d\t.\t+\t.\t%s", ex[[1]][1], ex[[length(ex)]][2], attr),
          vapply(ex, function(x) sprintf("chrT\ttest\texon\t%d\t%d\t.\t+\t.\t%s", x[1], x[2], attr), ""))
    }))
    writeLines(lines, gtf)
    fa <- file.path(dir, "toy.fa")
    writeLines(paste0(">", names(seqs), "\n", seqs), fa)

    idx <- mpaqt_index(annotation = gtf, transcriptome = fa, read_length = 75L, stride = 1L,
                       threads = 1L, output_file = file.path(dir, "index.rds"),
                       temp_dir = file.path(dir, "tmp"), verbose = FALSE)

    # 1,000 error-free read pairs: R1 from the fragment start, R2 the reverse complement of its end.
    rc <- function(s) paste(rev(strsplit(chartr("ACGT", "TGCA", s), "")[[1]]), collapse = "")
    n_pairs <- 1000L
    pick <- sample(names(seqs), n_pairs, replace = TRUE, prob = c(4, 3, 2, 1))
    r1 <- r2 <- character(n_pairs)
    for (i in seq_len(n_pairs)) {
        s <- seqs[[pick[i]]]
        fl <- min(nchar(s), sample(200:300, 1))
        st <- sample.int(nchar(s) - fl + 1L, 1)
        r1[i] <- substr(s, st, st + 74L)
        r2[i] <- rc(substr(s, st + fl - 75L, st + fl - 1L))
    }
    write_fq <- function(reads, mate, path) {
        con <- gzfile(path, "w")
        on.exit(close(con))
        writeLines(sprintf("@r%d/%d\n%s\n+\n%s", seq_along(reads), mate, reads, strrep("I", 75)), con)
    }
    fq1 <- file.path(dir, "r_1.fastq.gz"); fq2 <- file.path(dir, "r_2.fastq.gz")
    write_fq(r1, 1, fq1); write_fq(r2, 2, fq2)

    pairs <- mpaqt_prepare_short_reads(idx, fastq_1 = fq1, fastq_2 = fq2,
                                       output_dir = file.path(dir, "paired"), verbose = FALSE)
    mates <- mpaqt_prepare_short_reads(idx, fastq_1 = fq1, fastq_2 = fq2, paired = FALSE,
                                       output_dir = file.path(dir, "mates"), verbose = FALSE)
    # A pair whose intersected EC never occurs among single-end index reads is dropped,
    # as in the original MPAQT, so allow a small shortfall below one count per pair.
    expect_lte(sum(pairs$counts), n_pairs)
    expect_gte(sum(pairs$counts), 0.95 * n_pairs)
    expect_equal(sum(mates$counts), 2 * n_pairs)
})
