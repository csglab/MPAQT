# Map a transcript_id/count table to the exact labels expected by the Zenodo image.
read_long_counts <- function(path, index, sample) {
  tab <- data.table::fread(path)
  stopifnot(identical(names(tab), c("transcript_id", "count")),
            is.numeric(tab$count), all(is.finite(tab$count)), all(tab$count >= 0))
  stable <- function(x) sub("\\.[0-9]+(?=_PAR_Y$|$)", "", sub("\\|.*", "", x), perl = TRUE)
  source_ids <- stable(tab$transcript_id)
  target <- stable(index$transcripts)
  stopifnot(!anyNA(source_ids), !anyNA(target), all(nzchar(source_ids)),
            !anyDuplicated(source_ids), !anyDuplicated(target))
  pos <- match(source_ids, target)
  kept <- !is.na(pos)
  total <- sum(tab$count)
  matched <- sum(tab$count[kept])
  if (total <= 0 || matched <= 0) stop("No positive long-read counts match the MPAQT transcript index")
  if (sample != "H146" && matched / total < 0.95)
    stop("Less than 95% of long-read count mass matches the MPAQT index.")
  message(sample, ": ", signif(100 * matched / total, 5), "% of counts match the MPAQT index")

  # The published 2.5.1 image matches full headers only. Keep all index rows
  # and 17 significant digits so fractional long-read counts round-trip.
  counts <- numeric(length(target))
  counts[pos[kept]] <- tab$count[kept]
  aligned <- tempfile(fileext = ".tsv")
  on.exit(unlink(aligned), add = TRUE)
  writeLines(c("transcript_id\tcount",
               paste(index$transcripts, sprintf("%.17g", counts), sep = "\t")), aligned)
  data <- mpaqt::mpaqt_prepare_long_reads(
    index = index, bambu_counts = aligned, sample_id = sample,
    output_dir = file.path("results", "counts", sample), verbose = FALSE
  )
  stopifnot(identical(names(data$counts), index$transcripts),
            isTRUE(all.equal(as.numeric(data$counts), counts, tolerance = 1e-14)))
  data
}
