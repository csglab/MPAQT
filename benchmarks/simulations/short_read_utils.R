# Shared input and output handling for the two Rsubread simulations.
read_settings <- function(required) {
    x <- commandArgs(trailingOnly = TRUE)
    allowed <- c(required, "pairs", "seed")
    names_x <- sub("=.*$", "", sub("^--", "", x))
    if (any(!grepl("^--[a-z]+=.+$", x)))
        stop("Use --name=value for each argument.")
    if (anyDuplicated(names_x) || any(!names_x %in% allowed) || !all(required %in% names_x))
        stop("Required arguments are ", paste0("--", required, collapse = ", "),
             ". Optional arguments are --pairs and --seed.")
    opt <- as.list(setNames(sub("^[^=]+=", "", x), names_x))
    integer_arg <- function(value, minimum, maximum) {
        y <- suppressWarnings(as.numeric(value))
        if (!is.finite(y) || y < minimum || y > maximum || y != floor(y))
            stop("Expected an integer from ", minimum, " to ", maximum, ".")
        as.integer(y)
    }
    opt$pairs <- if (is.null(opt$pairs)) 30000000L else integer_arg(opt$pairs, 1, 100000000)
    if (!is.null(opt$rate)) opt$rate <- integer_arg(opt$rate, 1, .Machine$integer.max)
    if (!is.null(opt$seed)) opt$seed <- integer_arg(opt$seed, 0, .Machine$integer.max)
    opt$fasta <- normalizePath(opt$fasta, mustWork = TRUE)
    if (!is.null(opt$abundance)) opt$abundance <- normalizePath(opt$abundance, mustWork = TRUE)
    if (!dir.exists(opt$topdir) && !dir.create(opt$topdir, recursive = TRUE))
        stop("Cannot create the output directory.")
    if (length(list.files(opt$topdir, all.files = TRUE, no.. = TRUE)))
        stop("Choose a new or empty output directory.")
    if (!requireNamespace("Rsubread", quietly = TRUE)) stop("Install Rsubread first.")
    opt
}

transcript_ids <- function(x) {
    ids <- sub("\\|.*", "", as.character(x))
    if (!length(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
        stop("Expected unique transcript IDs before the first pipe.")
    ids
}

read_reference <- function(opt) {
    tab <- Rsubread::scanFasta(opt$fasta)
    field <- intersect(c("Duplicated", "Duplicate"), names(tab))
    if (length(field) != 1L || !is.logical(tab[[field]]) || anyNA(tab[[field]]))
        stop("Expected a duplicate-sequence flag from scanFasta().")
    data.frame(target_id = transcript_ids(tab$TranscriptID), duplicate = tab[[field]])
}

write_simulation <- function(opt, ref, values, name, truth_file) {
    stopifnot(length(values) == nrow(ref), is.numeric(values), all(is.finite(values)),
              all(values >= 0), all(values[ref$duplicate] == 0), any(values > 0))
    counts <- Rsubread::simReads(
        transcript.file = opt$fasta, expression.levels = values,
        output.prefix = file.path(opt$topdir, name),
        paired.end = TRUE, read.length = 75L, library.size = opt$pairs,
        truth.in.read.names = TRUE
    )
    write.table(data.frame(target_id = ref$target_id, tpm = values),
                file.path(opt$topdir, truth_file), quote = FALSE,
                sep = "\t", row.names = FALSE)
    print(head(counts, 10L))
}
