// Generate transcript-derived reads in chunks for index construction.

#include "mpaqt_rounding.h"
#include <Rcpp.h>
#include <cstdio>
#include <string>
#include <vector>
using namespace Rcpp;

// [[Rcpp::export]]
List index_simulate_chunk(CharacterVector tr_seq,
                           IntegerVector  tr_len,
                           IntegerVector  num_reads,
                           NumericVector  read_id_start,
                           int            read_length,
                           int            stride,
                           std::string    fastq_path,
                           std::string    read_qual) {
    const R_xlen_t nt = tr_seq.size();
    if (stride != 1) stop("index_simulate_chunk: stride != 1 is not supported "
                          "(use stride = 1)");

    // Total rows: sum of the per-transcript position counts. Use num_reads, the same value the
    // chunking used, so the returned vectors line up with what the caller already allocated.
    double total = 0;
    for (R_xlen_t i = 0; i < nt; ++i) total += (double) num_reads[i];
    if (total > 2147483647.0) stop("index_simulate_chunk: chunk exceeds 2^31 reads");
    const R_xlen_t n = (R_xlen_t) total;

    NumericVector  start(n), end(n);
    IntegerVector  read_id(n);

    std::FILE *fp = std::fopen(fastq_path.c_str(), "wb");
    if (fp == NULL) stop("index_simulate_chunk: cannot open %s", fastq_path);

    std::string buf;
    buf.reserve(1 << 22);
    const char *qual = read_qual.c_str();

    R_xlen_t k = 0;
    for (R_xlen_t i = 0; i < nt; ++i) {
        const char *seq = CHAR(STRING_ELT(tr_seq, i));
        const int   nr  = num_reads[i];
        const double rid0 = read_id_start[i];
        for (int j = 0; j < nr; ++j) {
            const int s = 1 + j * stride;              // 1-based, as seq(1, ..., by=stride)
            const int e = s + read_length - 1;
            start[k]   = (double) s;
            end[k]     = (double) e;
            read_id[k] = (int) (rid0 + j);

            // Assign a unique identifier to each simulated read.
            buf += "@r";
            buf += std::to_string((long long) read_id[k]);
            buf += '\n';
            buf.append(seq + (s - 1), (size_t) read_length);
            buf += "\n+\n";
            buf += qual;
            buf += '\n';
            ++k;

            if (buf.size() > (1u << 21)) {
                if (std::fwrite(buf.data(), 1, buf.size(), fp) != buf.size()) {
                    std::fclose(fp); stop("index_simulate_chunk: write failed");
                }
                buf.clear();
            }
        }
    }
    if (!buf.empty() && std::fwrite(buf.data(), 1, buf.size(), fp) != buf.size()) {
        std::fclose(fp); stop("index_simulate_chunk: write failed");
    }
    if (std::fclose(fp) != 0) stop("index_simulate_chunk: close failed");

    if (k != n) stop("index_simulate_chunk: emitted %lld reads, expected %lld",
                     (long long) k, (long long) n);

    return List::create(_["start"] = start, _["end"] = end, _["read_id"] = read_id);
}
