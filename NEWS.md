# mpaqt 2.5.1

## Quantification

- **Long reads alone.** Supply `lr_counts` and leave `sr_counts = NULL` in `mpaqt_quant()` or `mpaqt_postquant()`.
- **Performance.** C++ kernels handle read simulation during indexing and the prequantification and postquantification E-steps. GPBoost builds the design matrix with fewer copies. Increase `k` to refit the prior less frequently.
- **Per-call settings.** Choose `backend = "cpp"` (default) or `backend = "R"`. Prior updates start at `prior_start` and repeat every `k` iterations. The default is `1L`. The source package also accepts `prior_update_interval` as an alternative to `k`.
- **Optional checkpoints.** Pass `checkpoint` to the quantification functions to save or resume a fit. Single-cell fits use separate checkpoints for each cluster.
- **Inputs and outputs.** `mpaqt_prepare_long_reads()` recognizes transcript IDs with GENCODE headers and version suffixes. `generate_prior()` writes expression PCs from a reference TPM matrix. `mpaqt_save_inferred_counts()` exports transcript counts for short-read and joint fits.
- **Paired-end bulk reads.** New bulk FASTQ runs count each pair once by default. Use `paired = FALSE` to count mates separately. Existing BUS and RDS inputs retain their counts.

## Examples

Run the [MPAQT demo](https://csglab.github.io/MPAQT/demo/) with the [prepared objects on Zenodo](https://zenodo.org/records/25219483). The [simulation code](https://github.com/csglab/MPAQT/tree/main/benchmarks/simulations/) generates paired short reads and long-read counts from the same expression profile.
