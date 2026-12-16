# Simulate paired short reads and long-read counts

These examples adapt Michael Apostolides' simulation scripts. They are separate from the [MPAQT demo](https://csglab.github.io/MPAQT/demo/), which uses public experimental data.

## Inputs

Run the commands from this directory. Both short-read examples require R and [Rsubread](https://bioconductor.org/packages/Rsubread/). Use the uncompressed GENCODE v38 human transcript FASTA. Set `FASTA` to its location. Keep `short_read_utils.R` alongside both scripts. Each run requires a new or empty output directory.

```bash
FASTA=/path/to/gencode.v38.transcripts.fa
```

Both scripts generate 30 million paired-end fragments by default, with 75 bases per mate and truth in the read names. To test the commands on fewer pairs, append `--pairs=10000` to the short-read commands. The optional `--seed` sets R's random seed. Record the seed and Rsubread version with new results. The example seeds and exponential rate below are illustrative.

## Exponential expression profile

[simReads.rexp_rate.R](simReads.rexp_rate.R) draws one expression weight from an exponential distribution for each nonduplicated sequence. Supply a positive integer rate. The `tpm` column holds the original relative weights. The long-read generator rescales them to a total of one million.

```bash
Rscript simReads.rexp_rate.R --fasta="$FASTA" --rate=1 --topdir=example-exp --seed=101
Rscript simulate_long_reads.R example-exp/TPMs.tsv example-exp/long_reads.tsv 123 200000
```

## MDA-MB-231 expression profile

[simReads.MDA-MB-231.R](simReads.MDA-MB-231.R) uses the V2 naming convention. Supply a kallisto abundance table for the MDA-MB-231 sample, with `target_id` and `tpm` columns and the same transcript set as the FASTA. The script matches IDs before the first pipe, keeps transcript versions and assigns TPMs in FASTA order. It stops on missing, extra or ambiguous IDs. For sequences repeated in the FASTA, both short-read scripts set the expression of subsequent copies to zero.

```bash
Rscript simReads.MDA-MB-231.R --fasta="$FASTA" \
  --abundance=/path/to/abundance_transcripts.tsv --topdir=example-mda --seed=102
Rscript simulate_long_reads.R example-mda/MDA-MB-231.TPMs.V2.tsv example-mda/long_reads.tsv 123 200000
```

## Long-read counts from a TPM table

[simulate_long_reads.R](simulate_long_reads.R) takes a TSV with unique transcript IDs in the first column and nonnegative weights in a column named `tpm`. It uses base R. The script draws one Poisson count per transcript with mean equal to the transcript's share of total expression times the expected library size. The last two arguments are the seed and expected total, defaulting to 123 and 200,000. The realized total varies.

The output contains `transcript_id` and `count`. Pass it to `mpaqt_prepare_long_reads()` as `bambu_counts`.
