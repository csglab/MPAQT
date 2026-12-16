# MPAQT installation smoke tests

Run these checks as each MPAQT 2.5.1 distribution becomes available. The
checks verify the installed version, native registration and index creation
through these installation paths.

- Conda package `r-mpaqt=2.5.1` from csglab
- stable Apptainer image `library://csglab/mpaqt/mpaqt:2.5.1`
- GitHub installation with `pak::pak("csglab/MPAQT")`.

The Apptainer check targets the published Sylabs image. The versioned demo
SIF on Zenodo is a separate artifact. The compiled Conda build string can
vary by platform. The test verifies the channel, version and native routines.

The tests generate a four-transcript, two-gene FASTA/GTF reference. Each gene
has two mostly shared isoform sequences with a small unique region, so the
reference exercises realistic ambiguous equivalence classes. All three
installations run the same `mpaqt_index()` assertions.

The Conda solves explicitly include the `defaults` channel because the
`r-gpboost` dependency is currently distributed from that channel.

## Known v2.4.0 indexing limitation

During development of this harness, an earlier toy reference containing only
uniquely mapping transcripts exposed a v2.4.0 type mismatch when a Kallisto
`matrix.ec` file contains only singleton ECs. `data.table::fread()` infers the
EC transcript column as integer, but the distance lookup later uses character
EC names. The paired-isoform reference used here represents the normal
ambiguous-EC use case and passes, but the singleton-only case remains
unresolved because this work intentionally does not modify R source.

Before running the Apptainer test (including through `run-all.sh`), configure
the Sylabs Cloud remote so the CSG Lab library image can be pulled:

```bash
apptainer remote add --no-login SylabsCloud cloud.sycloud.io
apptainer remote use SylabsCloud
```

Run all tests:

```bash
# Optional: configure GITHUB_PAT to avoid GitHub API rate limits.
tests/install-smoke/run-all.sh
```

The scripts keep the requested Conda environments, `mpaqt2` and
`mpaqt2-local`. They refuse to replace existing environments unless explicitly
requested:

```bash
tests/install-smoke/run-all.sh --recreate
```

Logs and generated indices are written under
`${MPAQT_INSTALL_SMOKE_ROOT:-/tmp/mpaqt-install-smoke}`.
