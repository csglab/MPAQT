# MPAQT demo

Download [mpaqt-demo.zip](https://csglab.github.io/MPAQT/demo/mpaqt-demo.zip), extract it and open [tutorial.html](tutorial.html) to explore the saved MPAQT 2.5.1 results. Run the commands from the extracted `mpaqt-demo/` directory. The commands below generate a fresh report in `results/benchmarks.html`.

Use an x86-64 Linux machine with Python 3.9 or newer and Apptainer. The demo was tested with Apptainer 1.3.5. The image supplies R 4.4.0, MPAQT 2.5.1, kallisto 0.51.1 and bustools 0.45.1. Give the demo a writable directory, space for full libraries and intermediate files, and access to 16 CPUs. The 2.5.1 fit jobs requested 192 GB of memory per job. This allocation includes headroom. Run one fit at a time. Allow approximately 10–25 minutes per H146 fit with a prior, depending on hardware. The first phase needs internet access.

## Prepare the data

The [MPAQT 2.5.1 demo files on Zenodo](https://zenodo.org/records/25219483) ([DOI 10.5281/zenodo.25219483](https://doi.org/10.5281/zenodo.25219483)) include the Apptainer image, two indices, the pooled 3′ bias profile and the GTEx+UTR prior. The five files total 1.35 GB. Both workflows download another 44.5 GB. Combining the 10x lanes uses another 8 GB. Allow at least 55 GB for those files alone, plus working space for counts and results.

```bash
bash run_demo.sh --plan
bash run_demo.sh --download --record 25219483
bash run_demo.sh
```

The first command lists the required inputs. The download command retrieves the prepared files into `objects/` and verifies the SHA-256 checksums against the release manifest in `src/manifest.py`. You can omit `--record 25219483` because this record is the default. If you downloaded the files manually, place them in `objects/` under their original names and skip the download command. The run command retrieves missing demo files and downloads the remaining public inputs, counts the full libraries and fits the models. Open `results/benchmarks.html`. Existing files in `results/` with the same names are replaced on a new run.

For a single example, use `--demo neurodiff` or `--demo h146` throughout. To rebuild the indices and pooled bias profile from the source data, add `--full` to each command. The full workflow writes regenerated objects under `work/rebuilt/`. Both routes use the same prepared GTEx+UTR prior and the same deposited long-read counts.

```bash
bash run_demo.sh --demo neurodiff
bash run_demo.sh --demo h146
```

## Use R interactively

After obtaining the prepared objects, run the following commands in the demo directory.

```bash
bash run_demo.sh --prepare
bash run_demo.sh --r
```

Follow the R blocks in order or source `src/both_precomputed.R` inside the image. For full mode, prepare with `--full` and use `src/both_full.R`. For one workflow, replace `both` with its name. The runner can also complete an unattended analysis from prepared inputs using `bash run_demo.sh --offline`. Keep the same workflow and preparation settings across commands.

## Data and outputs

- NeuroDiff uses the paired Illumina runs SRR29713586, SRR29713585, SRR29713582 and SRR29713581 and the matched full-length transcript counts from [GSE271527](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE271527). The two reference tables in `src/` provide the transcript assignments for nine cassette exons and their RT-qPCR measurements. The output `results/NeuroDiff_events.csv` contains both estimated changes and the measurements.
- LongBench uses the pooled single-cell libraries, sample barcode annotations, Oarfish transcript counts and matched H146 bulk FASTQs. `results/H146_TPM.csv` contains all five estimates, including transcripts with zero bulk TPM. The figures report Pearson correlations for the subset with positive bulk TPM.
- The full asset names, source URLs and integrity checks are in `src/manifest.py`. The two workflows use GENCODE v38 and v44, respectively. Long-read tables contain `transcript_id` and `count`. `src/long_counts.R` aligns the IDs to the index headers before calling `mpaqt_prepare_long_reads()`. This keeps the kit compatible with the original 2.5.1 image.
- To compare the alternate models, use the short-read, long-read and joint examples in the generated HTML. The two comparison sections start collapsed. Expand one to show its scoring code under each fit. Downloading the R examples includes all comparison steps for the selected route, even if the sections are collapsed. You can also save any figure as SVG.
