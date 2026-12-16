# Publishing the MPAQT website and demo

## Before merging

Run the package tests and the release checks from the repository root.

```bash
bash tests/release/check-release-assets.sh
bash tests/install-smoke/check-harness.sh
Rscript --vanilla -e 'testthat::test_local(stop_on_failure = TRUE)'
```

Test the installed R package as well. With kallisto, bustools and the package dependencies available, use a temporary library for the release candidate. Run these commands in Bash from a clean checkout.

```bash
(
  set -euo pipefail
  repo=$PWD
  tmp=$(mktemp -d)
  mkdir -p "$tmp/lib"
  bash tests/install-smoke/create-toy-reference.sh "$tmp/fixture"
  cd "$tmp"
  R CMD build "$repo"
  version=$(cat "$repo/VERSION")
  R CMD INSTALL --library="$tmp/lib" "mpaqt_$version.tar.gz"
  R_LIBS="$tmp/lib${R_LIBS:+:$R_LIBS}" Rscript --vanilla \
    "$repo/tests/install-smoke/run-index-smoke.R" \
    "$tmp/fixture/toy.gtf" "$tmp/fixture/toy.fa" "$tmp/output" source
  cat "$tmp/output/PASS.txt"
)
```

## After merging into main, before tagging

1. **Run the pkgdown workflow on main.** Open [Actions → pkgdown](https://github.com/csglab/MPAQT/actions/workflows/pkgdown.yml) and choose **Run workflow** with branch `main`, or run

   ```bash
   gh workflow run pkgdown.yml --repo csglab/MPAQT --ref main
   ```

2. Check that the workflow built the intended merged commit. Wait for both **pkgdown** and the subsequent [Publish documentation](https://github.com/csglab/MPAQT/actions/workflows/publish-docs.yml) run to succeed. The first writes `gh-pages`. The second deploys it to GitHub Pages. A local site build alone leaves the live website unchanged.
3. Check the live [changelog](https://csglab.github.io/MPAQT/news/), [bulk](https://csglab.github.io/MPAQT/demo/#bulk) and [single-cell](https://csglab.github.io/MPAQT/demo/#single) sections. Verify the deployed page and download against the same merged checkout.

   ```bash
   (
     set -euo pipefail
     tmp=$(mktemp -d)
     python3 .github/scripts/package_demo.py "$tmp/expected"
     site=https://csglab.github.io/MPAQT
     curl -fsSL "$site/demo/" -o "$tmp/index.html"
     curl -fsSL "$site/demo/mpaqt-demo.zip" -o "$tmp/mpaqt-demo.zip"
     cmp "$tmp/expected/index.html" "$tmp/index.html"
     python3 - "$tmp" <<'PY'
   from pathlib import Path
   from sys import argv
   from zipfile import ZipFile
   p = Path(argv[1])
   with ZipFile(p / 'expected/mpaqt-demo.zip') as src, ZipFile(p / 'mpaqt-demo.zip') as live:
       if (sorted(src.namelist()) != sorted(live.namelist()) or
               any(src.read(name) != live.read(name) for name in src.namelist())):
           raise SystemExit("Live demo files differ from this checkout")
   print("Live demo page and ZIP match this checkout")
   PY
   )
   ```

## After publishing a GitHub Release

Publishing the release starts **Attach the MPAQT demo**. It builds `mpaqt-demo.zip` from the tagged commit. Verify the asset on the release page. To retry for an existing release, run

```bash
gh workflow run demo-release.yml --repo csglab/MPAQT --ref main -f tag=v2.5.1
```

The upload uses `--clobber` to replace the same-named asset. Verify the download after a retry. The Pages copy comes from the separate pkgdown workflow. Keep the tag and the deployed source in sync.
