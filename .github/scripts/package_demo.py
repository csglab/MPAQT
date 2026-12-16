"""Build the public demo page and a reproducible, code-only ZIP from demo/."""
import sys
import zipfile
from pathlib import Path

def build(destination):
    root = Path(__file__).resolve().parents[2] / "demo"
    page = (root / "tutorial.html").read_bytes()
    if any(anchor not in page for anchor in (b'id="bulk"', b'id="single"', b'mpaqt-demo.zip')):
        raise ValueError("The demo needs both workflow anchors and its download link")
    files = ["README.md", "run_demo.sh", "tutorial.html"]
    files.extend("src/" + name for name in (
        "analysis_inputs.py", "both.html", "both_full.R", "both_precomputed.R",
        "demo.py", "event-isoforms.tsv", "fetch.py", "h146.html", "h146_full.R",
        "h146_precomputed.R", "long_counts.R", "manifest.py", "neurodiff.html",
        "neurodiff_full.R", "neurodiff_precomputed.R", "plots.py", "qpcr.tsv", "score.py"))
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "index.html").write_bytes(page)
    filename = destination / "mpaqt-demo.zip"
    with zipfile.ZipFile(filename, "w") as archive:
        for rel in sorted(files):
            entry = zipfile.ZipInfo("mpaqt-demo/" + rel, (2026, 1, 1, 0, 0, 0))
            entry.create_system = 3
            entry.external_attr = (0o100755 if rel == "run_demo.sh" else 0o100644) << 16
            archive.writestr(entry, (root / rel).read_bytes(), compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    with zipfile.ZipFile(filename) as archive:
        if archive.testzip() or len(archive.namelist()) != len(files):
            raise ValueError("Invalid demo archive")
    print(filename)

if __name__ == "__main__":
    build(Path(sys.argv[1]))
