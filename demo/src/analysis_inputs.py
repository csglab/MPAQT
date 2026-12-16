"""Prepare LongBench cluster assignments, H146 Oarfish counts and NeuroDiff counts."""
import collections
import csv
import gzip
import math
import re
from pathlib import Path


from manifest import LINES

TRANSCRIPT_ID = re.compile(r"ENST[0-9]+(?:\.[0-9]+)?(?:_PAR_Y)?")
VERSION = re.compile(r"\.[0-9]+(?=_PAR_Y$|$)")

def barcode_map(files, out):
    owner = {}
    for line in LINES:
        barcodes = files[f"{line}_BC_list.txt"].read_text().splitlines()
        if line == "H1975" and len(barcodes) != 704:
            raise ValueError("Expected 704 author-assigned H1975 barcodes")
        for token in barcodes:
            barcode = token.strip().upper()
            if not re.fullmatch("[ACGT]{16}", barcode) or barcode in owner:
                raise ValueError(f"Invalid or multiply assigned barcode in {line}: {barcode}")
            owner[barcode] = line
    if len(owner) != 3850:
        raise ValueError("Expected 3,850 assigned cells across the eight cell lines")
    with (out / "clusters.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["barcode", "cluster"])
        writer.writerows(sorted(owner.items()))
    (out / "all.txt").write_text("".join(b + "\n" for b in sorted(owner)))


def oarfish_features(path):
    features = []
    with gzip.open(path, "rt") as inp:
        for row in csv.reader(inp, delimiter="\t"):
            fields = [field.split("|", 1)[0].strip() for field in row]
            ids = {field for field in fields if TRANSCRIPT_ID.fullmatch(field)}
            if len(ids) > 1 or not fields or not fields[0]:
                raise ValueError(f"Invalid ONT feature row: {row}")
            features.append(next(iter(ids)) if ids else fields[0])
    if not features or len({VERSION.sub("", tx) for tx in features}) != len(features):
        raise ValueError("Empty or duplicated IDs in the public transcript list")
    return features


def pool_oarfish(matrix, features_file, barcodes_file, h146_barcodes, out):
    features = oarfish_features(features_file)
    with gzip.open(barcodes_file, "rt") as f:
        cells = [re.sub(r"-1$", "", line.strip()) for line in f]
    if not all(re.fullmatch("[ACGT]{16}", cell) for cell in cells) or len(set(cells)) != len(cells):
        raise ValueError("Invalid or duplicated matrix barcode")
    targets = set(h146_barcodes.read_text().splitlines())
    selected = [cell in targets for cell in cells]
    if not any(selected):
        raise ValueError("No H146 barcodes matched the deposited matrix")
    counts = [0.0] * len(features)
    with gzip.open(matrix, "rt") as source:
        header = source.readline().lower().split()
        if (header[:3] != ["%%matrixmarket", "matrix", "coordinate"] or
                header[3:] not in (["real","general"], ["integer","general"])):
            raise ValueError("Expected a real or integer Matrix Market coordinate matrix")
        dims = next(line for line in source if line.strip() and not line.startswith("%"))
        nr, nc, expected = map(int, dims.split())
        if len(cells) == len(features):
            raise ValueError("Cannot determine the cell axis of a square Oarfish matrix")
        if (nr, nc) == (len(cells), len(features)):
            cells_first = True
        elif (nr, nc) == (len(features), len(cells)):
            cells_first = False
        else:
            raise ValueError(f"Oarfish dimensions {nr} x {nc} disagree with its feature and barcode files")
        entries = 0
        for line in source:
            if not line.strip() or line.startswith("%"):
                continue
            i, j, value = line.split()
            i, j, value = int(i)-1, int(j)-1, float(value)
            if not (0 <= i < nr and 0 <= j < nc and math.isfinite(value) and value >= 0):
                raise ValueError("Invalid coordinate or count in Oarfish matrix")
            cell, tx = (i, j) if cells_first else (j, i)
            if selected[cell]:
                counts[tx] += value
            entries += 1
    if entries != expected or not math.isfinite(sum(counts)) or sum(counts) <= 0:
        raise ValueError("Incomplete Oarfish matrix or empty H146 counts")
    with (out/"oarfish.counts.tsv").open("w") as f:
        f.write("transcript_id\tcount\n")
        for tx, count in zip(features, counts):
            f.write(f"{tx}\t{count:.17g}\n")
    with (out/"barcode-support.tsv").open("w") as f:
        f.write("barcode\tpresent_in_oarfish\n")
        observed = set(cells)
        for cell in sorted(targets):
            f.write(f"{cell}\t{int(cell in observed)}\n")
    return {"matrix_rows": nr, "matrix_cols": nc, "matrix_entries": entries,
            "barcodes_in_matrix": len(cells), "H146_barcodes_assigned": len(targets),
            "H146_barcodes_in_matrix": sum(selected), "H146_count_sum": sum(counts)}


def write_geo_counts(path, column, out):
    """Write one sample's deposited GEO full-length counts as a transcript_id/count table."""
    rows, total = 0, 0.0
    with gzip.open(path, "rt", newline="") as f, out.open("w", newline="") as g:
        reader = csv.DictReader(f)
        if "associated_transcript" not in (reader.fieldnames or []) or column not in reader.fieldnames:
            raise ValueError(f"{path} lacks the associated_transcript or {column!r} column")
        writer = csv.writer(g, delimiter="\t", lineterminator="\n")
        writer.writerow(["transcript_id", "count"])
        for row in reader:
            value = float(row[column])
            if not math.isfinite(value) or value < 0:
                raise ValueError(f"Invalid count {row[column]!r} for {row['associated_transcript']}")
            writer.writerow([row["associated_transcript"], row[column]])
            rows += 1
            total += value
    if rows == 0 or total <= 0:
        raise ValueError(f"No positive counts in column {column!r} of {path}")
    return {"rows": rows, "total_counts": total}
