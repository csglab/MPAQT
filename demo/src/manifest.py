"""Versioned public inputs for the MPAQT demonstrations."""
from dataclasses import dataclass
import json
from pathlib import Path


@dataclass(frozen=True)
class Asset:
    name: str
    url: str
    size: int = 0
    digest: str = ""
    part_mib: int = 0
    reads: int = 0


# MPAQT 2.5.1 demo objects. Sizes and SHA-256 come from the tested release.
# The MD5 values are from the public Zenodo record.
ZENODO_RECORD = "25219483"
ZENODO_FILES = {  # filename: (bytes, MD5, SHA-256)
    "mpaqt-2.5.1.sif": (
        479449088, "1cd131b63a60947250cfcb4369380cb1",
        "87954190160da1dad95ba2499d6c1b37db94eb5cf4d94d073b210739b1f1576f"),
    "neurodiff_index_gencode-v38_75bp.rds": (
        166474400, "2670f9aea8244330d9e9483c2ccfa4a5",
        "710f45da02fbcfdb23d3042821fc1e52e5af2ec34346ea049e266a24d85ada7f"),
    "h146_index_gencode-v44_90bp.rds": (
        177285828, "f650f0e0694e3c66fbbb37e96499bc25",
        "30e22108037133ae74091432fcbc7d3298c887aefc47edb98dcb8a596cbefaae"),
    "h146_prequant_3p-bias.rds": (
        2828040, "891a3d20aec7a3349c88b3a7788b183b",
        "6235468d5660d64fb3f41a8f979283ec36fbdd337f465c31ea7c39ea46c84b2f"),
    "combined_gtex_utr.rds": (
        524275845, "ec6c17a849af086b11c8e8033a54d958",
        "dd040bb58202f6462b557b391305bf289a539a08d83dbc17d04142b548d50d9c"),
}

S3 = "https://longbench-data.s3.ap-southeast-2.amazonaws.com"
GENCODE = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human"
# Published release-directory MD5SUMS, in annotation/transcriptome/genome order.
REFERENCE_MD5 = {
    44: ("ee330cfe6d0654ba9b9cf434d5c1bfb1", "a30369535731a2fdaa6add9b3530756a", "9c3fc2ca260a767530dddb0f26721a6b"),
    38: ("16fcae8ca8e488cd8056cf317d963407", "71edae00015bf15b3fe05695b0ef9f6d", "71b78189dc2a7b7e7af802949f168aa7"),
}
H146_BULK = {"H146_S1_R1_001.fastq.gz": (3357606456, "156d52b5a49376a083859f90a20e7ac9-401"),
             "H146_S1_R2_001.fastq.gz": (3410257163, "dfd2b0759dbbcbdfac9ac2dc9367e000-407")}
# Deposited Iso-Seq full-length counts (GEO GSE271527), for the joint fits.
GEO_FL = Asset("GSE271527_processed_counts_long_read_FL_count.csv.gz",
               "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE271nnn/GSE271527/suppl/"
               "GSE271527_processed_counts_long_read_FL_count.csv.gz",
               1620365, "2327869a15a0aae3aea3dca88f398da0")
GEO_COLUMNS = {"day0_rep1": "hESC (day 0) - rep 1", "day0_rep2": "hESC (day 0) - rep 2",
               "day61_rep1": "Differentiated (day 61) - rep 1",
               "day61_rep2": "Differentiated (day 61) - rep 2"}
LINES = {
    "H146": (7208, "87a0cd6e97fd7989568a63564f65a9aa"),
    "H1975": (11968, "b6722051192e976ba8d4e0624786f00c"),
    "H211": (5406, "f97190e484dfcaa26dc893e0e5b765d3"),
    "H2228": (13464, "ea70dbf7d57e9d6d0802271796c4e142"),
    "H526": (3978, "df6730dc68e2503c66cadf76bd63c448"),
    "H69": (7038, "98c4b256c43ead26f491c4ca109f3fd2"),
    "HCC827": (8500, "58295da18a199e086e8996ffc468ee02"),
    "SHP77": (7888, "dda3a03775c568b91751451841d1d14c"),
}
OARFISH_BARCODES = "ont_sc_transcript_count_barcodes.tsv.gz"
OARFISH_FEATURES = "ont_sc_transcript_count_features.tsv.gz"
OARFISH_MATRIX = "ont_sc_transcript_count_matrix.mtx.gz"
OARFISH = {
    OARFISH_BARCODES: (22831, "95f0033096db0bf9ad2678700b10920c", 0),
    OARFISH_FEATURES: (990071, "b77fe79be22b556956bcad17edda4246", 0),
    OARFISH_MATRIX: (136117186, "f14d4cbb6775b333939b31a2812ca3ef-17", 8),
}
LONG_BENCH = {
    "SC_GEX_S14_L001_R1_001.fastq.gz": (1209157002, "0fa1d15cf5c1b18907832f10b1f33698-145"),
    "SC_GEX_S14_L001_R2_001.fastq.gz": (2661150939, "f2a2c68155398e351470fcbde6000b97-318"),
    "SC_GEX_S14_L002_R1_001.fastq.gz": (1285790205, "2655d35bb9489c8e0c8867a4afa925b9-154"),
    "SC_GEX_S14_L002_R2_001.fastq.gz": (2811490862, "127e1e421546141f93a40cd93570ce10-336"),
}
ILLUMINA = {
    "SRR29713586": ((3632424164, "96e33d605dc7f14325f5086bc2546495"), (3959335093, "792b50f463274caec0a6e391653f6b36")),
    "SRR29713585": ((3422898890, "31b81148da933255c454187655702977"), (3794973066, "f8d0e7625c3f7124621e34311e6ef7f7")),
    "SRR29713582": ((3365006225, "c171952a3d257dc5297c8227d034dad1"), (3649157431, "2d341a5d4df2768452a2eb331a40d924")),
    "SRR29713581": ((3686419837, "45cf1d192bcabd116d070541b7e670c9"), (4104529437, "38835826e438281693c77ec7a38fa858")),
}
def ena(run, filename):
    # ENA puts digits beyond the first six in a zero-padded subdirectory.
    suffix = run[9:]
    bucket = suffix.zfill(3) + "/" if suffix else ""
    return f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{run[:6]}/{bucket}{run}/{filename}"


def relative_asset(asset):
    if asset.reads:
        raise ValueError("Full-depth analysis requires complete source files")
    return Path("inputs") / "public" / asset.name
def sources(nd, sc, full):
    if nd:
        yield GEO_FL
        for sr,mates in ILLUMINA.items():
            for i,(size,md5) in enumerate(mates,1):
                name=f"{sr}_{i}.fastq.gz"
                yield Asset(name,ena(sr,name),size,md5)
    if sc:
        for line,(size,md5) in LINES.items():
            name=f"{line}_BC_list.txt"
            yield Asset(name,f"{S3}/processed/cell_line_annotation/merged_annotation/sc/{name}",size,md5)
        for name,(size,etag) in {**LONG_BENCH,**H146_BULK}.items():
            yield Asset(name,f"{S3}/raw/fastq/{name}",size,etag,8)
        for name,(size,digest,part) in OARFISH.items():
            yield Asset(name,f"{S3}/processed/count_matrices/{name}",size,digest,part)
    for v,enabled in ((38,nd and full),(44,sc)):
        if not enabled:continue
        for i,suffix in enumerate(["annotation.gtf.gz","transcripts.fa.gz"]):
            if not full and i==0:continue
            n=f"gencode.v{v}."+suffix
            yield Asset(f"v{v}/"+n, f"{GENCODE}/release_{v}/"+n,digest=REFERENCE_MD5[v][i])
