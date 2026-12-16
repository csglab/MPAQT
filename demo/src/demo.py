"""Tutorial runner. Run from mpaqt-demo. Uses full libraries in both routes."""
import argparse, json, os, re, gzip, shutil, subprocess, sys, tempfile
from pathlib import Path
from manifest import (Asset, sources, GEO_FL, GEO_COLUMNS, H146_BULK, OARFISH_MATRIX, ZENODO_RECORD, ZENODO_FILES,
                      OARFISH_FEATURES, OARFISH_BARCODES, relative_asset)
from fetch import fetch_asset, file_digest, request
from analysis_inputs import barcode_map, pool_oarfish, write_geo_counts
from score import read_tpm, events, ref_sc, H146, report, export_sc, export_bulk
SRC=Path(__file__).resolve().parent
ROOT=SRC.parent
OBJ=ROOT/'objects'
CACHE=ROOT/'work'
RESULTS=ROOT/'results'
DATA=ROOT/'data'
IMAGE="mpaqt-2.5.1.sif"
def require(ok,why):
    if not ok:raise ValueError(why)
def objects(nd,sc,full):
    names=[IMAGE]
    if nd and not full:names.append("neurodiff_index_gencode-v38_75bp.rds")
    if sc:
        names.append("combined_gtex_utr.rds")
        if not full:names+=["h146_index_gencode-v44_90bp.rds","h146_prequant_3p-bias.rds"]
    return names
def place(dest,paths,compressed=False):
    dest.parent.mkdir(parents=True,exist_ok=True)
    if len(paths)==1 and not compressed and dest.is_file() and dest.samefile(paths[0]):return
    with tempfile.TemporaryDirectory(dir=dest.parent) as s:
        t=Path(s)/dest.name
        link=len(paths)==1 and not compressed
        if link:
            try:os.link(paths[0],t)
            except OSError:link=False
        if not link:
            with t.open("wb") as out:
                for p in paths:
                    with (gzip.open if compressed else open)(p,'rb') as stream:
                        shutil.copyfileobj(stream,out,2**20)
        os.replace(t,dest)
def download(names, record, local_only=False):
    """Install selected demo files, or verify them locally on a compute node."""
    require(bool(re.fullmatch(r"[0-9]+", record)), "Expected a numeric Zenodo record ID.")
    published = record == ZENODO_RECORD
    entries = {}
    if not published and not local_only:
        # Keep support for an explicitly selected alternative record.
        with request("https://zenodo.org/api/records/" + record) as f:
            entries = {j['key']:j for j in json.load(f)['files']}
    cache = CACHE / ("record-" + record)
    for name in names:
        dest = OBJ / name
        if published:
            size, md5, sha256 = ZENODO_FILES[name]
            if dest.is_file():
                require(dest.stat().st_size == size and file_digest(dest) == sha256,
                        f"{dest} differs from the published MPAQT 2.5.1 file. "
                        "Move that copy aside and rerun the download command.")
                print(f"Verified {name} (SHA-256)")
                continue
        if local_only:
            require(dest.is_file() and dest.stat().st_size > 0,
                    f"Missing {dest}. Run the matching --download command first.")
            continue
        require(not dest.exists(), f"Expected a file at {dest}.")
        if not published:
            require(name in entries, "Record is missing " + name)
            info = entries[name]
            size = int(info['size'])
            algo, md5 = info['checksum'].split(':', 1)
            require(algo == "md5" and re.fullmatch(r'[0-9a-f]{32}', md5),
                    "Invalid record checksum for " + name)
        asset = Asset(name, f"https://zenodo.org/records/{record}/files/{name}?download=1", size, md5)
        fetch_asset(cache, asset)
        path = cache / relative_asset(asset)
        if published:
            require(path.stat().st_size == size and file_digest(path) == sha256,
                    f"SHA-256 mismatch for {name} in the MPAQT 2.5.1 download cache.")
            print(f"Verified {name} (SHA-256)")
        place(dest, [path])

def run(*cmd):
    tmp=CACHE/'tmp';tmp.mkdir(parents=True,exist_ok=True)
    args=["apptainer","exec","--cleanenv","--containall","--bind",str(ROOT)+":/demo",
          "--pwd","/demo","--env","OMP_NUM_THREADS=16,OPENBLAS_NUM_THREADS=1,TMPDIR=/demo/work/tmp",
          str(OBJ/IMAGE)]+list(cmd)
    subprocess.run(args,cwd=ROOT,check=True)
def prepare(assets,nd,sc):
    files={}
    for a in assets:
        fetch_asset(CACHE,a)
        files[a.name]=CACHE/relative_asset(a)
    for name,p in files.items():
        if '/gencode.' in name:place(DATA/'reference'/p.stem,[p],True)
    if nd:
        dest=DATA/'neurodiff'
        for n in ('qpcr.tsv','event-isoforms.tsv'):place(dest/n,[SRC/n])
        for n,p in files.items():
            if n.startswith('SRR'):place(dest/n,[p])
        for sample,column in GEO_COLUMNS.items():
            sub=dest/sample
            sub.mkdir(parents=True,exist_ok=True)
            write_geo_counts(files[GEO_FL.name],column,sub/'geo.counts.tsv')
    if sc:
        dest=DATA/'h146';dest.mkdir(parents=True,exist_ok=True)
        barcode_map(files,dest)
        pool_oarfish(files[OARFISH_MATRIX],files[OARFISH_FEATURES],files[OARFISH_BARCODES],files['H146_BC_list.txt'],dest)
        for mate in ["R1","R2"]:
            lanes=[files[n] for n in sorted(files) if n.startswith("SC_GEX") and "_"+mate+"_" in n]
            require(len(lanes)==2,"Expected two lanes")
            place(dest/(mate+".fastq.gz"),lanes)
        for n in H146_BULK:place(dest/n,[files[n]])
        ref="data/reference/gencode.v44.transcripts.fa"
        idx="data/h146/bulk.idx"
        run("kallisto","index","-i",idx,ref)
        run("kallisto","quant","-t","16","-i",idx,"-o","data/h146/bulk",*["data/h146/"+n for n in H146_BULK])
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--demo",choices=["both","neurodiff","h146"],default="both")
    parser.add_argument("--full",action="store_true",help="build indices and fit the pooled profile")
    parser.add_argument("--record", default=os.getenv("MPAQT_ZENODO_RECORD") or ZENODO_RECORD,
                        help="Zenodo record number (default " + ZENODO_RECORD + ")")
    flags=parser.add_mutually_exclusive_group()
    for opt,desc in [('plan','print inputs'),('download','obtain prepared objects only'),('prepare','stage the full libraries and reference data'),('r','open R after preparation'),('offline','use inputs from --prepare without network access')]:
        flags.add_argument('--'+opt,action='store_true',help=desc)
    a=parser.parse_args()
    nd=a.demo!='h146';sc=a.demo!='neurodiff'
    names=objects(nd,sc,a.full)
    raw=list(sources(nd,sc,a.full))
    if a.plan:
        print(*["objects/"+n for n in names],*[asset.name for asset in raw],sep='\n')
        return
    OBJ.mkdir(exist_ok=True)
    download(names, a.record, local_only=a.r or a.offline)
    if a.download:return
    require(shutil.which("apptainer"),"Install or load Apptainer before running the demo")
    if a.r:run("R","--vanilla");return
    if not a.offline:prepare(raw,nd,sc)
    if a.prepare:return
    RESULTS.mkdir(exist_ok=True)
    name=a.demo+('_full' if a.full else '_precomputed')
    script=SRC/(name+'.R')
    run("Rscript","--vanilla","src/"+script.name)
    pred=panel=None
    if nd:
        _,pred,_=events(DATA/"neurodiff",lambda sample,m:read_tpm(RESULTS/sample/(m+".quant.csv")))
        export_bulk(RESULTS/'NeuroDiff_events.csv',pred)
    if sc:
        fits={m:read_tpm(RESULTS/(m+'.quant.csv')) for m in H146}
        panel=ref_sc(read_tpm(DATA/'h146/bulk/abundance.tsv',True),fits)
        export_sc(RESULTS/'H146_TPM.csv',fits)
    report(RESULTS/"benchmarks.html",pred,panel)
    print(RESULTS/"benchmarks.html")
if __name__=="__main__":main()
