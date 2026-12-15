# SPDX-License-Identifier: MIT
"""Rebuild the 0.6.2 inputs from source files without overwriting input/."""
import argparse
from contextlib import nullcontext
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen
from zipfile import ZipFile

from source.prepare_tables import headers, keren, merge, require

ROOT = Path(__file__).resolve().parent
SRC = ROOT/"source"
DEST = ROOT/"reconstructed"
DATA = ROOT/"data"
EXPORT = "zhang2026_asv_gtdb_taxonomy.csv"
PUBLIC = "https://"


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def checked(path, spec):
    require(path.is_file(), "Missing source: " + str(path))
    require(path.stat().st_size == spec["bytes"] and sha256(path) == spec["sha256"],
            "Source differs from the 0.6.2 snapshot: " + str(path) +
            ". Check the repository item and download version in DOWNLOADS.md.")


def obtain(path, item):
    """Fetch a complete public file only after explicit --download."""
    url = item["download"]
    require(url.startswith(PUBLIC), "Expected HTTPS source")
    try:
        with TemporaryDirectory(dir=path.parent) as tmp:
            part = Path(tmp)/path.name
            request = Request(url, headers={"User-Agent":"ANAMMOX_correlation_analysis/0.6.2"})
            with urlopen(request, timeout=120) as r, part.open("wb") as f:
                require(r.geturl().startswith(PUBLIC), "Unexpected redirect")
                for block in iter(lambda: r.read(1024*1024), b""):
                    f.write(block)
                    require(f.tell() <= item["bytes"], "Unexpected source size")
            checked(part, item)
            if not path.exists():
                part.rename(path)
    except (OSError, ValueError) as exc:
        raise RuntimeError(f"Cannot download {path.name}. Use {item['project']} and save the "
                           f"listed item in {path.parent}. Details: {exc}") from exc


def midas(raw, work, out):
    # Read only named members. The upstream ZIP also contains unrelated studies and tables.
    data = work/"MiDAS4"
    data.mkdir()
    with ZipFile(raw/"Dueholm2021a_data.zip") as archive:
        for name in ("V4ASV.tab","V4ASV_vs_GTDB_SSU_r89.sintax",
                     "2020-07-03_Sequencing_metadata.txt","DataS1_210413.txt"):
            with archive.open(name) as member, (data/name).open("wb") as dest:
                shutil.copyfileobj(member, dest)
    for args in [(SRC/"midas.py", data, out), (ROOT/"extract_midas.py", data, out),
                 (SRC/"extract_midas4_gtdb_subset.py", "--dir", data, "--out", out)]:
        subprocess.run([sys.executable, *map(str,args)], check=True)
    # Match the archived Windows CSV convention across platforms.
    for f in out.glob("midas*.csv"):
        data = f.read_bytes().replace(b"\r\n", b"\n")
        f.write_bytes(data.replace(b"\n", b"\r\n"))


def check_fastq(folder, items, output=None):
    """Validate original bytes and optionally stage uncompressed reads for DADA2."""
    files = [n for n in items if n.endswith(".fastq")]
    require(len(files)==10, "Expected ten Zhang FASTQs")
    found = {p.name for p in folder.glob("*.fastq*")}
    expected = set()
    for name in files:
        path = folder/name
        if path.is_file():
            checked(path, items[name])
            if output is not None:
                shutil.copyfile(path, output/name)
        else:
            path = folder/(name+".gz")
            require(path.is_file(), "Missing FASTQ or FASTQ.GZ for " + name)
            h = hashlib.sha256()
            size = 0
            with gzip.open(path,"rb") as stream, ((output/name).open("wb") if output is not None else nullcontext()) as dest:
                for chunk in iter(lambda: stream.read(1024*1024), b""):
                    size += len(chunk)
                    require(size<=items[name]["bytes"], "Unexpected read file size for " + name)
                    h.update(chunk)
                    if output is not None:
                        dest.write(chunk)
            require(size==items[name]["bytes"] and h.hexdigest()==items[name]["sha256"],
                    "Decompressed FASTQ differs from Zhang (2026): " + name)
        expected.add(path.name)
    require(found==expected, "Use just one copy per sample in the ten-file FASTQ directory.")


def check_zhang(items):
    library = json.loads((DATA/"manifest.json").read_text(encoding="utf8"))
    require(len(library)==13, "Expected ten read files and three CSV exports")
    for rel, spec in library.items():
        checked(DATA/rel,spec)
    checked(DATA/EXPORT,items[EXPORT])
    check_fastq(DATA/"fastq",items)
    print("PASS: Zhang (2026), 10 compressed files, 10 original FASTQ hashes and 3 CSV exports.")


def get_counts(args, items, work):
    if args.zhang_export:
        checked(args.zhang_export, items["zhang2026_asv_gtdb_taxonomy.csv"])
        return args.zhang_export, "classified Zhang export"
    if args.zhang_counts:
        return args.zhang_counts, "DADA2 counts keyed by sequence"
    require(args.zhang_fastq is not None, "Select a Zhang source")
    # Some Windows ShortRead builds misinterpret non-ASCII paths. Isolate R from
    # both the working-tree path and the original FASTQ directory.
    with TemporaryDirectory(prefix="amx061-",dir=args.r_temp) as tmp:
        tmp = Path(tmp).resolve()
        if os.name=="nt":
            require(str(tmp).isascii(), "Use --r-temp with a writable ASCII-only path")
        rdir = tmp/"reads"
        rdir.mkdir()
        check_fastq(args.zhang_fastq, items, rdir)
        shutil.copyfile(SRC/"zhang_reads.R",tmp/"zhang_reads.R")
        cmd = [args.rscript,"zhang_reads.R","--fastq_dir","reads","--out_dir","inferred",
               "--threads",str(args.threads)]
        print("Starting DADA2 on ten verified FASTQs. This can take hours.",flush=True)
        subprocess.run(cmd,cwd=tmp,check=True)
        dest = tmp/"inferred"
        shutil.copyfile(dest/"R_session.txt",work/"out"/"R_session.txt")
        counts = work/"zhang_counts_by_sequence.csv"
        shutil.copyfile(dest/"zhang_counts_by_sequence.csv",counts)
    return counts, "ten checksum-verified Zhang FASTQs"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", action="version", version="ANAMMOX_correlation_analysis 0.6.2")
    p.add_argument("--raw",type=Path,default=ROOT/"raw",help="Folder holding the five original files")
    p.add_argument("--download",action="store_true",help="Fetch missing third-party files. Supply Zhang data separately.")
    p.add_argument("--check-zhang",action="store_true",help="Verify all 13 local Zhang files offline and exit")
    p.add_argument("--check-only",action="store_true",help="Verify original input files without conversion")
    p.add_argument("--run",action="store_true",help="Analyze the verified reconstruction instead of input/")
    z = p.add_mutually_exclusive_group()
    z.add_argument("--zhang-fastq",nargs="?",const=DATA/"fastq",type=Path,help="Use local HiFi FASTQ.GZ or a supplied FASTQ directory. Requires R and dada2 for reconstruction.")
    z.add_argument("--zhang-export",type=Path,help="Original zhang2026_asv_gtdb_taxonomy.csv")
    z.add_argument("--zhang-counts",type=Path,help="Existing zhang_counts_by_sequence.csv from source/zhang_reads.R")
    p.add_argument("--r-temp",type=Path,help="Optional writable ASCII-only parent folder for R staging")
    p.add_argument("--rscript",default="Rscript",help="Rscript executable")
    p.add_argument("--threads",type=int,default=6)
    args = p.parse_args()
    if args.threads < 1 or (args.check_only and args.run) or not __debug__:
        p.error("Use positive threads, enable assertions and choose either --check-only or --run.")
    if args.r_temp:
        args.r_temp=args.r_temp.resolve()
        args.r_temp.mkdir(parents=True,exist_ok=True)
    args.raw = args.raw.resolve()
    require(args.raw != ROOT/"input" and args.raw != DEST,"Choose a separate raw directory")
    for name, digest in json.loads((SRC/"adapters.json").read_text()).items():
        require(sha256(SRC/name)==digest, "Changed conversion reference: " + name)
    items = json.loads((SRC/"originals.json").read_text())
    if args.check_zhang:
        if args.run or args.download or args.check_only or args.zhang_counts or args.zhang_fastq or args.zhang_export:
            p.error("Use --check-zhang on its own.")
        check_zhang(items)
        return
    if not any([args.zhang_counts,args.zhang_export,args.zhang_fastq]):
        args.zhang_export = DATA/EXPORT
    args.raw.mkdir(parents=True,exist_ok=True)
    missing = []
    for name,item in items.items():
        if not item["download"]:
            continue
        path = args.raw/name
        if not path.exists() and args.download:
            obtain(path,item)
        if not path.exists():
            missing.append(f"{name}  {item['download']}")
        else:
            checked(path,item)
            print("Verified",name,flush=True)
    require(not missing,"Missing originals. Use --download or supply these items:\n"+"\n".join(missing))
    expected = json.loads((ROOT/"inputs.json").read_text())
    if args.check_only:
        if args.zhang_export:
            checked(args.zhang_export,items["zhang2026_asv_gtdb_taxonomy.csv"])
        if args.zhang_fastq:
            check_fastq(args.zhang_fastq,items)
        if args.zhang_counts:
            require(args.zhang_counts.is_file(),"Missing sequence count matrix")
            print("Count matrix exists. Sequence alignment and count checks run during conversion.")
        print("Source integrity checks complete.")
        return
    with TemporaryDirectory(prefix="rebuild-work-",dir=ROOT) as tmp:
        work = Path(tmp)
        out = work/"out"
        out.mkdir()
        counts, mode = get_counts(args, items, work)
        print("Using",mode,flush=True)
        merge(args.raw, out, counts, ROOT/"input")
        headers(args.raw, out)
        keren(args.raw, out)
        midas(args.raw, work, out)
        fingerprints = {path.split("/",1)[1]:digest for path,digest in expected.items() if path.startswith("input/")}
        actual = {n:sha256(out/n) for n in fingerprints}
        mismatches = [n for n in fingerprints if actual[n]!=fingerprints[n]]
        require(not mismatches,"Rebuild differs from input hashes: "+", ".join(mismatches))
        audit = {"version":"0.6.2", "zhang":mode, "taxonomy":"frozen sequence-keyed calls",
                 "verified_public_originals":[n for n in items if items[n]["download"]],
                 "verified_input_sha256":actual}
        (out/"audit.json").write_text(json.dumps(audit,indent=2),encoding="utf8")
        DEST.mkdir(exist_ok=True)
        require(not DEST.samefile(ROOT/"input") if (ROOT/"input").exists() else True, "Reconstruction must be separate")
        if (DEST/"R_session.txt").exists() and not (out/"R_session.txt").exists():
            audit["previous_session_note"]="No R session in this rebuild. R_session.txt is from an earlier run."
            (out/"audit.json").write_text(json.dumps(audit,indent=2),encoding="utf8")
        for f in out.iterdir():
            f.replace(DEST/f.name)
        print(f"PASS: {len(actual)} reconstructed inputs match the archived SHA-256 values.",flush=True)
    if args.run:
        env = dict(os.environ, ANAMMOX_REBUILT="1")
        subprocess.run([sys.executable,str(ROOT/"run.py")],env=env,check=True)


if __name__ == "__main__":
    main()
