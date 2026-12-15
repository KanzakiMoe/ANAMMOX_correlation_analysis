# SPDX-License-Identifier: MIT
"""Convert the source formats into the exact 0.6.2 analysis tables."""
import csv
import gzip
import hashlib
import io
import re
import tarfile
from collections import defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
import pandas as pd

SRC = Path(__file__).resolve().parent
GTDB = "GTDB_bac120_arc53_ssu_r220_fullTaxo.fa.gz"
BOOK = "1-s2.0-S1385894725128076-mmc2.xlsx"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def sheet_rows(archive, name):
    """Read named sheets, preserving the positions of omitted XLSX cells."""
    shared = ["".join(t.text or "" for t in item.iter(NS+"t"))
              for item in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
    links = {x.get("Id"): x.get("Target") for x in
             ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))}
    sheets = ET.fromstring(archive.read("xl/workbook.xml"))
    node = next(s for s in sheets.iter(NS+"sheet") if s.get("name") == name)
    key = node.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
    block = ET.fromstring(archive.read("xl/"+links[key]))
    for row in block.iter(NS+"row"):
        cols = []
        for cell in row.findall(NS+"c"):
            val = cell.findtext(NS+"v")
            if val is None:
                continue
            idx = 0
            for ch in re.match("[A-Z]+", cell.get("r")).group():
                idx = idx*26 + ord(ch)-64
            cols.extend([""]*(idx-len(cols)-1))
            cols.append(shared[int(val)] if cell.get("t") == "s" else val)
        if cols:
            yield cols


def inventory(raw, out):
    prior = set((SRC/"SRP108925_runs.txt").read_text().splitlines())
    with ZipFile(raw/BOOK) as book:
        s1 = list(sheet_rows(book, "Table S1"))[2:]
        s2 = list(sheet_rows(book, "Table S2"))[2:]
    rows = [[r[0], "", *r[1:5], int(r[5]), "", "S1", ""]
            for r in s1 if r[0].startswith("CQAMX-")]
    require(len(rows) == 94 and len(s2) == 525, "Unexpected Wang sheet sizes")
    for run, system, scale, form, count, doi in s2:
        rows.append([run, run, system, scale, form, "", int(count), doi, "S2", int(run in prior)])
    path = out/"samples_619.csv"
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow("sample_id run_accession system scale_or_salinity sample_type reactor_type clean_reads source_reference supplement_table in_SRP108925".split())
        w.writerows(rows)
    m = pd.read_csv(path, index_col="sample_id")
    require(m.index.is_unique and len(m) == 619, "Invalid sample inventory")
    return m


def wang(raw, out):
    meta = inventory(raw, out)
    # Stream only the two non-rarefied TSV inputs. Never unpack arbitrary TAR members.
    with tarfile.open(raw/"amx_dataset.tar.gz", "r:gz") as tar:
        def stream(name):
            item = tar.getmember("amx_dataset/" + name)
            require(item.isfile(), "Expected regular file " + name)
            return io.TextIOWrapper(tar.extractfile(item), encoding="utf-8-sig")

        with stream("asv_taxonomy.tsv") as f:
            tax = {r["ASV ID"]: (r["Genus"][3:] or "Unclassified", r["Order"] == "o__Brocadiales")
                   for r in csv.DictReader(f, delimiter="\t")}
        with stream("asv_table.tsv") as f:
            reader = csv.reader(f, delimiter="\t")
            ids = next(reader)[1:]
            require(len(ids) == len(meta) and set(ids) == set(meta.index), "Unmatched sample IDs")
            bins = defaultdict(lambda: np.zeros(len(ids), dtype=np.int64))
            target = np.zeros(len(ids), dtype=np.int64)
            for key, *cells in reader:
                label, is_target = tax.pop(key)
                vals = np.array(cells, dtype=np.int64)
                require(len(vals) == len(ids) and vals.min() >= 0, "Malformed ASV " + key)
                bins[label] += vals
                if is_target:
                    target += vals
            require(not tax, "Some ASVs were not counted")
    w = pd.DataFrame(dict(sorted(bins.items())), index=ids)
    meta = meta.loc[ids].copy()
    meta["study_id"] = meta.source_reference.where(meta.supplement_table != "S1", "10.1016/j.cej.2025.171958")
    meta["reactor_id"] = np.nan
    meta["total_asv_reads"] = w.sum(axis=1)
    meta["brocadiales_reads"] = target
    meta["anammox_percent"] = 100 * target / meta.total_asv_reads
    # The project stored the intermediate metadata through one pandas CSV round trip.
    meta = pd.read_csv(io.StringIO(meta.to_csv()), index_col="sample_id")
    meta = meta[(meta.system == "Artificial") & meta.study_id.notna()].copy()
    meta["cohort_subgroup"] = "Wang2025 engineered"
    require(meta.shape[0] == 337 and meta.study_id.nunique() == 45, "Unexpected Wang grouping")
    return w.loc[meta.index], meta


def seq_key(sequence):
    return hashlib.sha256(sequence.upper().encode("ascii")).hexdigest()


def zhang(out, counts, archive):
    """Join exact ASV hashes to the archived taxonomy, never to row positions."""
    design = pd.read_csv(SRC/"zhang_design.csv", index_col="sample_id")
    ids = list(design.index)
    lineages = pd.read_csv(SRC/"zhang_lineages.tsv", sep="\t", keep_default_na=False, index_col="sha256")
    if counts:
        raw = pd.read_csv(counts, keep_default_na=False)
        raw.index = raw.Sequence.map(seq_key)
        require(raw.index.is_unique and set(raw.index) == set(lineages.index),
                f"ASV set changed. Found {len(raw)} ASVs, {len(lineages.index.difference(raw.index))} missing, "
                f"{len(raw.index.difference(lineages.index))} new. Check the R version, inputs and sample order.")
        raw = raw.loc[lineages.index]
        if "Genus" in raw:
            require(raw[lineages.columns].equals(lineages), "Archived ASV lineage mismatch")
        a = pd.concat([lineages, raw[ids]], axis=1).reset_index(drop=True)
    else:
        a = pd.read_csv(archive/"zhang_asv.csv", keep_default_na=False)
        require(a[list(lineages.columns)].equals(lineages.reset_index(drop=True)), "Zhang lineage mismatch")
    require(len(a)==5898 and (a[ids].values >= 0).all(), "Unexpected ASV counts")
    a.to_csv(out/"zhang_asv.csv", index=False, lineterminator="\r\n")
    genus = a.Genus.replace({"NA":"Unclassified", "":"Unclassified"})
    g = a.groupby(genus)[ids].sum().T
    # Preserve the R export's column collation regardless of system locale.
    order = (SRC/"zhang_genus_order.txt").read_text().splitlines()
    require(set(order)==set(g.columns), "Zhang genus set differs from the release")
    design["total_asv_reads"] = a[ids].sum()
    design["brocadiales_reads"] = a.loc[a.Order=="Brocadiales", ids].sum()
    design["anammox_percent"] = 100.0 * design.brocadiales_reads / design.total_asv_reads
    return g[order], design


def merge(raw, out, counts, archive):
    w, m = wang(raw, out)
    g, z = zhang(out, counts, archive)
    x = pd.concat([w, g], sort=False).fillna(0)
    x.index.name = "sample_id"
    meta = pd.concat([m,z], sort=False)
    meta[["total_asv_reads","brocadiales_reads"]] = meta[["total_asv_reads","brocadiales_reads"]].astype(float)
    require(meta.index.is_unique and x.index.equals(meta.index) and x.shape == (347,3574), "Merge failed")
    for df, name in [(x,"merged_genus_counts"),(meta,"merged_metadata")]:
        df.to_csv(out/(name+"_46studies_gtdb.csv"), encoding="utf-8-sig", lineterminator="\n")


def keren(raw, out):
    """Retain the deposited FASTA sequences and join historical GTDB assignments."""
    seqs = {}
    for line in (raw/"16sp1.fasta").read_text(encoding="utf-8-sig").splitlines():
        if line.startswith(">"):
            key = line[1:].strip()
            require(key not in seqs, "Duplicate OTU ID")
            seqs[key] = ""
        elif line.strip():
            seqs[key] += line.strip().upper()
    with (SRC/"keren_lineages.tsv").open(encoding="utf8") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    require(len(seqs)==137 and set(seqs)=={r[1] for r in rows[1:]}, "OTU names changed")
    with (out/"keren2020_otu_gtdb_taxonomy.csv").open("w", encoding="utf8", newline="") as f:
        def emit(cells):
            f.write(",".join("NA" if t=="NA" else '"'+t.replace('"','""')+'"' for t in cells)+"\r\n")
        emit(["otu_id","sequence"]+rows[0][2:])
        for sha,key,*tax in rows[1:]:
            require(seq_key(seqs[key])==sha, "OTU sequence changed: "+key)
            emit([key,seqs[key],*tax])


def headers(raw, out):
    exact = set("2-02-FULL-39-32 BRH-c54 REDH01 Ruminococcus_E SCGC-AG-212-J23 SLQV01 UBA5793 WSZJ01 Xenobium".split())
    related = set("Hyphomicrobium Aquamicrobium Haliangium VAYN01 Agriterribacter Paracoccus".split())
    other = set("Sinorhizobium Fluviicola Thermomonas Thermomonas_615664".split())
    a,b,c,d = [],[],[],[]
    with gzip.open(raw/GTDB,"rt",encoding="utf8") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            line = line.strip()
            genus = line.split(";")[5]
            if genus in exact: a.append(line)
            if genus=="CAADGA01": b.append(line)
            if genus.split("_")[0] in related: c.append(line)
            if genus in other: d.append(line)
    (out/"r220_exact_headers.txt").write_bytes(("\r\n".join(a+b)+"\r\n").encode())
    (out/"r220_more.txt").write_bytes("\r\n".join(c+d).encode())

