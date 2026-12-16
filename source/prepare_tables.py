# SPDX-License-Identifier: MIT
"""Convert the source formats into the 0.6.3 analysis tables."""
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
    with ZipFile(raw/BOOK) as book:
        s1 = list(sheet_rows(book, "Table S1"))[2:]
        s2 = list(sheet_rows(book, "Table S2"))[2:]
    rows = [[r[0], "", *r[1:5], int(r[5]), "", "S1"]
            for r in s1 if r[0].startswith("CQAMX-")]
    require(len(rows) == 94 and len(s2) == 525, "Unexpected Wang sheet sizes")
    for run, system, scale, form, count, doi in s2:
        rows.append([run, run, system, scale, form, "", int(count), doi, "S2"])
    path = out/"samples_619.csv"
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow("sample_id run_accession system scale_or_salinity sample_type reactor_type clean_reads source_reference supplement_table".split())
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



def merge(raw,out,classified):
    """Derive counts and engineering contrasts from study design and sample IDs."""
    w,m=wang(raw,out)
    a=pd.read_csv(classified,keep_default_na=False)
    ids=[s for s in a if s.startswith("Zhang2026_")]
    require(len(ids)==10 and a.ASV_ID.is_unique and len(a)>0, "Bad Zhang table")
    require((a[ids].values>=0).all() and (a[ids].sum()>0).all(),"Bad sample counts")
    a=a[["ASV_ID","Phylum","Class","Order","Family","Genus"]+ids]
    a.to_csv(out/"zhang_asv.csv",index=False)
    g=a.groupby(a.Genus.replace({"NA":"Unclassified","":"Unclassified"}))[ids].sum().T
    z=pd.DataFrame(index=pd.Index(ids,name="sample_id"))
    # In this study A/B enrichment replicates and the dated A/B samples
    # are laboratory flocs. The remaining five are full-scale sludge.
    lab=z.index.str.match(r"^Zhang2026_(?:[AB][0-9]{4}|Haru-[AB])$")
    require(lab.sum()==5,"Check sample names for the Zhang study")
    z["system"]="Artificial"
    z["study_id"]="10.6342/NTU202600468"
    z["scale_or_salinity"]=np.where(lab,"Lab-scale","Pilot or full scale")
    z["sample_type"]="Flocculent sludge"
    z["reactor_type"]=np.where(lab,"Enrichment reactor","WWTP activated sludge")
    z["cohort_subgroup"]=np.where(lab,"Artificial enrichment","WWTP sludge")
    z["total_asv_reads"]=a[ids].sum()
    z["brocadiales_reads"]=a.loc[a.Order=="Brocadiales",ids].sum()
    z["anammox_percent"]=100*z.brocadiales_reads/z.total_asv_reads
    x=pd.concat([w,g],sort=False).fillna(0)
    x.index.name="sample_id"
    meta=pd.concat([m,z],sort=False)
    require(meta.index.is_unique and x.index.equals(meta.index) and len(x)==347,"Merge failed")
    for df,name in [(x,"merged_genus_counts"),(meta,"merged_metadata")]:
        df.to_csv(out/(name+"_46studies_gtdb.csv"),encoding="utf-8-sig")
