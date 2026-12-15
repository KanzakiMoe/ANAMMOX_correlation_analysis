# SPDX-License-Identifier: MIT
"""Recreate the outcome-enriched MiDAS subset from the archived release."""
import argparse
import re
from pathlib import Path
import numpy as np
import pandas as pd


def parse_sintax(sintax_path: Path, min_conf: float = 0.5):
    """Parse USEARCH/VSEARCH .sintax file -> dict[asv_id] = (order, genus, is_brocadiales)."""
    tax_map = {}
    rank_re = re.compile(r"([dpcofgs]):([^,(]+)\(([0-9.]+)\)")
    with open(sintax_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            asv = parts[0].strip()
            # Column 4 (index 3) is usually thresholded taxonomy; col 2 (index 1) has confidences
            raw = parts[1]
            ranks = {}
            for r_code, name, conf in rank_re.findall(raw):
                if float(conf) >= min_conf:
                    ranks[r_code] = name.strip().strip('"')
            order = ranks.get("o", "")
            genus = ranks.get("g", "")
            is_broc = ("brocadiales" in order.lower())
            tax_map[asv] = (order, genus, is_broc)
    return tax_map


def read_metadata(midas_dir: Path):
    meta_files = [
        midas_dir / "2020-07-03_Sequencing_metadata.txt",
        midas_dir / "DataS1_210413.txt",
    ]
    dfs = []
    for mf in meta_files:
        if mf.exists():
            df = pd.read_csv(mf, sep="\t", low_memory=False)
            print(f"Loaded {mf.name}: shape={df.shape}, cols={list(df.columns)[:10]}")
            dfs.append((mf.name, df))
    return dfs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", type=str, default="data/MiDAS4", help="Folder containing unzipped Dueholm2021a_data files")
    ap.add_argument("--out", type=str, default=str(Path(__file__).resolve().parents[1]/'reconstructed'), help="Output folder for tiny CSVs")
    ap.add_argument("--n_neg", type=int, default=90, help="Number of stratified low/zero-AnAOB WWTP samples to draw")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    midas_dir = Path(args.dir)
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Prefer V4ASV.tab + V4ASV_vs_GTDB_SSU_r89.sintax (fastest & matches Wang 2025 V4)
    asv_path = midas_dir / "V4ASV.tab"
    sintax_path = midas_dir / "V4ASV_vs_GTDB_SSU_r89.sintax"
    if not asv_path.exists():
        asv_path = midas_dir / "V4_ASVtab.txt"
    if not asv_path.exists() or not sintax_path.exists():
        raise FileNotFoundError(
            f"Could not find V4ASV.tab and V4ASV_vs_GTDB_SSU_r89.sintax in {midas_dir.resolve()}.\n"
            "Make sure Dueholm2021a_data.zip is fully extracted into --dir."
        )

    print(f"1. Parsing GTDB SINTAX taxonomy: {sintax_path.name} ...")
    tax_map = parse_sintax(sintax_path, min_conf=0.5)
    n_broc_asv = sum(1 for v in tax_map.values() if v[2])
    print(f"   Parsed {len(tax_map):,} ASVs ({n_broc_asv} Order == Brocadiales ASVs).")

    print(f"2. Streaming & aggregating {asv_path.name} into GTDB genera ...")
    with open(asv_path, "r", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\n").split("\t")
        samples = header[1:]
        n_samp = len(samples)
        total_reads = np.zeros(n_samp, dtype=np.float64)
        broc_reads = np.zeros(n_samp, dtype=np.float64)
        genus_counts = {}

        for line_idx, line in enumerate(f, 1):
            parts = line.rstrip("\n").split("\t")
            asv = parts[0].strip()
            vals = np.fromiter((float(x) for x in parts[1:]), dtype=np.float64, count=n_samp)
            total_reads += vals
            order, genus, is_broc = tax_map.get(asv, ("", "", False))
            if is_broc:
                broc_reads += vals
                key = genus if genus else "Brocadiales_unclassified"
            else:
                if not genus:
                    continue
                key = genus
            if key in genus_counts:
                genus_counts[key] += vals
            else:
                genus_counts[key] = vals.copy()
            if line_idx % 20000 == 0:
                print(f"   Processed {line_idx:,} ASVs ...")

    print(f"   Done! Aggregated {len(genus_counts):,} GTDB genera across {n_samp} samples.")

    # Compute Brocadiales relative abundance per sample
    valid_mask = total_reads >= 5000
    broc_rel = np.divide(broc_reads, np.maximum(total_reads, 1.0))

    summary_df = pd.DataFrame({
        "sample_id": samples,
        "total_reads": total_reads.astype(int),
        "brocadiales_reads": broc_reads.astype(int),
        "brocadiales_rel": broc_rel,
    })

    # Merge with metadata files
    meta_list = read_metadata(midas_dir)
    merged_meta = summary_df.copy()
    for fname, mdf in meta_list:
        # Find best join column matching sample_id
        best_col, best_hits = None, 0
        samp_set = set(summary_df["sample_id"])
        for col in mdf.columns:
            hits = mdf[col].astype(str).isin(samp_set).sum()
            if hits > best_hits:
                best_col, best_hits = col, hits
        if best_hits > 10:
            print(f"   Joining {fname} on column '{best_col}' ({best_hits} matches)")
            mdf_dedup = mdf.drop_duplicates(subset=[best_col]).copy()
            mdf_dedup[best_col] = mdf_dedup[best_col].astype(str)
            merged_meta = merged_meta.merge(mdf_dedup, left_on="sample_id", right_on=best_col, how="left", suffixes=("", "_dup"))
        else:
            # Try joining on PlantID if present in merged_meta
            for col in mdf.columns:
                if col in merged_meta.columns and col != "sample_id":
                    hits = mdf[col].astype(str).isin(set(merged_meta[col].dropna().astype(str))).sum()
                    if hits > 10:
                        print(f"   Joining {fname} via shared key '{col}' ({hits} matches)")
                        mdf_dedup = mdf.drop_duplicates(subset=[col]).copy()
                        merged_meta = merged_meta.merge(mdf_dedup, on=col, how="left", suffixes=("", "_dup"))
                        break

    merged_meta = merged_meta[merged_meta["total_reads"] >= 5000].copy()
    print(f"\nValid samples (>=5,000 reads): {len(merged_meta)}")
    print(f"  Samples with Brocadiales > 0%: {(merged_meta['brocadiales_rel'] > 0).sum()}")
    print(f"  Samples with Brocadiales >= 0.1%: {(merged_meta['brocadiales_rel'] >= 0.001).sum()}")
    print(f"  Samples with Brocadiales >= 0.5%: {(merged_meta['brocadiales_rel'] >= 0.005).sum()}")

    # Keep ALL samples with Brocadiales >= 0.05% (up to 60) + stratified random sample of n_neg low/zero WWTPs
    pos_df = merged_meta[merged_meta["brocadiales_rel"] >= 0.0005].sort_values("brocadiales_rel", ascending=False).head(60)
    neg_pool = merged_meta[~merged_meta["sample_id"].isin(pos_df["sample_id"])]

    rng = np.random.default_rng(args.seed)
    # Stratify by Country or Process_type if available
    strat_col = next((c for c in ["Process_type", "Country", "Continent"] if c in neg_pool.columns), None)
    if strat_col and neg_pool[strat_col].notna().sum() > 20:
        groups = [g for _, g in neg_pool.groupby(strat_col)]
        per_g = max(1, args.n_neg // max(1, len(groups)))
        picked = []
        for g in groups:
            k = min(len(g), per_g)
            picked.append(g.sample(n=k, random_state=args.seed))
        neg_df = pd.concat(picked, ignore_index=True)
        if len(neg_df) < args.n_neg:
            rem = neg_pool[~neg_pool["sample_id"].isin(neg_df["sample_id"])]
            extra = rem.sample(n=min(len(rem), args.n_neg - len(neg_df)), random_state=args.seed)
            neg_df = pd.concat([neg_df, extra], ignore_index=True)
        neg_df = neg_df.head(args.n_neg)
    else:
        neg_df = neg_pool.sample(n=min(len(neg_pool), args.n_neg), random_state=args.seed)

    sub_meta = pd.concat([pos_df, neg_df], ignore_index=True).drop_duplicates(subset=["sample_id"])
    keep_samples = sub_meta["sample_id"].tolist()
    samp_idx = {s: i for i, s in enumerate(samples)}
    idxs = [samp_idx[s] for s in keep_samples]

    # Build genus relative abundance table for the selected subset (keep genera present in >=2 subset samples)
    sub_totals = total_reads[idxs]
    g_dict = {}
    for g, arr in genus_counts.items():
        sub_arr = arr[idxs]
        if (sub_arr > 0).sum() >= 2 or "brocad" in g.lower():
            g_dict[g] = sub_arr / sub_totals

    genus_df = pd.DataFrame(g_dict, index=keep_samples)
    genus_df.index.name = "sample_id"

    meta_out = out_dir / "midas4_v4_metadata_subset.csv"
    genus_out = out_dir / "midas4_v4_gtdb_genus_subset.csv"
    sub_meta.to_csv(meta_out, index=False)
    genus_df.to_csv(genus_out)

    print(f"\nSaved subset ({len(keep_samples)} samples, {genus_df.shape[1]} GTDB genera):")
    print(f"  - {meta_out} ({meta_out.stat().st_size/1024:.1f} KB)")
    print(f"  - {genus_out} ({genus_out.stat().st_size/1024:.1f} KB)")


if __name__ == "__main__":
    main()
