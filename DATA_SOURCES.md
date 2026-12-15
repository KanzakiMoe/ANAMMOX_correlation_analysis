# ANAMMOX_correlation_analysis • Data provenance and reuse

[README](README.md) · [Software license](LICENSE) · [APA references](references.txt)

The MIT license covers original project code and software documentation. It does not grant rights to third-party data, underlying publications, the thesis or dependency code. The original providers retain their applicable rights. This snapshot records the sources and transformations used for the 0.6.1 analysis.

**Zhang (2026).** The author has approved public inclusion of the ten sequencing files and three original exports under [data/](data/README.md). For this project and these data, cite the thesis in [CITATION.bib](CITATION.bib). This permission does not change the terms for other sources.

**Third-party material.** Check each provider’s terms before redistributing Wang, MiDAS, Keren or GTDB material, including mixed analysis tables. An article DOI identifies a source and does not confer redistribution rights.

## Download and rebuild

See [the source-to-input map](DOWNLOADS.md) and [machine-readable inventory](source/originals.json) for specific download items, archive members, transformations and SHA-256 values. The auxiliary tables under source/ inherit applicable upstream terms, including the GTDB conditions discussed below. Review third-party terms for the applicable tables and classification fields.

## File-level inventory

All paths below are relative to `input/`. Counts exclude column headers. Files are analysis snapshots. The analysis starts after sequence processing.

| Files | Size or coverage | Source | Transformation |
|---|---|---|---|
| `samples_619.csv` | 619 records | W | Sample inventory harmonized from supplementary tables S1 and S2. Natural and engineered entries are retained for coverage checks. |
| `merged_metadata_46studies_gtdb.csv` | 347 rows | W, Z | Sample IDs, read totals, Brocadiales counts, source labels and reactor covariates. |
| `merged_genus_counts_46studies_gtdb.csv` | 347 rows, 3,574 count columns | W, Z, G | Harmonized genus matrix with sample IDs. The 20% prevalence filter runs after loading. |
| `zhang_asv.csv` | 5,898 ASVs | Z, G | Classified variants with ten sample counts. Used to check genus sums, total reads and Brocadiales counts. |
| `midas_all.csv` | 1,278 V4 libraries | M | Read totals and plant metadata joined by sequencing ID and treatment plant ID. |
| `midas_counts.csv` | 1,278 rows, five exact genus matches | M, G | GTDB r89 SINTAX calls at confidence ≥0.50, aggregated to genus counts. |
| `midas4_v4_gtdb_genus_subset.csv` | 134 libraries, 1,046 genus columns | M, G | Relative abundances in a subset enriched for the target. |
| `midas4_v4_metadata_subset.csv` | 134 rows, 100 plants | M | Metadata for that subset, including geographic and operational descriptors. |
| `keren2020_otu_gtdb_taxonomy.csv` | 137 OTUs | K, G | Representative sequences and taxonomic assignments. This table supports presence checks only. |
| `r220_exact_headers.txt`, `r220_more.txt` | 59 and 224 header records | G | Extracted training-set headers for candidate and related labels, without training sequences. The selection includes sensitivity-only labels. |

The root files `candidate_names.txt`, `evidence.txt` and `references.txt` hold the frozen primary label list, curated bilingual assessments and bibliographic records. The labels in the study identifiers are carried forward from the source metadata. Five ambiguous accessions are grouped separately in a sensitivity analysis. The individual study identifiers have not all been verified as publication DOIs.

## Sources to cite

**W · Wang data.** Y.-C. Wang et al. (2026), [Anammox community characteristics and stable relationships centered on anammox bacteria](https://doi.org/10.1016/j.cej.2025.171958), including supplementary tables. [Figshare data record](https://doi.org/10.6084/m9.figshare.28570991), project file 52909076. The local upstream archive had MD5 `ff31dcab74906d3599d424b7a6b58919`. The dataset title in the bibliography is descriptive. The release-specific license and version metadata could not be independently confirmed.

**Z · Zhang data.** Zhang, Z. (2026). *Enrichment and evaluation of anaerobic ammonium oxidation (ANAMMOX) bacteria contribution to nitrogen removal efficiency* [Master’s thesis, National Taiwan University]. [https://doi.org/10.6342/NTU202600468](https://doi.org/10.6342/NTU202600468)

The original [sequencing deposit](data/README.md) includes the ten full-length HiFi files and three CSV exports. Rebuilds use the ASV table or the raw reads. The original metadata preserve a broader legacy target definition. The model recomputes counts by order.

**M · MiDAS 4.** Dueholm et al. (2022), [MiDAS 4](https://doi.org/10.1038/s41467-022-29438-7). [Figshare analysis data, version 1](https://doi.org/10.6084/m9.figshare.16566408.v1), [original analysis repository](https://github.com/msdueholm/MiDAS4). The tables use the release's V4 data and GTDB SSU r89 classifications. The [Dueholm2021a_data.zip deposit](https://figshare.com/articles/dataset/Dueholm2021a_data_zip/16566408) lists CC BY 4.0. This is the deposit-level license, not a blanket license for external inputs or GTDB-derived material. Confirm the exact upstream members and their applicable terms before redistributing local extracts.

**K · Keren data.** Keren et al. (2020), [Increased replication of dissimilatory nitrate-reducing bacteria leads to decreased anammox bioreactor performance](https://doi.org/10.1186/s40168-020-0786-3). Ray Keren's [Anammox Bioreactor project](https://figshare.com/projects/Anammox_Bioreactor/59324) holds the 16S data. The individual representative-sequence file license was not independently confirmed.

**G · Reference taxonomy.** Ali, A. (2024). *DADA2 formatted 16S rRNA gene sequences for both bacteria & archaea* (Version 4.5) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.13984843. The [upstream GTDB database](https://gtdb.ecogenomic.org/licenses) is licensed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The analysis records the reformatted source file `GTDB_bac120_arc53_ssu_r220_fullTaxo.fa.gz` with MD5 `7b9bd354ee5410dcdc9181a59b036317`, matching the file listed by Ali. The two local extracts retain selected headers, not sequences. A separate statement on a reformatted deposit is not clearance to relicense underlying GTDB material. If sharing GTDB material, preserve attribution, link to the license, identify changes, and follow ShareAlike for adaptations. The redistribution status of the local extracts and combined files has not been fully verified. These terms do not change the MIT license for independent original code or assign a blanket license to every table mentioning a GTDB taxon. See also [Parks et al. (2022)](https://doi.org/10.1093/nar/gkab776) for GTDB.

For the statistical methods, cite [Benjamini and Hochberg (1995)](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x), [DerSimonian and Laird (1986)](https://doi.org/10.1016/0197-2456(86)90046-2), [Gloor et al. (2017)](https://doi.org/10.3389/fmicb.2017.02224) and [Poggio and Girosi (1990)](https://doi.org/10.1126/science.247.4945.978), as applicable. Individual biological hypotheses and their supporting literature appear in the generated evidence tables.
