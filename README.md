# ANAMMOX correlation analysis · v0.6.3

## Required citation for the ten Zhang sequencing files

Use of the ten PacBio HiFi FASTQ files in `data/fastq/` requires citation of Zhang (2026). One thesis citation covers all ten samples. The MIT license applies to the original code only.

Zhang, Z. (2026). *Enrichment and evaluation of anaerobic ammonium oxidation (ANAMMOX) bacteria contribution to nitrogen removal efficiency* [Master’s thesis, National Taiwan University]. https://doi.org/10.6342/NTU202600468

[GitHub citation metadata](CITATION.cff) · [BibTeX](CITATION.bib)

## Rebuild Figures 1–4

Use Python 3.8–3.11 and R with Bioconductor **dada2**. On Windows, run the commands below in the extracted project directory. The launcher checks installed Python dependencies first. The first computation can take several hours.

1. Run `run_windows.bat --list-inputs` to list the eight external originals.
2. Run `run_windows.bat --download --check-inputs` to fetch available originals and verify all files. If a host requires manual access, save the files listed below in `raw/` with the exact filenames.
3. Double-click `run_windows.bat` or run `run_windows.bat --resume`. The default route infers ASVs from the ten bundled FASTQs and assigns taxonomy with GTDB r220. No previous results or Zhang CSV export is required.
4. Run `run_windows.bat --verify` to check the output. Figures are saved in `figures/` as PNG and PDF. Tables are saved in `results/`.

### Count and taxonomy checks

The reference analysis recovered 435,800 reads across 5,898 non-chimeric ASVs from the ten FASTQ files. All 58,980 counts matched the original table after alignment by sequence. Identical counts do not guarantee identical genus calls. The report uses the original Zhang taxonomy. For a fresh assignment, use the default route above. For comparison with the report, if you separately hold the original classification file, run `run_windows.bat --resume --taxonomy-from data/zhang2026_asv_gtdb_taxonomy.csv`. This optional file is excluded from the archive. The script verifies its checksum before applying the labels.

### External sources

- [Wang dataset](https://doi.org/10.6084/m9.figshare.28570991.v1) and [paper supplement](https://doi.org/10.1016/j.cej.2025.171958) — `amx_dataset.tar.gz` and `1-s2.0-S1385894725128076-mmc2.xlsx`.
- [Keren project](https://figshare.com/projects/Anammox_Bioreactor/59324) — `16sp1.fasta`, `anammox_itags.tar.gz`, `iTag_catalogue_anammox_bioreactor.xlsx` and `LAC_anammox.RData`.
- [MiDAS 4](https://doi.org/10.6084/m9.figshare.16566408.v1) — `Dueholm2021a_data.zip`.
- [GTDB r220 training reference](https://zenodo.org/records/13984843) — `GTDB_bac120_arc53_ssu_r220_fullTaxo.fa.gz`.

Cite external sources separately when using their data. Their respective terms apply.

## Release checks

Run `python release.py` inside a Git repository to audit tracked paths and history. Run `python release.py --zip` to build a package containing only the reviewed source, citation and license files, Git rules, and the ten verified reads. Keep all other datasets, derived tables, figures, reports and caches local.
