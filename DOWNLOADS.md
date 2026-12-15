# ANAMMOX_correlation_analysis • Original files and reconstruction • 0.6.1

[中文复算说明](#中文复算说明) · [Software setup](README.md) · [Attribution and permissions](DATA_SOURCES.md) · [File manifest with SHA-256](source/originals.json) · [Individual run links](source/run_links.csv)

## Project pages and download items

Save the first five files under `raw/` using the filenames below. Keep archives compressed and preserve the original workbook. The manifest records exact byte counts, SHA-256, project URLs and download URLs. These checks use the locally retained downloads. Online hosts can change or require browser access.

| Source and project | Download item | Input format and conversion |
|---|---|---|
| Wang et al. • [Figshare](https://doi.org/10.6084/m9.figshare.28570991.v1) · [article](https://doi.org/10.1016/j.cej.2025.171958) | [amx_dataset.tar.gz](https://figshare.com/ndownloader/files/52909076) | Read `amx_dataset/asv_table.tsv` (original counts) and `amx_dataset/asv_taxonomy.tsv` by ASV ID. Aggregate 30,214 ASVs by genus and count `o__Brocadiales` by order. Skip rarefied tables. |
| Wang et al. • [article and supplementary materials](https://www.sciencedirect.com/science/article/pii/S1385894725128076) | [1-s2.0-S1385894725128076-mmc2.xlsx](https://ars.els-cdn.com/content/image/1-s2.0-S1385894725128076-mmc2.xlsx) | Parse Table S1 (94 samples) and Table S2 (525 runs) to `samples_619.csv`. Match all 619 sample IDs to the count matrix. |
| MiDAS 4 • [Figshare](https://figshare.com/articles/dataset/Dueholm2021a_data_zip/16566408) · [original code](https://github.com/msdueholm/MiDAS4) | [Dueholm2021a_data.zip](https://figshare.com/ndownloader/files/30640203) | Read `V4ASV.tab`, `V4ASV_vs_GTDB_SSU_r89.sintax`, `2020-07-03_Sequencing_metadata.txt` and `DataS1_210413.txt`. Recreate `midas_all.csv`, `midas_counts.csv`, `midas4_v4_gtdb_genus_subset.csv` and `midas4_v4_metadata_subset.csv`. Retain r89 calls. |
| Keren et al. • [Figshare project](https://figshare.com/projects/Anammox_Bioreactor/59324) · [article](https://doi.org/10.1186/s40168-020-0786-3) | [16sp1.fasta](https://figshare.com/ndownloader/files/14194076) | Validate 137 OTU identifiers and sequences. Join archived lineages to write `keren2020_otu_gtdb_taxonomy.csv`. |
| Ali • [Zenodo record](https://zenodo.org/records/13984843) · [GTDB terms](https://gtdb.ecogenomic.org/licenses) | [GTDB_bac120_arc53_ssu_r220_fullTaxo.fa.gz](https://zenodo.org/records/13984843/files/GTDB_bac120_arc53_ssu_r220_fullTaxo.fa.gz?download=1) | Stream the compressed r220 FASTA and extract the reference headers to `r220_exact_headers.txt` and `r220_more.txt`. |
| [Zhang (2026)](https://doi.org/10.6342/NTU202600468) | [Ten FASTQ.GZ files](data/fastq/) · [ASVs](data/zhang2026_asv_gtdb_taxonomy.csv) · [Genus table](data/zhang2026_gtdb_genus_table.csv) · [Metadata](data/zhang2026_gtdb_metadata.csv) | Use the classified ASV export by default or infer counts from the included reads. Align by sequence SHA-256 and sample ID. Recompute the order-level Brocadiales total for each sample. |

Zhang data are [included in this repository](data/README.md). The `repository_path` field in [originals.json](source/originals.json) identifies local files, so the downloader skips them. [data/manifest.json](data/manifest.json) contains checksums for each compressed file, the original FASTQ bytes and the three CSV exports. [Sample design](source/zhang_design.csv) and [column order](source/zhang_genus_order.txt) preserve study annotations and ordering.

### Sequence records for provenance

- The 94 new samples are catalogued via [PRJCA034550](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA034550). The supplementary S1 table provides sample names. We do not infer per-run identities from their positions.
- [Run links CSV](source/run_links.csv) gives all 525 S2 accessions, source articles where listed, ENA records and file-report queries. Open `fastq_report` for file paths and MD5 values when available. Convert an ENA FTP host/path to HTTPS by prefixing `https://`. The index is accession-based. Individual run downloads have not been tested.
- The same index includes the 21 [SRP108925](https://www.ebi.ac.uk/ena/browser/view/SRP108925) runs and paired read URLs from the earlier project inventory. [ENA download report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP108925&result=read_run&fields=run_accession,fastq_ftp,fastq_md5&format=tsv). Only the [accessions](source/SRP108925_runs.txt) enter the overlap flag. They add no samples to the analysis.

Wang reconstruction begins at the published ASV tables. Reprocessing individual Wang sequencing runs is outside this workflow. Among 586 engineered records, 337 have a source group after assigning S1 to the Wang paper. The 249 without one remain in the inventory. Adding ten Zhang profiles gives 347 samples in 46 groups and 3,574 genus columns in `merged_genus_counts_46studies_gtdb.csv`, with matching `merged_metadata_46studies_gtdb.csv`.

### Reproducibility boundary

For Keren and Zhang, [Keren lineages](source/keren_lineages.tsv) and [Zhang lineages](source/zhang_lineages.tsv) preserve historical GTDB calls keyed by exact sequence hashes. This reproduces the archived classifications without retraining the classifier. A new ASV set or changed source must be examined separately. The program refuses to substitute the archived table when an explicitly requested reconstruction fails.

## Run from the repository root

Activate the Python environment described in [README.md](README.md). Choose one route.

| Starting point | Command |
|---|---|
| Processed tables already included | `python run.py` |
| Fetch the five missing public files and use the bundled Zhang export | `python preprocess.py --raw raw --download --run` |
| Check five originals already in `raw/` | `python preprocess.py --raw raw --check-only` |
| Rebuild from those five files and the bundled Zhang export | `python preprocess.py --raw raw --run` |
| Verify all bundled Zhang files with no other data or network | `python preprocess.py --check-zhang` |
| Use a separate original Zhang ASV export | `python preprocess.py --raw raw --zhang-export PATH_TO_CSV --run` |
| Recompute from the ten bundled FASTQs and the five external files | `python preprocess.py --raw raw --zhang-fastq --run` |

If a site returns a login page, use the corresponding project page above and save the original download under its listed filename. The downloader verifies size and SHA-256 before accepting a file. A mismatched existing file stops the job. Move it aside before requesting a fresh copy.

The optional `--zhang-fastq` flag accepts a path to another folder with the original `.fastq` or `.fastq.gz` files. Without a path it uses `data/fastq/`. It verifies the decompressed bytes before staging reads for R. The FASTQ route additionally uses Rscript and Bioconductor [dada2](https://bioconductor.org/packages/dada2/). The local reference environment used R 4.6.2 with dada2 1.42.0. Use `--rscript "path/to/Rscript.exe"` if Rscript is outside PATH. On Windows choose an ASCII-only scratch location with several GB free using `--r-temp C:\amx_tmp` when needed. The default is six threads. Allow several hours for a full FASTQ analysis. To retain intermediate counts, run `Rscript source/zhang_reads.R --fastq_dir data/fastq --out_dir work` in an ASCII-only path, then `python preprocess.py --raw raw --zhang-counts work/zhang_counts_by_sequence.csv --run`. Counts supplied this way are checked against the archived ASVs and final fingerprints.

Omit `--run` to stop after reconstruction. The program checks all eleven reconstructed files against [inputs.json](inputs.json) before copying them to `reconstructed/`. It records the selected route in `reconstructed/audit.json`. The analysis invoked by `--run` reads that directory and rewrites `results/` and `figures/`. A separate `python run.py` reads the bundled `input/` directory. Three additional evidence and reference files bring the analysis preflight to 14 checks.

## 中文复算说明

[Zhang（2026）测序文件](data/README.md)已随项目提供。`python preprocess.py --check-zhang` 可离线验证十份压缩读段、解压后的原始字节和三份 CSV。引用项目或该数据时，请直接引用 [Zhang（2026）](https://doi.org/10.6342/NTU202600468)。

直接分析已归档的模型输入时，执行 `python run.py`。如果需要从上游文件重建输入，按上表将五份外部文件放入 `raw/`，保留文件名和压缩格式。也可以使用下列命令自动下载缺少的外部文件，并从随附的 Zhang ASV 分类表重建数据。

```sh
python preprocess.py --raw raw --download --run
```

如需从十份 FASTQ 重新计算 ASV 计数，请另装 R 和 dada2，执行 `python preprocess.py --raw raw --zhang-fastq --run`。使用其他目录中的原始 FASTQ 时，在 `--zhang-fastq` 后指定该目录。Keren 和 Zhang 的 GTDB 分类沿用存档注释，按序列哈希匹配。Wang 从作者发布的 ASV 表起算，另附 525 个 S2 测序编号及 21 个查重编号的[检索与下载清单](source/run_links.csv)。

`reconstructed/audit.json` 记录输入来源及 11 份文件的 SHA-256，原始 `input/` 保持不变。分析表与图片分别写入 `results/` 和 `figures/`。
