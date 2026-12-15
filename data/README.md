# ANAMMOX_correlation_analysis • Zhang (2026)

The author has approved public inclusion of these ten PacBio HiFi sequencing files and three original CSV exports. Please cite the thesis below for this project and the Zhang data.

Zhang, Z. (2026). *Enrichment and evaluation of anaerobic ammonium oxidation (ANAMMOX) bacteria contribution to nitrogen removal efficiency* [Master’s thesis, National Taiwan University]. [https://doi.org/10.6342/NTU202600468](https://doi.org/10.6342/NTU202600468)

[BibTeX](../CITATION.bib) · [File checksums](manifest.json) · [Reconstruction](../DOWNLOADS.md) · [Data sources](../DATA_SOURCES.md)

## Original reads

Each file is gzip-compressed without changing the underlying FASTQ bytes. Open an individual file and select **Download raw file**, or clone the repository. All files are ordinary Git files.

| Sample | FASTQ.GZ | MiB |
|---|---|---:|
| `Zhang2026_A0923` | [A0923_GBT25017.bc1015--bc1060.hifi_reads.fastq.gz](fastq/A0923_GBT25017.bc1015--bc1060.hifi_reads.fastq.gz) | 12.21 |
| `Zhang2026_A1022` | [A1022_GBT25017.bc1020--bc1060.hifi_reads.fastq.gz](fastq/A1022_GBT25017.bc1020--bc1060.hifi_reads.fastq.gz) | 13.96 |
| `Zhang2026_B1022` | [B1022_GBT25017.bc1022--bc1060.hifi_reads.fastq.gz](fastq/B1022_GBT25017.bc1022--bc1060.hifi_reads.fastq.gz) | 14.61 |
| `Zhang2026_BLFloatedSludge` | [BLFloatedSludge_GBT25017.bc1024--bc1060.hifi_reads.fastq.gz](fastq/BLFloatedSludge_GBT25017.bc1024--bc1060.hifi_reads.fastq.gz) | 17.19 |
| `Zhang2026_Haru-A` | [Haru-A_GBT25003.bc1015--bc1101.hifi_reads.fastq.gz](fastq/Haru-A_GBT25003.bc1015--bc1101.hifi_reads.fastq.gz) | 28.72 |
| `Zhang2026_Haru-B` | [Haru-B_GBT25003.bc1020--bc1101.hifi_reads.fastq.gz](fastq/Haru-B_GBT25003.bc1020--bc1101.hifi_reads.fastq.gz) | 31.10 |
| `Zhang2026_Haru-LS` | [Haru-LS_GBT25003.bc1008--bc1101.hifi_reads.fastq.gz](fastq/Haru-LS_GBT25003.bc1008--bc1101.hifi_reads.fastq.gz) | 23.12 |
| `Zhang2026_Haru-L` | [Haru-L_GBT25003.bc1012--bc1101.hifi_reads.fastq.gz](fastq/Haru-L_GBT25003.bc1012--bc1101.hifi_reads.fastq.gz) | 27.40 |
| `Zhang2026_TWTAerobic` | [TWTAerobic_GBT25017.bc1007--bc1062.hifi_reads.fastq.gz](fastq/TWTAerobic_GBT25017.bc1007--bc1062.hifi_reads.fastq.gz) | 25.05 |
| `Zhang2026_TWTAnaerobic` | [TWTAnaerobic_GBT25017.bc1005--bc1062.hifi_reads.fastq.gz](fastq/TWTAnaerobic_GBT25017.bc1005--bc1062.hifi_reads.fastq.gz) | 17.61 |

## Original exports

| File | Contents |
|---|---|
| [zhang2026_asv_gtdb_taxonomy.csv](zhang2026_asv_gtdb_taxonomy.csv) | 5,898 ASV sequences, GTDB classifications and ten sample count columns. Default input for reconstruction. |
| [zhang2026_gtdb_genus_table.csv](zhang2026_gtdb_genus_table.csv) | 1,369 genus labels and counts per sample. |
| [zhang2026_gtdb_metadata.csv](zhang2026_gtdb_metadata.csv) | Original sample annotations and legacy summary counts. |

The original metadata counted reads matching the order Brocadiales **or** a list of target genus prefixes. Version 0.6.1 uses only `Order == "Brocadiales"`. The exported CSV is unchanged. The four affected samples are shown below.

| Sample | Original metadata | Analysis |
|---|---:|---:|
| BLFloatedSludge | 349 | 322 |
| Haru-L | 119 | 4 |
| Haru-LS | 259 | 4 |
| TWTAerobic | 16 | 0 |

## 核验与使用

在项目根目录执行 `python preprocess.py --check-zhang` 可离线核验 13 份文件。执行 `python preprocess.py --raw raw --run` 时，程序读取随附的 ASV 表与五份上游文件。增加 `--zhang-fastq` 即从本目录的十份压缩读段开始计算。历史元数据保留了较宽的判定条件，主分析按目重新计算上表中的读数。引用本项目或本目录的测序数据时，请直接引用本页的 Zhang（2026）硕士论文。
