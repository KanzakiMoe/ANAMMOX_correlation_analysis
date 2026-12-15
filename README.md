# ANAMMOX_correlation_analysis

**Positive and negative microbial associations in engineered reactors**  
Version 0.6.1 · 15 December 2026

[Data sources and permissions](DATA_SOURCES.md) · [Cite Zhang (2026)](#citation-and-reuse) · [Zhang sequencing files](data/README.md) · [License](LICENSE)

This Python project reproduces the 0.6.1 association analysis from processed 16S tables. It asks which genera vary together with the Brocadiales read fraction within a source group. The data have no common cultivation timeline or absolute biomass measurements. A negative slope alone cannot establish inhibition or substrate competition.

## Zhang (2026) sequencing data

[Download individual files](data/README.md) or clone this repository to obtain ten losslessly compressed PacBio HiFi FASTQs and three original CSV exports. For reuse of this project or these data, [cite Zhang (2026)](#citation-and-reuse). Check the complete deposit offline with `python preprocess.py --check-zhang`.

## Run

[Original downloads and reconstruction](DOWNLOADS.md)

Use 64-bit CPython 3.11 with the pinned packages in [requirements.txt](requirements.txt). The release was also tested on Windows with CPython 3.8.6. The pinned numerical packages target Python 3.8–3.11. First-time installation needs access to a package index. The analysis itself runs offline.

On Windows, extract the entire directory and double-click `run_windows.bat` or use PowerShell.

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe run.py
```

On Linux or macOS, use a terminal in the repository root.

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python run.py
```

The program resolves data paths relative to the scripts. No local path changes or interactive display are required. A rerun replaces generated files of the same name. The archive contains the analysis inputs, code and Zhang (2026) sequencing files. Tables and figures are generated locally and ignored by Git.

### Commands with the environment active

| Command | Purpose |
|---|---|
| `python run.py --version` | Print the software release. |
| `python run.py --check-inputs` | Check all 14 frozen input fingerprints before modeling. |
| `python run.py` | Fit both groupings, run sensitivity analyses, compare external data, create evidence tables and charts, and check results. |
| `python run.py --plots-only` | Recreate four figures from an existing complete run, then verify. |
| `python run.py --verify` | Check a completed run, including sample joins, ASV sums and the expected 0.6.1 candidate set. |

If SHA-256 verification fails, restore the original file from the archive. Avoid re-saving CSV files in spreadsheets. The repository attributes preserve line endings for files checked at byte level. The checks target this release. A new cohort requires an updated data manifest, model design, evidence mapping and expected results.

## What the analysis does

1. Align 347 samples from 46 source groups. Of the 619 Wang records, 337 engineered profiles occur in the supplied analysis matrix. Ten additional profiles come from Zhang. The unrepresented rows are never treated as zero counts.
2. Replace zero counts with half a read. Use log Brocadiales-to-other read odds as the response. Exclude target genera and unclassified counts, retain genera detected in at least 20% of samples, and center their CLR values within source.
3. Fit one random-intercept model per genus by REML, adjusting for scale and sludge form. Apply Benjamini–Hochberg correction to 494 two-sided tests. Require pooled q < .05, matching majority direction and concordant nominal p < .05 in both the random-effects synthesis and a refit omitting the largest source. A second BH correction over the synthesis tests marks a stricter subset.
4. Refit after each source omission, compare log references, adjust the response denominator and examine restricted sample sets. A 42-group sensitivity analysis combines five ambiguous accessions. The Gaussian kernel fits conditional residuals to describe curvature and does not select candidates.
5. Compare exact labels separately across MiDAS plants. Pool eligible read counts within plant before computing fractions. The Keren classification table provides taxonomic matches only. The evidence catalogue joins curated notes to model results without running a literature search.

## Expected outputs

A complete run produces **17 CSV tables and four figures in both PNG and PDF**. Coefficients can differ slightly with numerical libraries. Fonts and PDF metadata can vary across systems.

| Location | Contents |
|---|---|
| `results/associations.csv`, `study_slopes.csv` | All 494 tested genera and unadjusted source slopes. |
| `results/candidates.csv`, `positive.csv`, `negative.csv` | 13 positive and 7 negative candidates. Four pass both corrections. |
| `results/omissions.csv` | 920 fits, one per candidate and omitted source. |
| `results/blocked/`, `regrouped_only.csv` | Alternative grouping and four additional labels unique to that screen. |
| `results/curves.csv`, `points.csv` | Linear and hybrid contrasts and partial residuals. |
| `results/midas_plants.csv`, `external.csv` | 596 eligible plants and five matching genera, plus alternative sample sets. |
| `results/evidence.csv`, `negative_evidence.csv` | Bilingual assessments with source references. The full table includes four sensitivity-only labels. |
| `results/wang_flow.csv`, `zhang_counts.csv` | Source coverage and independent count checks. |
| `figures/` | Association slopes, negative-slope sensitivity, hybrid curves and external rank correlations. |

In `candidates.csv`, `beta` is the adjusted slope and `q_meta` is the BH-adjusted synthesis p-value. `beta_common_reference` uses genera detected in ≥80% of samples, removing the candidate itself. `beta_omit_denominator` removes the candidate count from the response denominator. `beta_detected` and `beta_variable` use restricted data. Blank coefficients indicate unavailable estimates. A label missing in another taxonomy is not treated as zero abundance.

## Optional reconstruction from source files

Use `python preprocess.py --raw raw --run` for a checked rebuild from the five downloaded files plus the original [Zhang ASV export](data/zhang2026_asv_gtdb_taxonomy.csv). Add `--download` to fetch missing public files. To infer ASVs from the bundled reads, add `--zhang-fastq` (requires R and dada2). See [DOWNLOADS.md](DOWNLOADS.md) for dependencies and input checks. Rebuilding uses an isolated directory and leaves `input/` unchanged.

### MiDAS only

The normal workflow uses the included extracts. To independently regenerate those four inputs, obtain the extracted [MiDAS analysis release](https://doi.org/10.6084/m9.figshare.16566408.v1) and pass the directory containing `V4ASV.tab`, `V4ASV_vs_GTDB_SSU_r89.sintax`, `2020-07-03_Sequencing_metadata.txt` and `DataS1_210413.txt`.

```sh
python source/midas.py "/path/to/MiDAS4"
python extract_midas.py "/path/to/MiDAS4"
python source/extract_midas4_gtdb_subset.py --dir "/path/to/MiDAS4"
```

These scripts write to `reconstructed/` and leave the release inputs unchanged. The matched genus extraction checks read totals against the frozen inventory. The smaller subset uses a target-enriched design and is used only for comparison.

## Citation and reuse

Please cite the following thesis for **ANAMMOX_correlation_analysis** and its Zhang (2026) sequencing data.

Zhang, Z. (2026). *Enrichment and evaluation of anaerobic ammonium oxidation (ANAMMOX) bacteria contribution to nitrogen removal efficiency* [Master’s thesis, National Taiwan University]. [https://doi.org/10.6342/NTU202600468](https://doi.org/10.6342/NTU202600468)

[GitHub citation metadata](CITATION.cff) · [BibTeX](CITATION.bib) · [Bibliography](references.txt)

The original code is licensed under [MIT](LICENSE). The author has approved public inclusion of the Zhang sequencing data. Other sources retain their own attribution and reuse conditions, including [GTDB CC BY-SA 4.0](https://gtdb.ecogenomic.org/licenses). See [data provenance](DATA_SOURCES.md) before redistributing third-party material.

## ANAMMOX_correlation_analysis 中文说明

本项目收录 Zhang（2026）的[全部 10 份 HiFi 测序文件及 3 份原始导出表](data/README.md)，以及 0.6.1 版的分析程序、制图代码和处理后的输入数据。主分析包含 347 个样本、46 个来源组。MiDAS 资料独立用于厂间比较，Keren 分类表仅用于核对菌属。

[原始项目、下载项和格式转换](DOWNLOADS.md) · [从下载文件复算](DOWNLOADS.md#中文复算说明)

## 快速使用

完整解压到可写目录。Windows 推荐安装 64 位 Python 3.11，双击 `run_windows.bat`。首次运行需要联网安装依赖，之后可离线执行分析。脚本也支持直接调用环境中的解释器。Linux 与 macOS 命令见[英文说明](#run)。

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe run.py --check-inputs
.\.venv\Scripts\python.exe run.py
```

完成后可用 `python run.py --verify` 核验结果，或用 `python run.py --plots-only` 依据已有表格重新制图。使用这些简写时，请先激活虚拟环境。Windows Python 3.8.6 已实测。其他平台未实机测试。请保留原始文件编码和换行符，避免使用电子表格软件另存输入文件导致校验失败。

## 分析和输出

- `model.py`、`mixed.py` 和 `assoc.py` 负责读入数据、组成变换、混合效应回归、随机效应荟萃分析及多重检验。494 个属使用统一的双侧检验和方向筛选条件。
- `run.py` 对 20 个主要候选逐一删除来源组，合计 920 次重拟合。它还检查来源分组、常见菌属参照、共享分母与检出条件的影响，并用高斯核描述线性模型残差中的非线性。
- `external.py` 比较 596 座污水厂的资料。`catalogue.py` 将预先整理的文献证据与本次分析结果连接。`plots.py` 生成四组 PNG 和 PDF 图。`verify.py` 检查输入及复现结果。
- `results/` 下共有 17 份 CSV。建议先看 `candidates.csv` 和 `evidence.csv`。主筛选有 13 个正相关、7 个负相关候选。后者另见 `negative_evidence.csv`。仅在替代分组中入选的 4 个标签单独标注。
- `figures/` 依次展示关联方向、负相关敏感性、非线性曲线和外部数据。图表和结果均由代码生成，重复运行会覆盖同名输出。

这里的关联描述同一来源组内的相对组成变化。培养时间、绝对生物量与底物流量未统一测量，不能直接推断具体菌株具有促生、抑制或竞争作用。

## 引用方式

引用本项目或 `data/` 中 Zhang（2026）的测序结果时，直接引用[上述硕士论文](#citation-and-reuse)即可。文内引用写作 Zhang (2026) 或 (Zhang, 2026)。[BibTeX](CITATION.bib) 仅含这一条文献。

原创代码采用 [MIT 许可](LICENSE)。Zhang（2026）的测序数据已获作者同意公开。其他来源的数据及 GTDB 分类信息保留各自许可与署名要求，详见[来源说明](DATA_SOURCES.md)。
