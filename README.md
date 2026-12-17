# PPODC | Research materials and table index

**Prescribed-Performance Relay Guidance with Command–Response Disturbance Compensation**

**Table 6 dataset** — [Zenodo DOI 10.5281/zenodo.25334177](https://doi.org/10.5281/zenodo.25334177) · [Zenodo record](https://zenodo.org/records/25334177) · [GitHub release v1.0.0](https://github.com/zh267/PPODC-MC500-statistics/releases/tag/v1.0.0)

For **Table 6** (500 trials per method), download **PPODC-MC500-statistics-v1.0.0.zip** and open `TABLE6.html` for the English tables. Run `python3 verify.py --checksums` (Windows, `py -3 verify.py --checksums`) from the extracted folder to check the saved outcomes and file integrity. The Monte Carlo summary inside this repository’s `data.zip` covers an earlier experiment with **20 trials per method**. It is retained for provenance and was excluded from Table 6.

## Where to find each result

| Manuscript result | File | What the file provides |
| --- | --- | --- |
| Table 3 | `data/proposed_metrics.csv` | Four rows of reported metrics. A missing post-interval mean is shown as a dash in the table. |
| Table 4 | `data/ablation_summary.csv` | Three rows from the nominal comparison, including PN-align+PPC. |
| Table 5 | `data/tau_sweep.csv` | Eight rows of comparisons. Saturation is reported as a count. |
| Table 6 | [Trial records](https://github.com/zh267/PPODC-MC500-statistics/blob/v1.0.0/data/trials.csv) and [statistical checks](https://github.com/zh267/PPODC-MC500-statistics/tree/v1.0.0#verification) | Three groups of 500 trials, including PPC-inversion. Saturation is reported as mean duty in percent. |

The first three CSVs are inside [data.zip](data.zip), together with `data/hit_summary.csv` and the historical `data/monte_carlo_summary.csv`. The archive’s SHA-256 is `3ce223d51c41f3e01964338c237e901e92af343b01d4fecc65d89de06a61b6c0`.

## Scope and citation

The software record is [Zenodo, version 1, DOI 10.5281/zenodo.23660447](https://doi.org/10.5281/zenodo.23660447). The file `PPODC-main.zip` corresponds to the [26 October 2026 snapshot](https://github.com/zh267/PPODC/tree/f006e856742478794a195ff5292b2ddefa256807). Its published MD5 is `6e4d2161a732c3760684770f0c73acab`. The nested `data.zip` includes the earlier 20-trial summary. Later changes to this README do not alter the archived files.

For the 1,500 trial outcomes, cite Linjunhao Li, Dongjun Zhang and Hao Zhuge (2026), [Table 6 Monte Carlo trial outcomes and statistical verification for Prescribed-Performance Relay Guidance with Command–Response Disturbance Compensation](https://doi.org/10.5281/zenodo.25334177), Zenodo, version 1.0.0. The named ZIP asset in [GitHub release v1.0.0](https://github.com/zh267/PPODC-MC500-statistics/releases/tag/v1.0.0) (commit `fd18f83`) and the Zenodo dataset ZIP have identical bytes. Their SHA-256 is `725e40fdea172edb07cc89ad65991fc3fb73ca2b72501f8a96df9662199266dc`.

The comparisons use different protocols. PN-align+PPC and PPC-inversion retain their recorded labels. A shared label such as Proposed does not establish that the implementation and evaluation samples are identical across experiments. Changing the trial count alone does not establish equivalence. The statistical check for Table 6 starts with saved outcomes and does not rerun the simulations.

## 中文说明

表 3 至表 5 的汇总值见本仓库的 `data.zip`。其中每种方法 20 次的历史蒙特卡洛汇总未用于表 6。表 6 每种方法 500 次，共 1,500 条记录，详见[统计数据正式发布页](https://github.com/zh267/PPODC-MC500-statistics/releases/tag/v1.0.0)。表 5 的饱和次数与表 6 的平均饱和占比采用不同单位。请按各自的原始标签和评价范围解读结果。Zenodo v1 对应 2026 年 10 月 26 日的软件快照（提交 `f006e85`），表 6 的 1,500 条统计记录请引用[独立数据集 DOI 10.5281/zenodo.25334177](https://doi.org/10.5281/zenodo.25334177)，对应统计仓库 v1.0.0（提交 `fd18f83`）。解压后双击 `TABLE6.html` 可离线查看英文结果。
