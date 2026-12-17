# PPODC | Research materials and table index

**Prescribed-Performance Relay Guidance with Command–Response Disturbance Compensation**

For **Table 6** (500 trials per method), use the [separate statistical dataset and verification guide](https://github.com/zh267/PPODC-MC500-statistics). The Monte Carlo summary inside this repository’s `data.zip` covers an earlier experiment with **20 trials per method**. It is retained for provenance and was excluded from Table 6.

## Where to find each result

| Manuscript result | File | What the file provides |
| --- | --- | --- |
| Table 3 | `data/proposed_metrics.csv` | Four rows of reported metrics. A missing post-interval mean is shown as a dash in the table. |
| Table 4 | `data/ablation_summary.csv` | Three rows from the nominal comparison, including PN-align+PPC. |
| Table 5 | `data/tau_sweep.csv` | Eight rows of comparisons. Saturation is reported as a count. |
| Table 6 | [Trial records](https://github.com/zh267/PPODC-MC500-statistics/blob/2cfefb42323fa81573878008c9d10a372614ab18/data/trials.csv) and [statistical checks](https://github.com/zh267/PPODC-MC500-statistics#verification) | Three groups of 500 trials, including PPC-inversion. Saturation is reported as mean duty in percent. |

The first three CSVs are inside [data.zip](data.zip), together with `data/hit_summary.csv` and the historical `data/monte_carlo_summary.csv`. The archive’s SHA-256 is `3ce223d51c41f3e01964338c237e901e92af343b01d4fecc65d89de06a61b6c0`.

## Scope and citation

The software record is [Zenodo, version 1, DOI 10.5281/zenodo.23660447](https://doi.org/10.5281/zenodo.23660447). Cite the [separate Table 6 dataset](https://github.com/zh267/PPODC-MC500-statistics) when referring to the 1,500 trial outcomes. The software DOI does not serve as a persistent identifier for that dataset.

The comparisons use different protocols. PN-align+PPC and PPC-inversion retain their recorded labels. A shared label such as Proposed does not establish that the implementation and evaluation samples are identical across experiments. Changing the trial count alone does not establish equivalence. The statistical check for Table 6 starts with saved outcomes and does not rerun the simulations.

## 中文说明

表 3 至表 5 的汇总值见本仓库的 `data.zip`。其中每种方法 20 次的历史蒙特卡洛汇总未用于表 6。表 6 每种方法 500 次，共 1,500 条记录，详见[独立统计仓库](https://github.com/zh267/PPODC-MC500-statistics)。表 5 的饱和次数与表 6 的平均饱和占比采用不同单位。请按各自的原始标签和评价范围解读结果。Zenodo v1 对应软件归档，表 6 的逐次数据需另引统计仓库。
