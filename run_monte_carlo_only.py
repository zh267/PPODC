# -*- coding: utf-8 -*-
"""Recompute only the Monte Carlo table for Chapter 4."""
import argparse
from pathlib import Path
from run_chapter4_simulation import run_monte_carlo, write_csv, write_latex_table


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mc", type=int, default=20, help="number of Monte Carlo trials")
    parser.add_argument("--out", type=str, default=".", help="output directory")
    args = parser.parse_args()

    out = Path(args.out).resolve()
    tables = out / "tables"
    data = out / "data"
    tables.mkdir(parents=True, exist_ok=True)
    data.mkdir(parents=True, exist_ok=True)

    print(f"Running Monte Carlo only, N={args.mc}...", flush=True)
    rows = run_monte_carlo(args.mc)
    write_csv(data / "monte_carlo_summary.csv", rows)
    tex_rows = [[r["method"], r["trials"], r["success_rate_percent"], r["mean_max_ratio"], r["std_max_ratio"], r["mean_hit_time_s"], r["mean_total_sat_count"]] for r in rows]
    write_latex_table(
        tables / "table_monte_carlo.tex",
        ["方法", "样本数", "成功率/\\%", r"$\\mathrm{mean}(\\max |e|/\\rho)$", "标准差", "平均命中时间/s", "平均饱和次数"],
        tex_rows,
        "ccccccc",
        "随机初始误差下的Monte Carlo统计结果",
        "tab:monte_carlo",
    )
    print("Monte Carlo table updated.", flush=True)


if __name__ == "__main__":
    main()
