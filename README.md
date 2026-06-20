# Chapter 4 simulation package

## Files

- `chapter4_body.tex`: 第四章正文，可直接 `\input{chapter4_body.tex}` 并入全文。
- `chapter4_standalone.tex`: 可单独编译的第四章 LaTeX 文件。
- `run_chapter4_simulation.py`: 一键运行主脚本，自动生成确定性仿真图、消融图、鲁棒性图、LaTeX 表格和 CSV 数据。
- `run_monte_carlo_only.py`: 单独重算 Monte Carlo 表格的脚本。
- `run_all.sh`: Linux/macOS 下一键运行脚本。
- `figures/`: 自动生成的 PDF/PNG 图。
- `tables/`: 自动生成的 LaTeX 表格。
- `data/`: 自动生成的 CSV 指标数据。

## One-click run

```bash
bash run_all.sh
```

或直接运行：

```bash
python run_chapter4_simulation.py --mc 0
```

`--mc 0` 表示主脚本使用包内预置的 Monte Carlo 汇总表，这样可以快速重生成主要图表。若要重新计算 Monte Carlo 表格，单独运行：

```bash
python run_monte_carlo_only.py --mc 20
```

投稿前建议把样本数提高，例如：

```bash
python run_monte_carlo_only.py --mc 100
```

## LaTeX compile

```bash
xelatex chapter4_standalone.tex
```

建议使用 XeLaTeX 编译中文。如果并入英文 SCI 模板，可把 `chapter4_body.tex` 翻译为英文，并保留 `figures/` 与 `tables/` 路径结构。
