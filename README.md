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



```bash
python run_monte_carlo_only.py --mc 500
```

## LaTeX compile

```bash
xelatex chapter4_standalone.tex
``

