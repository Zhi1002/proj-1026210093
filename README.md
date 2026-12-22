# 细菌基因组越大，GC 含量就越高吗？

本项目使用 [Madin 等人的公开性状数据](https://doi.org/10.1038/s41597-020-0497-4)，比较不同分类层级的细菌基因组大小与 GC 含量关联。数据版本、处理说明和署名见 [数据说明](data/README.md)。[报告](report.pdf)和[已带输出的 Notebook](analysis.ipynb)均可直接阅读。

在 4,472 个物种上，Pearson r 为 0.533，门内中心化后为 0.442。在有属名的相同 4,040 个物种中，总体、门内和属内相关分别为 0.556、0.466 和 0.044。属内估计的整群重抽区间跨过零。跨物种关联不能直接推导出单一谱系内的演化过程。

![同一批物种的总体、门内与属内比较](figures/05_levels.png)

## 复现方式

将整个项目下载或解压，保留目录结构。在项目根目录使用 Python 3.12。建议新建虚拟环境，以下命令均在该环境中运行。依赖安装后分析不需要网络，脚本会覆盖同名结果和图件。

```bash
python -m pip install -r requirements.txt
python verify_source.py
python analysis.py
```

如使用交互环境，再安装 JupyterLab 和内核，并打开 Notebook。在同一环境选择 Python 3 内核，从头运行全部单元。分析脚本和 Notebook 是两种入口，任选其一即可。

```bash
python -m pip install jupyterlab ipykernel
python -m jupyter lab analysis.ipynb
```

## 文件与报告的对应关系

| 位置 | 复核对象 |
| --- | --- |
| data/traits.csv | 保留原始行序和缺失的物种汇总表节选。 |
| results/flow.csv、availability.csv、analysis_data.csv | 筛选计数、各门数据可用率、主样本及两个换算变量。 |
| results/description.csv、deciles.csv、models.csv | 描述统计、十分位组均值、各模型的相关系数及离差乘积和。 |
| results/phyla.csv、bootstrap.csv、permutation.csv | 分门结果、分层重抽及门内置换。小门不报告的估计以空值表示。 |
| results/genus_draws.csv、within_genus_boot.csv | 代表物种抽样、属整群抽样及属内重抽。 |
| results/leave_one_out.csv、within_genus_loo.csv、additional.csv | 各去掉一个门或属的估计，以及其他敏感性检验。 |
| figures/ | 同一图件同时提供 PDF 矢量版与 PNG 位图版。按报告图 1 至图 6 的顺序，文件前缀分别为 05、01、02、03、04、06。 |

各次重抽的原始统计量可以直接按列取 0.025 和 0.975 分位数。代码含样本量、分类编号、协方差分解和独立拟合核对。运行环境为 Python 3.12.14，已按顺序执行 Notebook 的 12 个 Python 单元并与独立脚本核对 14 个 CSV 文件。检查在 Python 解释器中完成，未在 Jupyter 前端演练。

项目由 OpenAI ChatGPT（Codex 工作模式）辅助完成选题、检索、代码、图表和撰写。物种表在原作者的公开仓库中获取，未使用私人研究数据。
