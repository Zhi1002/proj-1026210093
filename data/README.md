# 数据来源与复核

原作者为 Joshua S. Madin 等。请引用 Madin JS et al. (2020) [A synthesis of bacterial and archaeal phenotypic trait data](https://doi.org/10.1038/s41597-020-0497-4), Scientific Data 7, 170。作者的[数据集说明](https://jmadinlab.github.io/datasets/madin-2020)将[数据集](https://doi.org/10.6084/m9.figshare.c.4843290.v1)标注为 CC BY，本项目沿用署名要求。数据的此项说明不涵盖上游代码。

本次实际使用的是作者 [GitHub 仓库的 NCBI 物种汇总表](https://github.com/bacteria-archaea-traits/bacteria-archaea-traits/blob/master/output/condensed_species_NCBI.csv)，读取日期为 2026-12-21。以 Git blob 68360e3408ac0be2729da9a4acf4d9744bacfdf5 为版本依据，主分支未来可能变动。并未假设 Figshare 文件与仓库版本逐字节一致。

## 对原数据做了哪些修改

仅抽取以下 10 列，保留全部 14,893 行、原有顺序、数值精度和 NA 缺失标记，统一为 UTF-8、LF 换行。已对照完整上游 CSV 逐行检查这 148,930 个字段。所有筛选均在后续代码中进行。

| 原始字段 | 定义 |
| --- | --- |
| species_tax_id, species | 物种级分类标识和标签。编号用于检查唯一性。 |
| genus, family, phylum, superkingdom | 属、科、门、域。保留来源原名，分析未使用科作为校正变量。 |
| genome_size | 物种汇总的基因组大小，单位为 bp，因取平均可含小数。 |
| gc_content | 物种汇总的 GC 百分数。例如 51 代表 51%，无需再乘 100。 |
| genome_size.count, gc_content.count | 两项汇总性状分别对应的原始记录数，不能当作两种性状均已测量的独立菌株数。 |

运行 `python verify_source.py` 校验项目内快照。若需与上游核对，下载上述文件后运行 `python verify_source.py /path/to/condensed_species_NCBI.csv`。它将检查记录数、行序和每一个保留字段，并显示原始文件 Git blob 标识。完整上游表仅用于可选核对，离线重算无需下载。

本地 traits.csv 的 SHA-256（LF）为 `157cdacb728641d31e2a9b8b56e242f94f9d5aefd663ac3195ce767551719c84`。
