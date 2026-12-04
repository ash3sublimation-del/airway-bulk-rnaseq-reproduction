# Airway bulk RNA-seq 入门复现

[English README](README.md)

做项目之前我还是一个什么都不懂的新生，甚至连Ubuntu都没安装。以前我只会一点python和高中生物的知识，刚接触R的时候感觉一头雾水，现在虽然不能说非常了解，但至少能看懂好多以前很陌生的代码了。感谢gpt，感谢愿意教我的同伴。

本项目用 [GEO GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) 的人气道平滑肌数据练习 bulk RNA-seq。第一部分从同一供体的两份原始 FASTQ 做到基因计数。第二部分用 Bioconductor `airway` 数据包中的 8 个样本做四位供体的配对差异表达分析。（下载耗时太长了，主包懒得再等5，6个小时了。还有下载509R2的时候报错了，只能重新再等5，6小时。。。）

| 部分 | 本次输入 | 主要产出 |
| --- | --- | --- |
| FASTQ 到基因计数 | `N61311` 的未处理样本 `SRR1039508` 和地塞米松处理样本 `SRR1039509` | FastQC / MultiQC 报告、fastp 清理结果、排序 BAM 和 featureCounts 基因计数 |
| 配对差异表达 | `airway` 包自带的 8 样本计数矩阵 | 全基因结果 TSV、MA 图和 `CRISPLD2` 供体配对图 |

原始数据练习使用 GRCh38 / Ensembl 113。`airway` 包的计数基于 GRCh37 / Ensembl 75，使用了不同的比对和计数方法。DESeq2 使用包里的完整矩阵，其余六份原始样本无须下载。

## 先跑 DESeq2

在 **Ubuntu / WSL 终端**打开仓库根目录。已有对应 Conda 环境时，可跳过创建环境的命令。Miniforge 未自动初始化，用 `source ~/miniforge3/etc/profile.d/conda.sh` 加载 Conda，路径以本机安装位置为准。（每次都要加载Conda其实有点麻烦，但我不知道怎么自动初始化）

```bash
conda env create --file environment-r.yml
conda run -n airway-r --no-capture-output Rscript --vanilla scripts/run_deseq2.R
```

脚本对照 [样本表](metadata/samples.tsv) 检查供体和分组，然后用 `~ cell + dex` 建模。`cell` 考虑不同供体细胞系的表达基线，`dex` 估计地塞米松处理效应。对比为 `dex_trt_vs_untrt`，即处理组相对于同一供体的未处理对照。

运行成功后，可以在 `results/reproduced/deseq2/` 找到新的结果表、两张 PDF 图、`summary.tsv`、`CRISPLD2` 的归一化计数和 R 环境记录。项目已有的结果放在 [展示用 TSV](results/deseq2/airway_dex_vs_untrt.tsv) 和 [英文首页的结果图](README.md#results)。

- **MA 图**横轴是平均归一化计数，纵轴是 `log2FoldChange`。蓝点表示 `padj < 0.05`。本次得到 **2,211 个上调和 1,817 个下调**，共 **4,028 个**。
- **配对图**每条线对应一位供体，纵轴是 `CRISPLD2` 的归一化计数。四位供体的处理组计数都更高，模型估计 `log2FoldChange ≈ 2.63`，相当于约 **6.2 倍**。
- 包里的矩阵有 **63,677 个基因条目 × 8 个样本**，其中 **33,469** 个基因的总计数非零。低平均归一化计数可触发独立过滤，使 `padj` 为 `NA`。本次有 **16,782** 个基因的 `padj` 可用。详见 [DESeq2 汇总](results/deseq2/summary.tsv) 和 [CRISPLD2 的归一化计数](results/deseq2/CRISPLD2_normalized_counts.tsv)。

## 复跑 FASTQ 到基因计数

四个压缩 FASTQ 约 **4.77 GB**。原始数据目录（含一次故障备份）、清理后 FASTQ、参考文件和 BAM 在归档检查时共占约 **24 GiB**，运行时还需为临时文件和 Conda 环境预留空间。练习环境是 Ubuntu 24.04，HISAT2 用 4 线程构建索引。脚本使用 Ubuntu 自带的 Bash 和常用核心命令，并需要 `curl`。

```bash
conda env create --file environment.yml
conda run -n rnaseq --no-capture-output bash scripts/run_fastq.sh
```

也可以在 `bash scripts/run_fastq.sh` 后附上表中的阶段名，按顺序执行或从已有结果接续。新结果保存在 `results/reproduced/fastq/`，比对日志保存在 `logs/`。

| 阶段 | 在做什么 | 怎么判断成功 |
| --- | --- | --- |
| `download` | 根据 [文件清单](metadata/fastq_manifest.tsv) 获取 R1、R2 并校验。 | 两个样本共四个正式 FASTQ，各有通过的字节数和 MD5 校验。 |
| `qc` | FastQC 原始质控，MultiQC 汇总。 | 报告含四条原始 FastQC 记录。 |
| `trim` | fastp 双端接头检测。低于 Q20 的碱基占比超过 40%、N 超过 5 个或修剪后短于 30 bp 的读段按配置过滤。 | 两份 fastp 报告和四个清理后 FASTQ。MultiQC 用 `--dirs` 区分原始与清理后结果。 |
| `reference` | 下载匹配的 GRCh38 主组装 FASTA 和 Ensembl 113 GTF，生成 HISAT2 索引和已知剪接位点表。 | 本次生成 8 个索引文件和 528,703 条剪接位点记录。 |
| `align` | HISAT2 比对，SAMtools 排序、快速检查并索引。 | 两个样本各生成一份排序 BAM 和 `.bai`，并保存独立比对日志。 |
| `count` | featureCounts 用 `-p --countReadPairs -s 0 -t exon -g gene_id` 按双端片段生成基因计数。 | 两个计数表的计数合计各自等于 `.summary` 的 `Assigned`。 |

| 指标 | 未处理 | 地塞米松处理 |
| --- | ---: | ---: |
| fastp 保留率 | 97.61% | 96.52% |
| HISAT2 总体比对率 | 98.28% | 97.84% |
| featureCounts 已分配片段数 | 18,620,786 | 17,017,723 |

本次 R2 的第 9 位在清理后仍有 N 峰。fastp 允许少量 N，因此可在同一参数下继续比对（但是看着好难受），再查看比对日志。若 FASTQ 下载到完整大小却未通过 MD5，先把错误文件移走，再重新下载。比较 MultiQC 时，确认原始与清理后的样本都出现在报告里。

说起来，一开始什么都不懂的时候经常把fastQ，fastQC，fastp记成一个东西。。。。

[数据与方法引用](references.md) · [R 会话记录](metadata/sessionInfo.txt)
