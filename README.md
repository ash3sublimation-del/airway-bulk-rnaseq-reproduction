# Airway bulk RNA-seq reproduction

[中文说明](README_CN.md)

I started this project as a complete beginner. I hadn't even installed Ubuntu. I knew a little Python and some high-school biology, and R made very little sense to me at first. I still have a lot to learn, but I can now read code that used to look completely unfamiliar. Thanks to ChatGPT and to the peers who took the time to teach me.

This project reproduces two parts of a bulk RNA-seq workflow using public human airway smooth muscle data from [GEO GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778).

| Analysis | Input | Output |
| --- | --- | --- |
| FASTQ to gene counts | One donor, untreated `SRR1039508` and dexamethasone-treated `SRR1039509` | FastQC and MultiQC reports, fastp outputs, HISAT2 alignments, and featureCounts tables |
| Paired differential expression | All eight samples in the Bioconductor `airway` count object, with four donor pairs | DESeq2 results, an MA plot, and a paired plot for `CRISPLD2` |

The FASTQ exercise uses human GRCh38 and Ensembl release 113. The DESeq2 analysis uses the eight published package counts, which were generated with GRCh37 and Ensembl release 75. The model `~ cell + dex` accounts for differences between donor cell lines and estimates the dexamethasone-treated versus untreated contrast.

The downloads took five or six hours, and the R2 file for `SRR1039509` failed and had to be downloaded again. After that, I was happy to use the packaged counts for the paired analysis and call it a day on the FASTQ downloads.

## Results

At adjusted `p < 0.05`, DESeq2 found **2,211 upregulated** and **1,817 downregulated** genes in this run. The estimated `log2FoldChange` for `CRISPLD2` was **2.63**, corresponding to about **6.2-fold** higher expression with treatment.

| MA plot | CRISPLD2 by donor |
| --- | --- |
| ![MA plot showing log2 fold change versus mean normalized count](results/deseq2/airway_dex_MA.png) | ![Paired plot showing higher CRISPLD2 normalized counts in all four treated samples](results/deseq2/CRISPLD2_paired.png) |
| [PDF](results/deseq2/airway_dex_MA.pdf) | [PDF](results/deseq2/CRISPLD2_paired.pdf) |

[Full differential expression TSV](results/deseq2/airway_dex_vs_untrt.tsv) · [DESeq2 summary](results/deseq2/summary.tsv) · [Untreated featureCounts summary](results/counts/SRR1039508.counts.txt.summary) · [Treated featureCounts summary](results/counts/SRR1039509.counts.txt.summary)

## Run the analysis

Run the examples from the repository root in Ubuntu or WSL with Conda available. The DESeq2 entry point uses the packaged count object and can run on its own.

My Miniforge setup didn't load Conda automatically, so I kept running `source ~/miniforge3/etc/profile.d/conda.sh` when I opened a new terminal. Setting up automatic initialization was one of the things I hadn't figured out yet.

```bash
conda env create --file environment-r.yml
conda run -n airway-r --no-capture-output Rscript --vanilla scripts/run_deseq2.R
```

To reproduce the two-sample FASTQ exercise, install the shell tools. The four compressed FASTQs total about 4.77 GB. Reference files, indexes, alignments, and temporary files require additional storage.

```bash
conda env create --file environment.yml
conda run -n rnaseq --no-capture-output bash scripts/run_fastq.sh
```

I used to mix up FASTQ, FastQC, and fastp. I also kept staring at that spike in ambiguous bases at position 9 of R2, which was still there after trimming. I kept the same settings for both samples and checked the alignment logs afterward.

New results are written under `results/reproduced/`. See the [Chinese walkthrough](README_CN.md) for the individual FASTQ stages, the [sample table](metadata/samples.tsv) for group assignments, and [references](references.md) for source data and methods.
