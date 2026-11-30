# Analysis code for TENT4A/B-mediated mixed poly(A) tailing in neurons

Code for the figures and the analyses of

> **TENT4A/B-mediated mixed poly(A) tailing selectively protects dendritically targeted mRNAs to
> support dendrite development and synaptic function**
>
> Chan-Woo Park, Chaewon Lee, Seungbeom Han, Ki-Heon Lee, Chi Hong Shin, Seong Bin Kim, Hyosang Kim,
> Huiseon Hwang, Min-Yeong Park, Taeeun Kim, Maria Seo-Hyun Kim, Seonghan Lee, Yuka Kabayama,
> Dónal O'Carroll, Won-Suk Chung, Eunjoon Kim, Hyeshik Chang, V. Narry Kim and Ki-Jun Yoon

This repository holds the R and Python that produced the published panels and the statistics behind
them. It is code only. No sequencing reads, no mass-spectrometry files and no unpublished data are
committed here; the section **Inputs** says where each input comes from.

The panel letters are those of the submitted version of the figures.

## Layout

```
figures/            one directory per published figure panel
  INDEX.md          the table of panel -> scripts, and the panels that have no script
  figure_1/1b/      every script that draws Figure 1B and computes its statistics
    RUN.txt         the exact invocation that produced the artwork in the paper
  ...
  figure_s6/s6g/
    server/         the steps of that analysis that were run on a Linux compute server
analysis/           analyses that are not tied to one panel
  rnaseq/           DESeq2 on the cortex and hippocampus libraries, and their comparison
  actd/             actinomycin D half-life fitting and the half-life change distributions
  enrichment/       gene ontology and disease enrichment
  rtqpcr/           primary-neuron RT-qPCR
```

[`figures/INDEX.md`](figures/INDEX.md) is the map from a figure panel to the scripts that make it.
Start there.

A script that several panels share sits in each of their directories, rather than in a shared
library, so that one panel directory can be run on its own. That is why the same file name appears
more than once.

## Running a panel

Ninety-nine of the 112 panel directories carry a `RUN.txt` with the commands that produced the
artwork in the paper, in order, with the environment variables each script reads. The remaining
thirteen, the mEPSC and behaviour panels of Figures 2 and S2, carry a `run.sh` that runs the whole
recipe instead. Either way, run it from inside that directory. Scripts write their output to a
`_rebuild/` directory of their own; none of them writes back over an input.

Each script's header comment states what it draws, which inputs it reads, which environment
variables change its behaviour and what it writes.

Every script resolves its inputs under two placeholders:

| placeholder | what it is |
|---|---|
| `DATA_ROOT` | the directory holding the input files for the analyses, laid out as below |
| `SERVER_ROOT` | the working directory of the stem-loop prediction pipeline on a Linux compute server, for the scripts under `figures/*/*/server/` only |

Substitute the two for real paths before running, for example with `sed -i`, or export them and
edit the one assignment at the top of the script you are running.

`DATA_ROOT` must contain:

```
DATA_ROOT/
  inputs/           the files the panel scripts read. Its top-level directory names
                    (Desktop, Documents, Downloads, F, E) are historical, from the tree the
                    files were collected from, and carry no meaning
  panels/           per-panel derived data and computed statistics
  source/           per-experiment source files shared by several panels
  external/         the few inputs that were held outside the figure archive
```

## Inputs

Nothing under `DATA_ROOT` is in this repository. The inputs are, by kind:

| input | where it comes from |
|---|---|
| bulk RNA-seq reads and count tables | GEO, accession in the paper's data availability statement |
| nanopore direct RNA sequencing | GEO, accession in the paper's data availability statement |
| MPRA sequencing | GEO, accession in the paper's data availability statement |
| TENT4A IP mass spectrometry | ProteomeXchange, accession in the paper's data availability statement |
| the MPRA library and its per-fragment activity | Table S5 of the paper |
| the stem-loop motif calls | Table S6 of the paper |
| oligonucleotides | Table S7 of the paper |
| per-panel measured values: Sholl, spine, puncta, mEPSC, MEA, behaviour, RT-qPCR, half-life | the paper's source data |
| mouse annotation | GENCODE vM35 (Ensembl 113 to 116 for the direct RNA sequencing) |
| human annotation | GENCODE v46 |
| conservation | UCSC `mm39.phastCons35way` and `mm39.phyloP35way` |
| liftover | UCSC `mm39ToHg38.over.chain.gz` |

## Software

The versions below are the ones the analyses were run with, as recorded in the STAR Methods. They
are what was installed, not a minimum. A panel re-rendered on another version may differ in
antialiasing or in a default theme without the numbers changing.

### Interpreters

| | |
|---|---|
| R | 4.5.2 |
| Python | 3.14.3 |

### Read processing, alignment and quantification

| | |
|---|---|
| STAR | 2.7.3a |
| featureCounts (Subread) | 1.5.3, 2.0.0, 2.0.3 and 2.1.1 |
| Trimmomatic | 0.39 |
| Bowtie2 | 2.5.4 |
| Dorado | 2.0.0 |
| minimap2 | 2.30-r1287 |
| SAMtools | 1.18 and 1.23 |
| PolyAGlot | 0.1.0 |

### Analysis

| | |
|---|---|
| DESeq2 | 1.50.2 |
| MPRAnalyze | 1.28.0 |
| fgsea | 1.36.2 |
| RRHO2 | 1.0 |
| lme4 | 2.0.6 |
| SciPy | 1.17.1 |
| EternaFold | 1.3.1, with `EternaFoldParams.v1` |
| g:Profiler | e114_eg62_p19 |
| Enrichr | web service |

### Imaging and instrument software

| | |
|---|---|
| Fiji / ImageJ | 1.54p and 1.54r |
| SNT | 5.0.13 |
| Spot Spine | as distributed |
| SynBot | bundling SynQuant 1.2.9 and ilastik4ij 1.8.2 |
| Cellpose-SAM | model `cpsam_v2` |
| AxIS (Axion Biosystems) | 2.0.4.21 |
| CFX Maestro (Bio-Rad) | as distributed |

### R packages installed in the environment the panels were made in

data.table 1.18.6.1, ggplot2 4.0.1, patchwork 1.3.2, svglite 2.2.2, rsvg 2.7.0,
systemfonts 1.3.2, readxl 1.5.0, readr 2.2.0, openxlsx 4.2.9, arrow 25.0.1, jsonlite 2.0.0,
httr 1.4.9, dplyr 1.1.4, tidyr 1.3.2, tibble 3.3.0, magrittr 2.0.4, png 0.1.9, ggh4x 0.3.1,
clusterProfiler 4.18.4, DEGreport 1.46.0, genefilter 1.92.0, sva 3.58.0, EnhancedVolcano 1.28.2,
lmerTest 3.2.1, pheatmap 1.0.13, ggrepel 0.9.6, ggtext 0.2.0, ggnewscale 0.5.2, ggpubr 1.0.0,
gplots 3.3.0, RColorBrewer 1.1.3.

### Python packages installed in the same environment

numpy 2.4.2, pandas 3.0.1, scipy 1.17.1, statsmodels 0.14.6, matplotlib 3.10.8, seaborn 0.13.2,
pingouin 0.6.0, polars 1.38.1, scikit-learn 1.8.0, pyarrow 23.0.1, python-pptx 1.0.2,
python-docx 1.2.0, openpyxl 3.1.5, Pillow 12.1.1, tifffile 2026.6.1, PyMuPDF 2.0, pypdf 6.10.0,
nd2 0.11.3, cellpose 4.2.1.1.

### Fonts

Every panel is set in Arial. On a machine without it the text metrics change and a panel will not
reproduce byte for byte.

## What is not in this repository

- **Data.** See **Inputs** above.
- **Panels with no script.** Twenty-nine panels have no code. `figures/INDEX.md` names every one of
  them. All but two are schematics of an experimental design, representative micrographs,
  immunoblots or genotyping gels, and carry no quantification. The two that do report numbers are
  **Figure 5B**, the TENT4B interactome, and **Figure 5K**, the puncta counts after *Zcchc14*
  knockdown. Each is the same analysis as a panel whose code is here, Figure 5A for 5B and
  Figure 1M for 5K, so the method behind both numbers is in this repository even though those two
  panels have no script of their own.
- **The first steps of the stem-loop prediction pipeline**, which build the master table of CNGG(N)
  sites and fold them with EternaFold. Those steps are a co-author's and are not part of this
  repository; the scripts under `figures/*/*/server/` import that module, and their headers state
  what it returns. The resulting motif calls are Table S6 of the paper.
- **Instrument software.** AxIS, CFX Maestro, SynBot, Fiji and GraphPad Prism are obtained from
  their vendors.

## Citation

Please cite the paper. This repository is referenced from its key resources table.

## Licence

MIT, see [LICENSE](LICENSE).
