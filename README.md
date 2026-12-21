# ChIP-seq transcription factor analysis (Tasks 1–4)

Analysis scripts for a transcription factor (TF) ChIP-seq assessment on the hg38 genome.

| Task | What it does | Main tools |
|---|---|---|
| 1 | Coverage: CPM bigWig tracks, QC, correlation, genome-wide plots | samtools, deepTools, karyoploteR |
| 2 | Peak calling with input control, peak QC, FRiP, figures | MACS3, samtools, bedtools, R (ChIPseeker) |
| 3 | Motif discovery and enrichment, TF identification | HOMER, MEME-ChIP (STREME, Tomtom, CentriMo) |
| 4 | Gained binding sites near gene TSSs, grouped by expression change | bedtools, Python |

## Repository layout

```
README.md
environment.yml
install_dependencies.sh
task1_cpmplete.sh
task1.r
task2peak_calling.sh
task2_chipseq_figures_fixed.R
task3_homer_motif_analysis.sh
task3_memechip.sh
run_task3_from_bed_fixed.sh
task4_analysis.py
```

All scripts sit in the repository root. `task3_homer_motif_analysis.sh` calls `install_dependencies.sh`, so keep both together.

## Setup

1. Create the conda environment and activate it:

   ```bash
   conda env create -f environment.yml
   conda activate chipseq-analysis
   ```

2. Install the R packages used by `task2_chipseq_figures_fixed.R` that `environment.yml` does not list (see Known issues). The script also installs missing packages on its first run.

3. Install the HOMER hg38 genome (several GB):

   ```bash
   bash install_dependencies.sh --install
   ```

   Or run HOMER's installer directly: `perl <HOMER>/configureHomer.pl -install hg38`.

4. Download the JASPAR MEME-format file (see Public repositories).

## Public repositories

The input files for each task come with the assessment brief and are not listed here. The public repositories for the study and its reference resources are:

- **Study paper:** [Transcription factor switching drives subtype-specific pancreatic cancer (Nature Genetics, 2025)](https://doi.org/10.1038/s41588-025-02389-7)
- **Sequencing data (ChIP-seq, ATAC-seq, RNA-seq, HiChIP):** [GEO accession GSE245734](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245734)
- **Study code:** [GitHub, igorchern/jclabcode](https://github.com/igorchern/jclabcode)
- **Study code archive:** [Zenodo, 10.5281/zenodo.16925967](https://doi.org/10.5281/zenodo.16925967)
- **JASPAR 2026 CORE vertebrates, non-redundant (MEME format):** [JASPAR download](https://jaspar.elixir.no/download/data/2026/CORE/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt)
- **GENCODE annotation (hg38):** [GENCODE human releases](https://www.gencodegenes.org/human/)
- **hg38 genome (UCSC):** [hgdownload bigZips](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/)

The HOMER hg38 genome is installed with `configureHomer.pl` (see Setup).

## Running

Run each step from the repository root. Scripts that have absolute paths from the author's computer need those paths changed first (see Known issues).

```bash
# Task 1: coverage and QC, then genome-wide plots
bash task1_cpmplete.sh
Rscript task1.r

# Task 2: MACS3 peak calling, then figures
bash task2peak_calling.sh
Rscript task2_chipseq_figures_fixed.R

# Task 3: HOMER known and de novo motifs (argument: peak BED file)
bash task3_homer_motif_analysis.sh <peak BED file>

# Task 3: MEME-ChIP (choose one)
bash run_task3_from_bed_fixed.sh [hg38.fa] <output folder>
bash task3_memechip.sh

# Task 4: gained sites near gene TSSs
python3 task4_analysis.py
```

`task4_analysis.py` reads its inputs from the folder you run it from. Run it from the folder that holds the gained-sites BED, the three gene lists and the GTF, or change `BASE` in the script.

## Outputs

| Task | Main outputs |
|---|---|
| 1 | CPM-normalised coverage tracks (bigWig), QC summary table, correlation heatmaps, karyoplots and a coverage summary table |
| 2 | Peak files (narrowPeak), FRiP and QC summary table, figures from the R script |
| 3 | HOMER known-motif table (top 20) and HTML reports; MEME-ChIP HTML report and combined motif file |
| 4 | Cumulative TSS-proximity plot (PNG and PDF), gene distance table and permutation summary |

## Software

Versions pinned in `environment.yml`: samtools 1.25, deepTools 3.5.6, MACS3 3.0.4. The other packages resolve to the latest compatible versions. For reproducibility, export the exact environment after installing:

```bash
conda env export --from-history > environment.lock.yml
```

## Known issues

- **Hard-coded folders.** `task1_cpmplete.sh`, `task2peak_calling.sh`, `task3_memechip.sh` and `task1.r` use folders from the author's computer (macOS home folders). Change them to relative folders such as a data folder and a results folder before running.
- **Task 2 peak folder.** The peak-calling script and the figure script use different peak folders. Copy or link the narrowPeak files, or change one of the folder settings.
- **Task 2 FRiP denominators.** The shell script counts alignment records. The R script counts first mates for paired-end data. The two agree for single-end data. The Task 1 flagstat tables show zero properly paired reads, which suggests single-end data, but confirm this for your files.
- **Missing R packages in `environment.yml`.** `task2_chipseq_figures_fixed.R` uses ggplot2, dplyr, readr, tidyr, scales, GenomicAlignments, Rsamtools, ChIPseeker, org.Hs.eg.db and TxDb.Hsapiens.UCSC.hg38.knownGene. Add them to the environment file, or rely on the script's own installer on first run.
- **MEME-ChIP has no motif database by default.** `task3_memechip.sh` sets `MOTIF_DB=""`, so Tomtom cannot name matching TFs. Set `MOTIF_DB` to a JASPAR MEME file.
- **JASPAR release.** `run_task3_from_bed_fixed.sh` downloads JASPAR 2024, and `environment.yml` also refers to 2024. Use one release throughout and state it in the report.
- **Window sizes differ.** HOMER uses 200 bp windows. The MEME-ChIP scripts use 500 bp windows. Earlier plans used 100 bp. Use one window size across tools, or state the difference.
- **Task 4 design.** The brief asks for a plot similar to Figure 6d of the paper (binding density correlation). `task4_analysis.py` makes cumulative TSS-proximity curves instead. Its random background is every other GTF gene, which the script comments describe as an approximation. Compare the design with Figure 6d before presenting it as a replica.
- **Untested steps.** The karyoplot script reads bigWigs with `import(..., as = "RleList")`, and this step has not been run in the target environment. The figure script's `summarizeOverlaps` call on full BAM files can be slow.
- **ENCODE blacklist not applied.** `environment.yml` notes that it is recommended but not yet used.
- **Superseded scripts.** `task1.sh` has bigWig names that do not match the karyoplot script. `task2_chipseq_figures.R` has broken file paths. `task3_motif_analysis.sh` appears to duplicate `task3_homer_motif_analysis.sh`. Check these and remove the old copies before publishing.

## AI assistance

The author used Claude and ChatGPT while developing these scripts. Claude wrote or revised the files below. Authorship of the other uploaded scripts is not recorded here.

| File | What Claude did | How it was checked |
|---|---|---|
| `install_dependencies.sh` | Wrote it | Run against stub inputs in a sandbox. Not run on real data |
| `task3_homer_motif_analysis.sh` | Wrote it, then revised it after the author's test runs. Added BED validation, a dependency check and clearer error messages | Run against stub inputs in a sandbox (9 valid, 2 rejected, 7 kept). The author then ran HOMER on the real data |
| `task1_karyoplot_fast.R` (not in the repository layout yet) | Wrote a faster version of the karyoplot script that reads bigWigs as RleList | Not run. R was not available in the sandbox |
| `README.md` | Wrote it | Not applicable |

Check each AI-assisted file yourself before relying on it. The R script in particular is untested.

## Author and license

Author: [name]. No license file yet. Add a `LICENSE` file before publishing.
