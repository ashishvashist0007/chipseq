# chipseq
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

4. Download the JASPAR MEME-format file (see Data).

## Data

Input files are not in this repository. Put them in `data/` at the repository root.

| File | Used by | Source |
|---|---|---|
| `factor1-chipseq.hg38.bam`, `factor2-chipseq.hg38.bam` | Tasks 1, 2 | https://jclab.cruk.cam.ac.uk/share/Task/ |
| `input.hg38.bam` | Task 2 | https://jclab.cruk.cam.ac.uk/share/Task/ |
| `klm1_factor_chip.hg38.bed` | Task 3 | https://jclab.cruk.cam.ac.uk/share/Task/ |
| `factorXsites-gained.hg38.bed` | Task 4 | https://jclab.cruk.cam.ac.uk/share/Task/ |
| `differential.upset.hg38.txt`, `differential.dwnset.hg38.txt`, `constantset.hg38.txt` | Task 4 | https://jclab.cruk.cam.ac.uk/share/Task/ |
| `gencode.v49.annotation.gtf` | Task 4 | GENCODE release 49 (hg38) |
| JASPAR CORE vertebrates, non-redundant, MEME format | Task 3 (MEME-ChIP `-db`) | https://jaspar.elixir.no/downloads |
| hg38 genome (HOMER `hg38` or UCSC `hg38.fa`) | Task 3 | `configureHomer.pl -install hg38`, or https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/ |

## Running

Run each step from the repository root. Scripts that have absolute paths from the author's computer need those paths changed first (see Known issues).

```bash
# Task 1: coverage and QC, then genome-wide plots
bash task1_cpmplete.sh
Rscript task1.r

# Task 2: MACS3 peak calling, then figures
bash task2peak_calling.sh
Rscript task2_chipseq_figures_fixed.R

# Task 3: HOMER known and de novo motifs
bash task3_homer_motif_analysis.sh data/klm1_factor_chip.hg38.bed

# Task 3: MEME-ChIP (choose one)
bash run_task3_from_bed_fixed.sh [hg38.fa] results/task3
bash task3_memechip.sh

# Task 4: gained sites near gene TSSs
python3 task4_analysis.py
```

`task4_analysis.py` reads its inputs from the current directory, not from `data/`. Run it from a folder that holds the gained-sites BED, the three gene lists and the GTF, or change `BASE` in the script.

## Outputs

| Task | Main outputs |
|---|---|
| 1 | `results/task1/`: `*_CPM.bw`, flagstat/idxstats/stats files, `task1_QC_summary.csv`, `software_versions.txt`, multiBamSummary counts. `figures/task1/`: coverage distribution, Spearman and Pearson heatmaps. Karyoplot script: `figures/task1/factor1_karyoplot.png`, `factor2_karyoplot.png`, `factor_comparison_karyoplot.png`, `coverage_signal_summary.csv` |
| 2 | `rerun_task2/` (paths set in the script): `peaks/`, `qc/`, `frip/`, `logs/`, `task2_summary.csv`. Figure script: `results/task2/figures/` and `results/task2/tables/` |
| 3 | HOMER: `results/task3/qc/known_motifs_top20.tsv`, `results/task3/motifs/homer_results/knownResults.html` and `homerResults.html`. MEME-ChIP: `meme-chip.html` and `combined.meme` in the MEME-ChIP output folder |
| 4 | `results/Task4_cumulative_TSS_proximity.png` and `.pdf`, `gene_TSS_distances.tsv`, `random_permutation_summary.tsv` |

## Software

Versions pinned in `environment.yml`: samtools 1.25, deepTools 3.5.6, MACS3 3.0.4. The other packages resolve to the latest compatible versions. For reproducibility, export the exact environment after installing:

```bash
conda env export --from-history > environment.lock.yml
```

## Known issues

- **Absolute paths from the author's computer.** `task1_cpmplete.sh`, `task2peak_calling.sh`, `task3_memechip.sh` and `task1.r` use paths under `/Users/…` or `~/Desktop/…`. Change them to repository-relative paths such as `data/` and `results/` before running.
- **Task 2 peak location.** `task2peak_calling.sh` writes peaks to `rerun_task2/peaks/`, but `task2_chipseq_figures_fixed.R` reads `results/task2/peaks/`. Copy or link the `*_peaks.narrowPeak` files, or change one of the paths.
- **Task 2 FRiP denominators.** The shell script counts alignment records. The R script counts first mates for paired-end data. The two agree for single-end data. The Task 1 flagstat tables show zero properly paired reads, which suggests single-end data, but confirm this for your files.
- **Missing R packages in `environment.yml`.** `task2_chipseq_figures_fixed.R` uses ggplot2, dplyr, readr, tidyr, scales, GenomicAlignments, Rsamtools, ChIPseeker, org.Hs.eg.db and TxDb.Hsapiens.UCSC.hg38.knownGene. Add them to the environment file, or rely on the script's own installer on first run.
- **MEME-ChIP has no motif database by default.** `task3_memechip.sh` sets `MOTIF_DB=""`, so Tomtom cannot name matching TFs. Set `MOTIF_DB` to a JASPAR MEME file.
- **JASPAR release.** `run_task3_from_bed_fixed.sh` downloads JASPAR 2024, and `environment.yml` also refers to 2024. Use one release throughout and state it in the report.
- **Window sizes differ.** HOMER uses 200 bp windows. The MEME-ChIP scripts use 500 bp windows. Earlier plans used 100 bp. Use one window size across tools, or state the difference.
- **Task 4 design.** The brief asks for a plot similar to Figure 6d of the paper (binding density correlation). `task4_analysis.py` makes cumulative TSS-proximity curves instead. Its random background is every other GTF gene, which the script comments describe as an approximation. Compare the design with Figure 6d before presenting it as a replica.
- **Untested steps.** The karyoplot script reads bigWigs with `import(..., as = "RleList")`, and this step has not been run in the target environment. The figure script's `summarizeOverlaps` call on full BAM files can be slow.
- **ENCODE blacklist not applied.** `environment.yml` notes that it is recommended but not yet used.

## Which upload is which

The scripts were uploaded under hash-prefixed names. This table maps them to the repository layout above.

| Uploaded file | Repository path | Status |
|---|---|---|
| `332f2cba-task1.sh` | `task1.sh` (basic version) | Superseded by `758a40c0`. Its bigWig names do not match the karyoplot script |
| `758a40c0-task1_cpmplete.sh` | `task1_cpmplete.sh` | Use. Its bigWig names match the karyoplot script |
| `90f6b3c5-task1.r` | `task1.r` | Use. Original version; it loads full GRanges and is slow. See AI assistance for the faster, untested version |
| `15708cef-task2peak_calling.sh` | `task2peak_calling.sh` | Use. Fix paths (see Known issues) |
| `196bf783-task2_chipseq_figures.R` | — | Superseded by `df905f87`. Its file paths are broken |
| `df905f87-task2_chipseq_figures_fixed.R` | `task2_chipseq_figures_fixed.R` | Use |
| `f9c2ff90-task3_motif_analysis.sh` | `task3_homer_motif_analysis.sh` | Use. Latest HOMER version |
| `1b5b9527-task3_homer_motif_analysis.sh` | — | Superseded by `f9c2ff90` |
| `1e6ec312-run_task3_from_bed_fixed.sh` | `run_task3_from_bed_fixed.sh` | Use for MEME-ChIP. Downloads the BED, hg38 and JASPAR 2024 if missing. Its header says `run_task3_from_bed.sh` |
| `c6156915-task3_memechip.sh` | `task3_memechip.sh` | Alternative to the above. Set `MOTIF_DB` and fix paths |
| `2ef93eb2-task4_analysis.py` | `task4_analysis.py` | Use. See the Task 4 note above |
| `7549c2c1-environment.yml` | `environment.yml` | Use. Add the missing R packages |
| *(not uploaded)* `install_dependencies.sh` | `install_dependencies.sh` | Add. Required by the HOMER script |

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
