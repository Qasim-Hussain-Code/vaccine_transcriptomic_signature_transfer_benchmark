# Vaccine transcriptomic signature transfer benchmark

## Overview

Blood transcriptomic signatures can pick out the strong antibody responders to an influenza vaccine inside the cohort they were built in. Here I ask whether such signatures still work when they are moved, without any retraining, to other cohorts and to other vaccines. Each signature is trained on one influenza cohort and then frozen. It is scored on three other influenza cohorts, which serve as positive controls, and on two heterologous vaccines that have public blood transcriptomes and an antibody titer for every person: the live attenuated yellow fever vaccine YF-17D and the BNT162b2 mRNA vaccine against SARS-CoV-2.

I test two kinds of signal separately. The first is the expression before vaccination (day 0). The second is the early response, the change from day 0 to day 1, 3 or 7. From each I build three models: a ridge logistic regression on scores of the blood transcription modules (BTM) of Li et al., the same on the 50 MSigDB Hallmark pathways, and an elastic net on single genes. The scaling, the gene filter, the module scores and the penalty all come from the source cohort, so nothing about a target is used before it is scored.

Every score sits next to five controls: a clinical model of age, sex and baseline titer fitted inside each target, the influenza to influenza transfer, 1,000 label permutations per target, 100 sets of random gene modules with the same sizes as the curated ones, and a leakage audit that repeats the transfer after normalizing source and target together.

## Result

**No signature transferred, and the influenza to influenza positive control failed as well.** Across four regimes, twelve source and target pairs and three feature sets, none of the 36 frozen scores beat its label permutation null after Benjamini and Hochberg correction (smallest q 0.29). The 18 positive control scores, influenza to influenza, had a median AUROC of 0.43, and 13 of them were below 0.5. Because the pipeline could not carry a signature from one influenza cohort to another, the heterologous scores below are no evidence that influenza biology carries over to yellow fever or to BNT162b2, and I read them as noise around chance.

| regime | target | n (high) | BTM modules | Hallmark pathways | gene level | clinical model |
| --- | --- | --- | --- | --- | --- | --- |
| Day 0 | Influenza Emory 2008 | 28 (14) | 0.46 (0.24 to 0.68) | 0.54 (0.31 to 0.75) | 0.38 (0.17 to 0.59) | 0.44 (0.21 to 0.68) |
| Day 0 | Influenza Yale 2010 | 19 (10) | 0.13 (0.00 to 0.36) | 0.46 (0.19 to 0.73) | 0.21 (0.03 to 0.44) | 0.53 (0.27 to 0.80) |
| Day 0 | Influenza Yale 2011 | 38 (14) | 0.44 (0.25 to 0.63) | 0.46 (0.27 to 0.64) | 0.51 (0.33 to 0.70) | 0.38 (0.19 to 0.62) |
| Day 0 | Yellow fever YF-17D | 25 (10) | 0.78 (0.58 to 0.95) | 0.69 (0.47 to 0.88) | 0.57 (0.35 to 0.81) | no covariates |
| Day 0 | SARS-CoV-2 BNT162b2 | 30 (14) | 0.32 (0.14 to 0.53) | 0.44 (0.24 to 0.66) | 0.43 (0.23 to 0.64) | 0.64 (0.43 to 0.85) |
| Day 1 | SARS-CoV-2 BNT162b2 | 26 (10) | 0.37 (0.17 to 0.60) | 0.39 (0.17 to 0.62) | 0.50 (0.50 to 0.50) | 0.64 (0.42 to 0.84) |
| Day 3 | Yellow fever YF-17D | 25 (10) | 0.33 (0.12 to 0.56) | 0.36 (0.15 to 0.61) | 0.37 (0.15 to 0.61) | no covariates |
| Day 7 | Influenza Emory 2008 | 26 (12) | 0.30 (0.11 to 0.51) | 0.30 (0.10 to 0.51) | 0.60 (0.37 to 0.82) | 0.55 (0.33 to 0.76) |
| Day 7 | Influenza Yale 2010 | 17 (10) | 0.41 (0.14 to 0.69) | 0.23 (0.03 to 0.50) | 0.31 (0.09 to 0.60) | 0.57 (0.26 to 0.90) |
| Day 7 | Influenza Yale 2011 | 38 (14) | 0.42 (0.23 to 0.61) | 0.55 (0.37 to 0.74) | 0.55 (0.36 to 0.74) | 0.38 (0.19 to 0.60) |
| Day 7 | Yellow fever YF-17D | 25 (10) | 0.69 (0.45 to 0.90) | 0.63 (0.37 to 0.85) | 0.46 (0.24 to 0.71) | no covariates |
| Day 7 | SARS-CoV-2 BNT162b2 | 28 (14) | 0.61 (0.39 to 0.82) | 0.50 (0.28 to 0.71) | 0.52 (0.29 to 0.76) | 0.64 (0.41 to 0.83) |

AUROC in the target with its 95% stratified bootstrap interval (2,000 resamples). The source is Influenza CHI 2009 for days 0, 1 and 7 and Influenza Emory 2008 for day 3, the only influenza cohort here sampled on that day. The clinical model is fitted inside the target by leave one out, so unlike the signatures it sees the target labels. Source: `results/transfer_performance.csv` and `results/clinical_comparison.csv`.

The source models were weak to begin with. Inside the source, with the penalty chosen again in every training fold, the nested cross validated AUROC ranged from 0.40 to 0.69 over the twelve regime and feature set combinations, while a leave one out model on age, sex and baseline titer reached 0.73 in CHI 2009 (0.71 on the day 7 subset). The day 1 gene level model kept no genes at all, so it gives everybody the same score and its AUROC is 0.5 by construction (`results/source_models.csv`).

Only two of the 36 scores had a permutation p below 0.05 before correction, and both came from the BTM model in the yellow fever cohort: 0.78 at day 0 (p 0.008, q 0.29) and 0.69 at day 7 (p 0.049, q 0.85). Random modules of the same sizes did nearly as well in that cohort. At day 0 they averaged 0.69 over 100 draws, and the curated BTMs sat at the 94th percentile (empirical p 0.069), so whatever the model picks up in yellow fever is not specific to the curated immune modules. In 14 of the 24 regime, collection and target combinations the curated modules scored below the mean of their random counterparts (`results/random_module_null.csv`).

No signature beat the clinical model of its target. The paired DeLong tests gave no difference after correction (smallest q 0.47), the signature AUROC was higher in 9 of the 27 comparisons, and adding the frozen score to the clinical covariates did not help after correction either (smallest q 0.18). The clinical models were weak in the targets as well, with leave one out AUROCs from 0.38 to 0.64, and the yellow fever records in GEO hold no age, sex or baseline titer (`results/clinical_comparison.csv`).

Normalizing source and target together did not inflate the transfer, but it did change it once the response label went into ComBat. With the cohort as the only batch term, pooled quantile normalization and ComBat moved the 36 scores by a median of -0.01 (from -0.26 to 0.31), and no change held up after correction (smallest DeLong q 0.15). With the response label kept as a covariate, which is how the target labels enter the target features, the median change was -0.10 (from -0.38 to 0.12), only 5 of the 36 scores went up, and 6 drops held up after correction (`results/leakage_audit.csv`). In these data the leak did not flatter the transfer. It pushed scores further below chance, and it shows that once target labels are used in the normalization the AUROC depends on them.

Almost no module kept its direction from source to target. Of the 10 BTMs and 5 Hallmark sets with the largest weights in the day 0 and day 7 source models, one, the BTM Wnt signaling pathway (M206) at day 7, had the sign of its source weight in all five targets, and none did at day 0. Over all 331 BTMs, the Spearman correlation between the module effects in the source and in a target ranged from -0.49 to 0.29 at day 0 and from -0.27 to -0.04 at day 7 (`results/module_concordance.csv`). The plasma cell and B cell module M156.0 shows the pattern at day 7: its effect (2 x AUROC - 1) was 0.60 in CHI 2009 and 0.33 in Emory 2008, but 0.05 in Yale 2011, -0.43 in Yale 2010, -0.26 in BNT162b2 and -0.57 in yellow fever (`results/module_associations.csv`).

**The frozen scores scatter around 0.5 in every regime, and every interval of the clinical models of the targets includes 0.5 as well.**

![transfer forest plot](figures/fig1_transfer_forest.png)

**Observed scores fall inside the spread of the two null distributions, and the influenza positive controls sit lowest.**

![positive and negative controls](figures/fig2_controls.png)

**Pooling source and target barely moves the scores until the response label enters ComBat, and then most of them drop.**

![leakage audit](figures/fig3_leakage_audit.png)

**The modules with the largest source weights change direction from cohort to cohort.**

![module conservation](figures/fig4_module_conservation.png)

## Data

All expression data and most of the antibody data come from the GEO records themselves. The exception is the BNT162b2 cohort, whose neutralizing titers are in the Source Data of Fig. 1b of the paper and are joined to GEO by the participant codes (PID2000 and so on), which match in both. I checked every accession, sample count and label count below against GEO on 30 November 2026, and `scripts/02_prepare_cohorts.py` checks them again against `config/cohorts.yaml` on every run.

| cohort | GEO | vaccine | platform | tissue | days used | labelled subjects (high, low) | response value | clinical covariates |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Influenza CHI 2009 (source) | GSE47353 | 2009 pandemic H1N1 and 2009-2010 TIV | Affymetrix Human Gene 1.0 ST (GPL6244) | PBMC | 0, 1, 7 | 54 (26, 28) | largest log2 fold change of the microneutralization titer, day 70 over day 0, over four strains | age, sex, baseline titer |
| Influenza Emory 2008 | GSE29619, 2008 TIV samples of GPL13158 | 2008-2009 TIV | Affymetrix HT HG-U133+ PM (GPL13158) | PBMC | 0, 3, 7 | 28 (14, 14) | largest log2 fold change of the HAI titer, day 28 over day 0, over three strains | baseline titer |
| Influenza Emory 2007 | GSE29619, GPL570 | 2007-2008 TIV | Affymetrix HG-U133 Plus 2.0 (GPL570) | PBMC | 0, 3, 7 | 9 (4, 5), too few to score | as Emory 2008 | baseline titer |
| Influenza Yale 2010 | GSE59635 | 2010-2011 TIV | Illumina HumanHT-12 V4 (GPL10558) | PBMC | 0, 7 | 19 (10, 9) | responder group of the authors | older age group |
| Influenza Yale 2011 | GSE59654 | 2011-2012 TIV | Illumina HumanHT-12 V4 (GPL10558) | PBMC | 0, 7 | 38 (14, 24) | responder group of the authors | older age group |
| Yellow fever YF-17D | GSE13485 | YF-17D | Affymetrix HG-U133 Plus 2.0 with a UniGene CDF (GPL7567) | PBMC | 0, 3, 7 | 25 (10, 15) | neutralizing titer on day 60, split inside each of the two trials | none in GEO |
| SARS-CoV-2 BNT162b2 | GSE169159 | BNT162b2, two doses 21 days apart | RNA-seq counts (GPL15520) | whole blood | 0, 1 (day 1 or 2), 7 | 31 (15, 16) | live virus neutralizing titer (FRNT) on day 42 | age, sex |

A subject is a high responder when the response value is strictly above the median of its cohort, and a low responder otherwise. Titers reported as "<x" are set to half of x. The Yale cohorts are the exception: GEO holds no titers for them, only the groups the authors chose, strong responders with a fourfold or larger HAI rise for at least two of three strains and non-responders below fourfold for all three. In the yellow fever cohort the two trials sit on different titer ranges (20 to 320 in trial 1 with 15 subjects, 160 to 1280 in trial 2 with 10), so the median split is made inside each trial. Every BNT162b2 participant was at the detection limit on day 0, so the baseline titer drops out of the clinical model there.

Probes are mapped to current NCBI gene ids through the GEO annotation of each platform, or for the yellow fever array through the last UniGene to gene table NCBI kept. Probes that hit more than one gene are left out, and a gene is the mean of its probes inside each sample. RNA-seq counts become log2 counts per million. The 11,256 genes measured in all six cohorts that take part form the universe, and 331 of the 346 BTMs and all 50 Hallmark sets keep at least five genes in it (`results/gene_universe.csv`, `results/gene_set_coverage.csv`). Inside each sample the genes are ranked and the ranks turned into normal scores, and a module score is the mean of the scores of its genes. No sample was dropped by the quality check on the correlation with the median profile of its cohort, and 544 of the 899 samples of the seven cohorts are used. Most of the others are on days no regime needs or come from people without a label, and every one is listed with its reason (`results/samples.csv`, `results/exclusions.csv`).

Four of the ten candidate series were left out, and so were three parts of series that are used:

| GEO | samples | why it is not used |
| --- | --- | --- |
| GSE74817 | 621 | influenza TIV 2009 to 2011, no antibody titers or responder labels in the GEO sample records |
| GSE13699 | 142 | yellow fever whole blood and an in vitro model, no neutralizing titers in GEO |
| GSE190001 | 439 | SARS-CoV-2 mRNA, the antibody data of the paper use participant codes (PZB, MDA) that do not match the GEO codes (CVX), and no key between them is published |
| GSE201533 | 161 | ChAdOx1 prime with a ChAdOx1 or BNT162b2 second dose, no antibody values per participant in GEO or in the supplementary tables |
| GSE29619, GPL13158, 2008 LAIV | 83 | live attenuated intranasal vaccine, 4 of 28 seroconverted |
| GSE29619, GPL3921 | 84 | sorted B cells, monocytes and dendritic cells, not PBMC or whole blood |
| GSE13486, GPL7566 | 10 | in vitro stimulation of PBMC with YF-17D |

Inside the cohorts that are used, 9 CHI subjects have no day 0 or day 70 titer, 1 Yale 2011 subject is in a group (BadR) the paper does not define, 1 BNT162b2 participant has no day 42 titer, and 4 BNT162b2 samples failed the quality control of the authors. Three BNT162b2 participants have a sample on day 1 and another on day 2, and their day 1 sample is the one used. Emory 2007 (9 subjects, 4 high) and the yellow fever day 1 samples (6 subjects) have fewer than five subjects in one class and are not scored.

## Directory structure

```
vaccine_transcriptomic_signature_transfer_benchmark/
  run_all.sh                    runs every stage in order and skips the finished ones
  config/
    cohorts.yaml                cohorts, outcome definitions, expected counts, candidates left out
    analysis.yaml               seed, regimes and their sources, model grids, control settings
    sources.tsv                 every downloaded file with its URL and licence
    environment.yml             conda environment with the versions used here
  scripts/
    00_check_environment.py     python, packages, RAM and disk
    01_download_data.py         downloads config/sources.tsv into data/download/
    02_prepare_cohorts.py       GEO files, probes to genes, labels, sample quality check, count checks
    03_build_features.py        gene universe, gene sets, rank normal and module scores per regime
    04_transfer_benchmark.py    source models, frozen scores, permutation null, clinical comparison
    05_random_module_null.py    100 draws of random modules of matched sizes
    06_leakage_audit.py         pooled quantile normalization and ComBat against the frozen transfer
    07_module_conservation.py   module effects in every cohort and their agreement with the source
    08_figures.py               the four figures
    lib_bench.py                shared functions (GEO files, gene ids, scores, models, metrics, ComBat, DeLong)
    lib_common.sh               stage runner used by run_all.sh
    lib_measure.py              time and peak memory of each stage
  data/                         downloads and files in between, not tracked (see data/README.md)
  results/                      summary tables
  figures/                      the four figures as 300 dpi PNG
  logs/                         time and memory per stage, package versions, this machine
```

## Requirements

- bash (Linux, macOS, or Git Bash on Windows) and Python 3.10 or newer with numpy, pandas, scipy, scikit-learn, matplotlib, pyyaml, requests, openpyxl, pyarrow and psutil. `config/environment.yml` pins the versions I used (Python 3.13.11, scikit-learn 1.7.1, the full list is in `logs/versions.tsv`).
- An internet connection for stage 01, which downloads 17 files, 174 MB in all (`results/data_provenance.csv`).
- About 0.4 GB of disk for the data folder, which held 376 MB at the end of my run, and about 1.2 GB of memory with four workers, the peak of stage 06 in `logs/summary.tsv`.

## Usage

```bash
git clone https://github.com/Qasim-Hussain-Code/vaccine_transcriptomic_signature_transfer_benchmark.git
cd vaccine_transcriptomic_signature_transfer_benchmark
conda env create -f config/environment.yml
conda activate vtsb
bash run_all.sh --jobs 4
```

On my laptop (16 logical CPUs, 15.6 GB of RAM) the run took 50 minutes with four workers once the data were on disk. Stage 04 took 21 minutes and stage 06 took 22, and every other stage less than 4 (`logs/summary.tsv`). The download itself depends on the connection to NCBI. Mine was slow, single GEO files took up to 15 minutes and the 17 files about an hour of download time in all (`logs/01_download_data.first_run.tsv`). NCBI also answers 403 for a while when one computer asks too often, and stage 01 then waits and tries again.

A finished stage leaves a stamp in `logs/` and is skipped the next time, so a run can be stopped and started again. `bash run_all.sh --from 04` starts at a later stage, `--force` runs everything again, and `--data-dir` puts the downloads and the files in between on another disk. Every random step takes its seed from `config/analysis.yaml` and the name of the step. I ran the pipeline once with one worker and once with four, and the tables of stages 02 to 05 and 07 were the same byte for byte.

## Output

| file | what it holds |
| --- | --- |
| `results/cohort_manifest.csv` | the cohorts with their accessions, platforms, sample and subject counts and label counts |
| `results/samples.csv`, `results/exclusions.csv` | every GEO sample with the reason it is or is not used, and the counts per reason |
| `results/data_provenance.csv` | every downloaded file with its size, md5 and download date |
| `results/regime_cohorts.csv` | subjects per regime and cohort, and why a cohort is not scored |
| `results/transfer_performance.csv` | AUROC, AUPRC and Brier score with bootstrap intervals and the permutation null of every source and target pair |
| `results/clinical_comparison.csv` | the clinical model of each target, delta AUROC, delta AUPRC and delta Brier with intervals, DeLong tests, and the signature added to the clinical covariates |
| `results/source_models.csv` | penalty, number of features kept and nested cross validated AUROC of every source model |
| `results/random_module_null.csv` | curated modules against 100 random module sets of the same sizes |
| `results/leakage_audit.csv`, `results/leakage_audit_summary.csv` | frozen transfer against the two pooled normalizations |
| `results/module_weights.csv`, `results/module_associations.csv`, `results/module_concordance.csv`, `results/module_conservation.csv` | source weights and the effect of every module in every cohort |
| `figures/fig1_transfer_forest.png` to `figures/fig4_module_conservation.png` | the four figures above |
| `logs/summary.tsv`, `logs/versions.tsv`, `logs/machine.tsv` | time and peak memory per stage, package versions, this machine |
| `logs/01_download_data.first_run.tsv` | how long each file took to download the first time |

## Limitations

- The cohorts are small. The targets have 17 to 38 subjects and the sources 26 to 54, so the 95% intervals on the AUROCs are 0.36 to 0.54 wide and only large effects could have been found.
- The response is defined differently in every cohort: microneutralization on day 70 in CHI 2009, HAI on day 28 in the Emory cohorts, groups chosen by the authors in the Yale cohorts, neutralization on day 60 in yellow fever and live virus neutralization on day 42 in BNT162b2. A median split of a fold change also leaves the strong dependence of the fold change on the baseline titer inside the label.
- The CHI 2009 cohort received the pandemic H1N1 vaccine together with the seasonal one, and its titers were measured on day 70, not day 28.
- The platforms differ (two Affymetrix designs, a custom UniGene CDF, Illumina beadchips and RNA-seq) and BNT162b2 was measured in whole blood while all other cohorts are PBMC. Rank normal scores inside each sample put the features on one scale, but they cannot undo differences in cell composition.
- The universe of 11,256 genes is set by the yellow fever array. Fifteen BTMs fall below five genes, among them the plasma cell and immunoglobulin module M156.1, because probes for immunoglobulin genes often hit more than one gene and are left out.
- Day 1 is only scored in BNT162b2, where the sample is from day 1 or day 2, and day 3 only in yellow fever, with Emory 2008 (26 subjects) as its source. There is no influenza positive control for either day.
- The clinical comparison is fitted inside each target by leave one out. A leave one out AUROC of a weak model can fall below 0.5 by construction, which is likely why the age group model of Yale 2011 scores 0.38, and the yellow fever cohort has no covariates at all.
- One source cohort, one model family per feature set and one penalty grid were used. Other sources, models or outcome definitions may behave differently.

## Citation

If you use this benchmark, please cite the repository:

> Hussain Q. Vaccine transcriptomic signature transfer benchmark. GitHub, 2026. <https://github.com/Qasim-Hussain-Code/vaccine_transcriptomic_signature_transfer_benchmark>

and the studies that made the data public:

- Tsang JS, Schwartzberg PL, Kotliarov Y, et al. Global analyses of human immune variation reveal baseline predictors of postvaccination responses. Cell 2014;157(2):499-513. [doi:10.1016/j.cell.2014.03.031](https://doi.org/10.1016/j.cell.2014.03.031) (GSE47353)
- Nakaya HI, Wrammert J, Lee EK, et al. Systems biology of vaccination for seasonal influenza in humans. Nat Immunol 2011;12(8):786-795. [doi:10.1038/ni.2067](https://doi.org/10.1038/ni.2067) (GSE29619)
- Thakar J, Mohanty S, West AP, et al. Aging-dependent alterations in gene expression and a mitochondrial signature of responsiveness to human influenza vaccination. Aging 2015;7(1):38-52. [doi:10.18632/aging.100720](https://doi.org/10.18632/aging.100720) (GSE59635, GSE59654)
- Querec TD, Akondy RS, Lee EK, et al. Systems biology approach predicts immunogenicity of the yellow fever vaccine in humans. Nat Immunol 2009;10(1):116-125. [doi:10.1038/ni.1688](https://doi.org/10.1038/ni.1688) (GSE13485)
- Arunachalam PS, Scott MKD, Hagan T, et al. Systems vaccinology of the BNT162b2 mRNA vaccine in humans. Nature 2021;596(7872):410-416. [doi:10.1038/s41586-021-03791-x](https://doi.org/10.1038/s41586-021-03791-x) (GSE169159 and the Source Data of Fig. 1b)

Gene sets and methods:

- Li S, Rouphael N, Duraisingham S, et al. Molecular signatures of antibody responses derived from a systems biology study of five human vaccines. Nat Immunol 2014;15(2):195-204. [doi:10.1038/ni.2789](https://doi.org/10.1038/ni.2789) (blood transcription modules)
- Liberzon A, Birger C, Thorvaldsdottir H, et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Syst 2015;1(6):417-425. [doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004)
- Johnson WE, Li C, Rabinovic A. Adjusting batch effects in microarray expression data using empirical Bayes methods. Biostatistics 2007;8(1):118-127. [doi:10.1093/biostatistics/kxj037](https://doi.org/10.1093/biostatistics/kxj037) (ComBat)
- DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach. Biometrics 1988;44(3):837-845.

## Licence

The code is released under the MIT licence (see `LICENSE`). The data are not part of this repository and keep their own terms: GEO and NCBI records carry no NCBI restrictions, the BTM definitions are MIT licensed, the MSigDB Hallmark sets are CC BY 4.0, and the BNT162b2 titers are the Source Data of the Nature paper, which stage 01 downloads from the publisher and which are not copied into `results/`.
