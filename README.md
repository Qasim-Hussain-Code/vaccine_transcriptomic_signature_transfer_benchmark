# Vaccine transcriptomic signature transfer benchmark

## Overview

Blood transcriptomic signatures can pick out the strong antibody responders to an influenza vaccine inside the cohort they were built in. Here I ask whether such signatures still work when they are moved, without any retraining, to other cohorts and to other vaccines. Each signature is trained on one influenza cohort and then frozen. It is scored on three other influenza cohorts, which serve as positive controls, and on two heterologous vaccines that have public blood transcriptomes and an antibody titer for every person: the live attenuated yellow fever vaccine YF-17D and the BNT162b2 mRNA vaccine against SARS-CoV-2.

I test two kinds of signal separately. The first is the expression before vaccination (day 0). The second is the early response, the change from day 0 to day 1, 3 or 7. From each I build three models: a ridge logistic regression on scores of the blood transcription modules (BTM) of Li et al., the same on the 50 MSigDB Hallmark pathways, and an elastic net on single genes. The scaling, the gene filter, the module scores and the penalty all come from the source cohort, so nothing about a target is used before it is scored.

Every score sits next to five controls: a clinical model of age, sex and baseline titer fitted inside each target, the influenza to influenza transfer, 1,000 label permutations per target, 100 sets of random gene modules with the same sizes as the curated ones, and a leakage audit that repeats the transfer after normalizing source and target together.

To tell a transfer that is not there from one that these cohorts could not have shown, I also work out how large an AUROC each target could have detected, average the scores over the targets of one kind, test how much the modules relate to the response inside each cohort and whether their direction carries over to the targets, score the single strongest module of the source on its own, and repeat the transfer with labels corrected for the baseline titer. To see whether the influenza to influenza transfer depends on the choice of source, each influenza cohort with enough people also takes a turn as the source at day 0 and day 7.

## Result

**No signature transferred, and the influenza to influenza positive control failed as well.** Across four regimes, twelve source and target pairs and three feature sets, none of the 36 frozen scores beat its label permutation null after Benjamini and Hochberg correction (smallest q 0.29). The 18 positive control scores, influenza to influenza, had a median AUROC of 0.43, and 13 of them were below 0.5. Because the pipeline could not carry a signature from one influenza cohort to another, the heterologous scores below are no evidence that influenza biology carries over to yellow fever or to BNT162b2, and I read them as noise around chance. Training on Emory 2008 or either Yale cohort instead of CHI 2009 did not rescue the positive control either, and the scores only leaned below 0.5 in the pairs that include CHI 2009. The cohorts were too small to show anything but a strong transfer, and inside each cohort, the source included, the modules related to the response hardly more than they did with shuffled labels, so there was little to carry over in the first place.

| regime | target | n (high) | BTM modules | Hallmark pathways | gene level | clinical model |
| --- | --- | --- | --- | --- | --- | --- |
| Day 0 | Influenza Emory 2008 | 28 (14) | 0.46 (0.24 to 0.68) | 0.54 (0.31 to 0.75) | 0.38 (0.17 to 0.59) | 0.53 (0.31 to 0.76) |
| Day 0 | Influenza Yale 2010 | 19 (10) | 0.13 (0.00 to 0.36) | 0.46 (0.19 to 0.73) | 0.21 (0.03 to 0.44) | 0.53 (0.27 to 0.80) |
| Day 0 | Influenza Yale 2011 | 38 (14) | 0.44 (0.25 to 0.63) | 0.46 (0.27 to 0.64) | 0.51 (0.33 to 0.70) | 0.38 (0.20 to 0.62) |
| Day 0 | Yellow fever YF-17D | 25 (10) | 0.78 (0.58 to 0.95) | 0.69 (0.47 to 0.88) | 0.57 (0.35 to 0.81) | no covariates |
| Day 0 | SARS-CoV-2 BNT162b2 | 30 (14) | 0.32 (0.14 to 0.53) | 0.44 (0.24 to 0.66) | 0.43 (0.23 to 0.64) | 0.68 (0.46 to 0.88) |
| Day 1 | SARS-CoV-2 BNT162b2 | 26 (10) | 0.37 (0.17 to 0.60) | 0.39 (0.17 to 0.62) | 0.50 (0.50 to 0.50) | 0.73 (0.52 to 0.91) |
| Day 3 | Yellow fever YF-17D | 25 (10) | 0.33 (0.12 to 0.56) | 0.36 (0.15 to 0.61) | 0.37 (0.15 to 0.61) | no covariates |
| Day 7 | Influenza Emory 2008 | 26 (12) | 0.30 (0.11 to 0.51) | 0.30 (0.10 to 0.51) | 0.60 (0.37 to 0.82) | 0.56 (0.33 to 0.77) |
| Day 7 | Influenza Yale 2010 | 17 (10) | 0.41 (0.14 to 0.69) | 0.23 (0.03 to 0.50) | 0.31 (0.09 to 0.60) | 0.57 (0.26 to 0.90) |
| Day 7 | Influenza Yale 2011 | 38 (14) | 0.42 (0.23 to 0.61) | 0.55 (0.37 to 0.74) | 0.55 (0.36 to 0.74) | 0.38 (0.20 to 0.60) |
| Day 7 | Yellow fever YF-17D | 25 (10) | 0.69 (0.45 to 0.90) | 0.63 (0.37 to 0.85) | 0.46 (0.24 to 0.71) | no covariates |
| Day 7 | SARS-CoV-2 BNT162b2 | 28 (14) | 0.61 (0.39 to 0.82) | 0.50 (0.28 to 0.71) | 0.52 (0.29 to 0.76) | 0.70 (0.48 to 0.88) |

AUROC in the target with its 95% stratified bootstrap interval (2,000 resamples). The source is Influenza CHI 2009 for days 0, 1 and 7 and Influenza Emory 2008 for day 3, the only influenza cohort here sampled on that day. The clinical model is fitted inside the target, and every person gets the mean of their predictions over 20 repeats of stratified 5 fold cross validation, so unlike the signatures it sees the target labels. Source: `results/transfer_performance.csv` and `results/clinical_comparison.csv`.

These cohorts could only have shown a strong transfer. With 17 to 38 people per target, a frozen score needed an AUROC of 0.66 to 0.76 for a one sided p of 0.05 in its target (the dashed marks in the forest plot below), and a true AUROC of 0.735 to 0.835 to reach p 0.05 with the 1,000 label permutations in 80% of cohorts of that size. To hold up after the correction over all 36 scores, not one of the 1,000 permutations may do as well as the observed score, and getting there in 80% of cohorts needed a true AUROC of 0.865 to 0.98 (`results/detectable_auroc.csv`). Only the BTM model at day 0 in yellow fever passed its dashed mark. A weaker transfer had less than an 80% chance of being seen.

Taken together, the influenza targets leaned below chance rather than above it. Averaged over the three influenza targets of a regime, the AUROC was below 0.5 in all six regime and feature set pools, from 0.35 to 0.49. For the BTM and gene level models at day 0 and the Hallmark model at day 7 the mean fell below the 2.5th percentile of the same mean over 20,000 label permutations (BTM at day 0: 0.35, 95% interval 0.23 to 0.46), but none of the twelve pooled tests held up after correction (smallest q 0.18). The two heterologous targets averaged 0.49 to 0.65, with the BTM model at day 7 highest (p 0.034 for a mean above 0.5, q 0.41, `results/pooled_transfer.csv`).

The source models were weak to begin with. Inside the source, with the penalty chosen again in every training fold and the folds drawn five times, the nested cross validated AUROC ranged from 0.38 to 0.70 over the twelve regime and feature set combinations, while the cross validated clinical model on age, sex and baseline titer reached 0.74 in CHI 2009 (0.73 on the day 7 subset), and 0.80 when fitted on all 54 people. The day 1 gene level model kept no genes at all, so it gives everybody the same score and its AUROC is 0.5 by construction (`results/source_models.csv`).

The positive control also failed with Emory 2008 or either Yale cohort as the source, so the failure does not hinge on CHI 2009, which got the pandemic H1N1 vaccine as well and had its titers measured on day 70. At day 0 and day 7 I trained the three models on each of the four influenza cohorts with enough people in turn and scored them, frozen, on the other three, with the seeds of stage 04, so the rows with CHI 2009 as the source are those of the table above. None of the 72 influenza to influenza scores held up after correction (every q 1.00), and one had a permutation p below 0.05 before correction, the Hallmark model of Emory 2008 at day 0 in CHI 2009 (0.64, p 0.044). Three gene level models, Emory 2008 at day 0 and day 7 and Yale 2011 at day 0, kept no genes and gave everybody the same score. The other 45 scores from the three new sources had a median AUROC of 0.47, and 27 of them were below 0.5. That lean comes from the pairs with CHI 2009. With CHI 2009 as the source or the target, 25 of 36 scores were below 0.5 (median 0.44), while among the other three cohorts 15 were below 0.5, 15 above and 6 exactly at 0.5 from the models without genes (median 0.50). Averaged over its three targets, no source came out above the 97.5th percentile of the same mean under 20,000 label permutations (smallest p 0.14 for a mean above 0.5), and the only means below the 2.5th percentile were three of the six with CHI 2009 as the source (`results/source_swap.csv`, `results/source_swap_sources.csv`).

The best models inside their own cohort did not transfer either. Yale 2010 gave nested cross validated AUROCs of 0.71 to 0.92, yet the means of these models over the other influenza cohorts were 0.42 to 0.54. The two Yale cohorts, from the same lab and platform with the same responder definition one season apart, showed no transfer beyond chance in either direction (0.30 to 0.69, smallest p 0.11). Their day 7 gene level models came closest, with 0.62 in Yale 2011 and 0.69 in Yale 2010, short of the 0.66 and 0.76 those targets needed for p 0.05 (`results/detectable_auroc.csv`). Two of the 8,200 elastic net fits inside the nested cross validation of the gene level models stopped at the limit of 5,000 iterations, and none of the fits that chose and trained the frozen models did (`results/source_swap_sources.csv`).

Only one of the 36 scores had a permutation p below 0.05 before correction, the BTM model in the yellow fever cohort at day 0 (0.78, p 0.008, q 0.29). The same model reached 0.69 at day 7 (p 0.055). Random modules of the same sizes did nearly as well in that cohort. At day 0 they averaged 0.69 over 100 draws, and the curated BTMs sat at the 94th percentile (empirical p 0.069), so whatever the model picks up in yellow fever is not specific to the curated immune modules. In 14 of the 24 regime, collection and target combinations the curated modules scored below the mean of their random counterparts (`results/random_module_null.csv`).

No signature beat the clinical model of its target. The paired DeLong tests gave no difference after correction (smallest q 0.25), the signature AUROC was higher in 8 of the 27 comparisons, and adding the frozen score to the clinical covariates, on the same folds, did not help after correction either (smallest q 0.094). These tests use the cross validated clinical model, and cross validation understates it. Its AUROCs in the targets ran from 0.38 to 0.73, while the same model fitted on everybody of the target, which flatters it a little instead, reached 0.60 to 0.80 (the open diamonds in the forest plot). The gap was largest in the Yale cohorts, whose only covariate is the older age group (0.38 against 0.62 in Yale 2011), so the comparison leans toward the signatures. The yellow fever records in GEO hold no age, sex or baseline titer (`results/clinical_comparison.csv`).

Normalizing source and target together did not inflate the transfer, but it did change it once the response label went into ComBat. With the cohort as the only batch term, pooled quantile normalization and ComBat moved the 36 scores by a median of -0.01 (from -0.23 to 0.31), and no change held up after the correction over the 36 scores of that arm (smallest DeLong q 0.22). With the response label kept as a covariate, which is how the target labels enter the target features, the median change was -0.10 (from -0.38 to 0.33), only 4 of the 36 scores went up, and 5 drops held up after correction, three of them in Yale 2011 (`results/leakage_audit.csv`). The pooled model of a pair is fitted with the same seed as its frozen model, so the two differ only in how the features were normalized. In these data the leak did not flatter the transfer. It pushed scores further below chance, down to 0.00 for the day 3 gene level model in yellow fever, and it shows that once target labels are used in the normalization the AUROC depends on them.

Inside each cohort, the modules related to the response hardly more than with shuffled labels. For every module I took its effect, 2 x AUROC - 1, inside the cohort. Neither the mean squared effect over all modules of a collection nor the largest single effect stood out from 1,000 shuffles of the labels of that cohort after correction, in any cohort or regime (smallest q 0.16, `results/module_signal.csv`). That includes the source CHI 2009, whose strongest module at day 7 was the plasma cell and B cell module M156.0 (effect 0.60, p 0.03 before correction).

The direction of the modules did not carry over either, though the data cannot tell much here. Of the 10 BTMs and 5 Hallmark sets with the largest weights in the day 0 and day 7 source models, one, the BTM Wnt signaling pathway (M206) at day 7, had the sign of its source effect in all five targets, and none did at day 0. Over all modules of a collection, the Spearman correlation between the effects in the source and in a target ranged from -0.52 to 0.36 at day 0 and from -0.27 to 0.01 at day 7. The modules share genes and move together, so shuffled target labels alone gave correlations with a standard deviation of 0.16 to 0.29, and no correlation held up after correction (smallest q 0.50, `results/module_concordance.csv`). M156.0 shows the pattern at day 7: its effect was 0.60 in CHI 2009 and 0.33 in Emory 2008, but 0.05 in Yale 2011, -0.43 in Yale 2010, -0.26 in BNT162b2 and -0.57 in yellow fever (`results/module_associations.csv`).

The simplest frozen signature did not transfer either. Scoring every target with the one module that had the largest effect in the source, and with the sign it had there, gave no score that held up after correction, and 7 of the 12 influenza scores were below 0.5 (`results/single_module_transfer.csv`). At day 7 that module is M156.0, which reached 0.67 in Emory 2008 (95% interval 0.41 to 0.87, p 0.07) but 0.53 in Yale 2011, 0.29 in Yale 2010, 0.37 in BNT162b2 and 0.21 in yellow fever.

Taking the baseline titer out of the label did not rescue the transfer. In CHI 2009 the response value fell by 0.63 for every unit of log2 baseline titer, and the label correlated with the baseline titer at -0.43. Correcting the response value for the baseline titer with a straight line inside each cohort and splitting at the median again changed 7 of 54 labels in CHI 2009 and 2 of 28 in Emory 2008, and the correlation in CHI 2009 dropped to -0.06. The models use the same seeds as before, so only the labels differ. The nested cross validated AUROC of the source models then ranged from 0.39 to 0.64, against 0.38 to 0.70 with the old labels, and it fell for all six day 0 and day 7 models. No frozen score held up after correction (smallest q 0.54), and 14 of the 18 influenza scores were still below 0.5 (`results/adjusted_labels.csv`, `results/label_sensitivity_sources.csv`, `results/label_sensitivity.csv`). The yellow fever and Yale labels could not be corrected this way, because GEO holds no baseline titer for the first and no titer at all for the second, and every BNT162b2 participant had the same baseline titer.

**Only one frozen score reaches the AUROC its target needed for a permutation p of 0.05 (dashed), and it does not hold up after correction.**

![transfer forest plot](figures/fig1_transfer_forest.png)

**The scores fall inside the spread of the two nulls, and averaged over the influenza targets of a regime the positive control sits below 0.5 in all six pools.**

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

```text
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
    07_module_conservation.py   module effects in every cohort, their agreement with the source, the single strongest module
    08_label_sensitivity.py     the frozen transfer again with labels corrected for the baseline titer
    09_power_and_pooling.py     the AUROC each target could have shown, and the targets of one kind taken together
    10_source_swap.py           each influenza cohort with enough people as the source in turn, scored on the others
    11_figures.py               the four figures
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
- An internet connection for stage 01, which downloads 17 files, 182 MB in all (`results/data_provenance.csv`).
- About 0.4 GB of disk for the data folder, which held 391 MB at the end of my run, and about 1.2 GB of memory with four workers, the peak of stage 06 in `logs/summary.tsv`, or 0.6 GB with one (`logs/summary.one_worker.tsv`).

## Usage

```bash
git clone https://github.com/Qasim-Hussain-Code/vaccine_transcriptomic_signature_transfer_benchmark.git
cd vaccine_transcriptomic_signature_transfer_benchmark
conda env create -f config/environment.yml
conda activate vtsb
bash run_all.sh --jobs 4
```

On my laptop (16 logical CPUs, 15.6 GB of RAM) the stages after the download took 79 minutes in all with four workers. Stage 10 took 31 minutes, stage 04 took 20, stage 08 took 19 and stage 06 took 7, and every other stage about a minute or less (`logs/summary.tsv`). With one worker, the default, they took 3 hours 9 minutes (`logs/summary.one_worker.tsv`). Most of stages 04, 08 and 10 is the nested cross validation of the gene level models. The download itself depends on the connection to NCBI. Mine was slow, single GEO files took up to 15 minutes and the 17 files about an hour of download time in all (`logs/01_download_data.first_run.tsv`). NCBI also answers 403 for a while when one computer asks too often, and stage 01 then waits and tries again.

A finished stage leaves a stamp in `logs/` and is skipped the next time, so a run can be stopped and started again. `bash run_all.sh --from 04` starts at a later stage, `--force` runs everything again, and `--data-dir` puts the downloads and the files in between on another disk. Every random step takes its seed from `config/analysis.yaml` and the name of the step. I ran stages 02 to 11 once with one worker and once with four, and every table, figure and file in between came out the same byte for byte.

## Output

| file | what it holds |
| --- | --- |
| `results/cohort_manifest.csv` | the cohorts with their accessions, platforms, sample and subject counts and label counts |
| `results/samples.csv`, `results/exclusions.csv` | every GEO sample with the reason it is or is not used, and the counts per reason |
| `results/data_provenance.csv` | every downloaded file with its size, md5 and download date |
| `results/regime_cohorts.csv` | subjects per regime and cohort, and why a cohort is not scored |
| `results/transfer_performance.csv` | AUROC, AUPRC and Brier score with bootstrap intervals and the permutation null of every source and target pair |
| `results/clinical_comparison.csv` | the clinical model of each target, cross validated and fitted on everybody, delta AUROC, delta AUPRC and delta Brier with intervals, DeLong tests, and the signature added to the clinical covariates |
| `results/source_models.csv` | penalty, number of features kept and nested cross validated AUROC of every source model, and the clinical model of the source, cross validated and fitted on everybody |
| `results/random_module_null.csv` | curated modules against 100 random module sets of the same sizes |
| `results/leakage_audit.csv`, `results/leakage_audit_summary.csv` | frozen transfer against the two pooled normalizations |
| `results/module_weights.csv`, `results/module_associations.csv`, `results/module_concordance.csv`, `results/module_conservation.csv` | source weights, the effect of every module in every cohort, and the agreement of the effects with the source against shuffled labels |
| `results/module_signal.csv` | how strongly the modules relate to the label inside each cohort, against shuffled labels |
| `results/single_module_transfer.csv` | the module with the largest effect in the source, scored frozen in every target |
| `results/adjusted_labels.csv`, `results/label_sensitivity.csv`, `results/label_sensitivity_sources.csv` | labels corrected for the baseline titer, and the source models and frozen scores with those labels |
| `results/detectable_auroc.csv` | the AUROC a frozen score needed in each target for a permutation p of 0.05, before and after the correction over all scores, and the true AUROC that gets there 80% of the time |
| `results/pooled_transfer.csv` | the mean AUROC over the influenza targets and over the heterologous targets of each regime, with bootstrap intervals and permutation tests |
| `results/source_swap.csv`, `results/source_swap_sources.csv` | each influenza cohort with enough people as the source at day 0 and day 7, its frozen scores in the other influenza cohorts, and per source the nested cross validated AUROC and the mean over its targets |
| `figures/fig1_transfer_forest.png` to `figures/fig4_module_conservation.png` | the four figures above |
| `logs/summary.tsv`, `logs/summary.one_worker.tsv`, `logs/versions.tsv`, `logs/machine.tsv` | time and peak memory per stage with four workers and with one, package versions, this machine |
| `logs/01_download_data.first_run.tsv` | how long each file took to download the first time |

## Limitations

- The cohorts are small. The targets have 17 to 38 subjects and the sources 26 to 54, so the 95% intervals of the frozen scores are 0.36 to 0.54 wide, leaving out the day 1 gene level model that gives everybody the same score. A frozen score needed a true AUROC of 0.735 to 0.835 to reach a permutation p of 0.05 in 80% of cohorts of these sizes, and 0.865 to 0.98 to hold up after the correction over all 36 scores, so only a strong transfer could have been found.
- The response is defined differently in every cohort: microneutralization on day 70 in CHI 2009, HAI on day 28 in the Emory cohorts, groups chosen by the authors in the Yale cohorts, neutralization on day 60 in yellow fever and live virus neutralization on day 42 in BNT162b2. A median split of a fold change also leaves the strong dependence of the fold change on the baseline titer inside the label. Correcting the response value for the baseline titer changed 7 of 54 labels in CHI 2009 and 2 of 28 in Emory 2008 and left the result as it was, but the yellow fever and Yale labels could not be corrected that way.
- The CHI 2009 cohort received the pandemic H1N1 vaccine together with the seasonal one, and its titers were measured on day 70, not day 28.
- The platforms differ (two Affymetrix designs, a custom UniGene CDF, Illumina beadchips and RNA-seq) and BNT162b2 was measured in whole blood while all other cohorts are PBMC. Rank normal scores inside each sample put the features on one scale, but they cannot undo differences in cell composition.
- The universe of 11,256 genes is set by the yellow fever array. Fifteen BTMs fall below five genes, among them the plasma cell and immunoglobulin module M156.1, because probes for immunoglobulin genes often hit more than one gene and are left out.
- Day 1 is only scored in BNT162b2, where the sample is from day 1 or day 2, and day 3 only in yellow fever, with Emory 2008 (26 subjects) as its source. There is no influenza positive control for either day.
- The clinical model is fitted inside each target, while the signatures come from the source. Its main AUROC comes from cross validation, which leans below 0.5 for a weak model, because every person is scored by a model fitted without them and leaving a person out pulls the model away from their own label. Repeated stratified folds make this smaller than leave one out would, but they do not remove it, and it is largest for the single yes or no covariate of the Yale cohorts (0.38 in Yale 2011, against 0.62 for the same model fitted on everybody). The comparison therefore leans toward the signatures, and the yellow fever cohort has no covariates at all.
- The heterologous targets were scored from one source per regime, CHI 2009 or, at day 3, Emory 2008. Emory 2008 and the two Yale cohorts took a turn as the source only for the influenza to influenza transfer at day 0 and day 7. One model family per feature set and one penalty grid were used, and other models or outcome definitions may behave differently.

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
