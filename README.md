# Vaccine transcriptomic signature transfer benchmark

A reproducible benchmark that asks whether blood transcriptomic signatures of the antibody response, trained on one influenza vaccine cohort and frozen, still work in other influenza cohorts and after the yellow fever vaccine YF-17D or the BNT162b2 mRNA vaccine. It fits ridge models on blood transcription modules (BTM) and Hallmark pathways and an elastic net on single genes, at day 0 and as the change to day 1, 3 or 7, on six public cohorts.

## Overview

The pipeline:
- downloads the files of `config/sources.tsv` and records the size and md5 of each
- maps the probes to genes, labels each subject a high or low responder and checks every count against `config/cohorts.yaml`
- ranks the genes inside each sample and scores the modules
- trains each signature on an influenza source, freezes it and scores it in every target, next to label permutations, random modules and a clinical model fitted inside the target
- repeats the transfer with source and target normalized together, and checks power, module signal, labels and the choice of source
- draws the four figures

## Result

No signature transfers. Trained on Influenza CHI 2009, or on Emory 2008 for day 3, none of the 36 frozen scores beats its label permutation null after Benjamini and Hochberg correction (smallest q 0.29). None is better than the clinical model of its target after correction either (smallest DeLong q 0.25). The highest score, 0.78 (95 per cent interval 0.58 to 0.95) for the BTM model at day 0 in yellow fever, is not specific to the curated modules, random modules of the same sizes average 0.69 there.

Small cohorts could hide a transfer. With 17 to 38 people per target, a frozen score needed a true AUROC of 0.735 to 0.835 to reach a permutation p of 0.05 in 80 per cent of cohorts. A leak does not flatter the transfer here. Normalizing source and target together moves the mean AUROC of each feature set by -0.03 to 0.01, and lowers it by 0.03 to 0.21 once the response label goes into ComBat.

The influenza to influenza positive control fails, so the scores after YF-17D and BNT162b2 cannot tell whether influenza signatures carry over. 13 of its 18 scores are below 0.5. With each of the four influenza cohorts as the source in turn, none of the 72 influenza to influenza scores holds up after correction (every q 1.00), and the pairs without CHI 2009 sit around 0.5. Yale 2010 models reach 0.71 to 0.92 in nested cross validation, but 0.42 to 0.54 averaged over the other influenza cohorts. Inside each cohort, the modules relate to the response hardly more than with shuffled labels (smallest q 0.16).

![AUROC of every frozen signature in every target](figures/fig1_transfer_forest.png)

The methods, every result and the discussion are in the report, `report.md`.

## Data

| cohort | what is used | source |
| --- | --- | --- |
| Influenza CHI 2009 | the source, 54 subjects (26 high), 2009 pandemic and seasonal vaccines, PBMC on days 0, 1 and 7, rise in microneutralization titer to day 70 | GEO GSE47353 |
| Influenza Emory 2008 | the source for day 3, 28 subjects (14 high), PBMC on days 0, 3 and 7, rise in hemagglutination inhibition (HAI) titer to day 28 | GEO GSE29619 |
| Influenza Yale 2010 and 2011 | 19 subjects (10 high) and 38 (14 high), PBMC on days 0 and 7, the responder groups of the authors | GEO GSE59635, GSE59654 |
| Yellow fever YF-17D | 25 subjects (10 high), PBMC on days 0, 3 and 7, neutralizing titer on day 60 | GEO GSE13485 |
| SARS-CoV-2 BNT162b2 | 31 subjects (15 high), whole blood RNA-seq on days 0, 1 and 7, neutralizing titer on day 42 | GEO GSE169159, titers from Arunachalam et al. 2021 |

A subject is a high responder when this response is above the median of its cohort, or of its trial in yellow fever. GEO holds no titers for the Yale cohorts, so they keep the groups of the authors.

GSE74817 (621 samples), GSE13699 (142), GSE190001 (439) and GSE201533 (161) are left out, because their antibody values are missing or cannot be tied to the samples. So are the live attenuated vaccine arm (83) and the sorted cells (84) of GSE29619 and the in vitro samples of GSE13486 (10). Emory 2007 (9 subjects) and yellow fever day 1 (6 subjects) have fewer than five subjects in one class and are not scored.

Of the 899 samples of the seven cohorts, 544 are used. The other 355 are on days no regime needs (312), from people without a label (36), failed the quality control of the authors (4) or repeat a day 1 sample on day 2 (3). `results/samples.csv` gives the reason for every sample, and `results/data_provenance.csv` the size and md5 of every download.

## Directory structure

```text
vaccine_transcriptomic_signature_transfer_benchmark/
  config/        cohorts, analysis settings, download list, conda environment
  scripts/       the stages 00 to 11 and their shared helpers
  results/       the tables behind every number
  figures/       the four figures
  logs/          time and memory per stage, package versions, the machine
  data/          not tracked, see data/README.md
  report.md      the methods, every result and the discussion
  run_all.sh     runs every stage in order
```

## Requirements

- bash and conda, or python with the packages in `config/environment.yml`, we ran it in Git Bash on Windows 11
- 2 GB of free disk, stage 00 stops with less, the data folder held 391 MB at the end of our run
- about 1.2 GB of memory with four workers, 0.6 GB with one
- internet for stage 01, which fetches 182 MB

No account or token is needed.

## Usage

```bash
git clone https://github.com/Qasim-Hussain-Code/vaccine_transcriptomic_signature_transfer_benchmark.git
cd vaccine_transcriptomic_signature_transfer_benchmark
conda env create -f config/environment.yml
conda activate vtsb
bash run_all.sh --jobs 4
```

- the stages after the download took 79 min on our laptop (16 logical CPUs, 15.6 GB of RAM) with four workers, and 3 h 9 min with one, the default
- the time and peak memory of each stage are in `logs/summary.tsv`
- the 17 downloads took about an hour on our connection, and when NCBI answers 403 stage 01 waits and tries again
- a finished stage is skipped on the next run, `--force` runs it again and `--from 04` starts at a stage
- one and four workers give the same tables and figures, byte for byte
- you may keep the data on another disk: `bash run_all.sh --data-dir /path/to/vtsb_data`
- `bash run_all.sh --help` lists every option

## Output

| folder | what is in it |
| --- | --- |
| `results/` | every frozen score with its interval and permutation p in `transfer_performance.csv`, and the tables of the controls, checks, samples, exclusions and downloads |
| `figures/` | the four figures as 300 dpi PNG |
| `logs/` | time and peak memory of every stage, package versions and the machine |
| `report.md` | the design, every result and what each table holds |

## Limitations

- the targets have 17 to 38 subjects, so a frozen score needed a true AUROC of 0.865 to 0.98 to hold up after the correction over all 36 scores 80 per cent of the time
- the response is measured differently in every cohort, from microneutralization on day 70 in CHI 2009 to the responder groups of the authors at Yale
- BNT162b2 is whole blood and the rest are PBMC on several platforms, and ranking the genes inside each sample cannot undo differences in cell composition
- the clinical model is cross validated inside its target, which understates it (0.38 in Yale 2011 against 0.62 fitted on everybody), and the yellow fever records hold no covariates
- all of it is observational, and a failed transfer does not show that the vaccines share no response biology, only that these cohorts find none

## Citation

- Li S, Rouphael N, Duraisingham S, et al. Molecular signatures of antibody responses derived from a systems biology study of five human vaccines. Nature Immunology 2014;15(2):195-204. doi:10.1038/ni.2789
- Liberzon A, et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Systems 2015;1(6):417-425. doi:10.1016/j.cels.2015.12.004
- Johnson WE, Li C, Rabinovic A. Adjusting batch effects in microarray expression data using empirical Bayes methods. Biostatistics 2007;8(1):118-127. doi:10.1093/biostatistics/kxj037
- DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach. Biometrics 1988;44(3):837-845. PMID 3203132
- Tsang JS, et al. Global analyses of human immune variation reveal baseline predictors of postvaccination responses. Cell 2014;157(2):499-513. doi:10.1016/j.cell.2014.03.031
- Nakaya HI, et al. Systems biology of vaccination for seasonal influenza in humans. Nature Immunology 2011;12(8):786-795. doi:10.1038/ni.2067
- Thakar J, et al. Aging-dependent alterations in gene expression and a mitochondrial signature of responsiveness to human influenza vaccination. Aging 2015;7(1):38-52. doi:10.18632/aging.100720
- Querec TD, et al. Systems biology approach predicts immunogenicity of the yellow fever vaccine in humans. Nature Immunology 2009;10(1):116-125. doi:10.1038/ni.1688
- Arunachalam PS, et al. Systems vaccinology of the BNT162b2 mRNA vaccine in humans. Nature 2021;596(7872):410-416. doi:10.1038/s41586-021-03791-x

## Licence

The code is under the MIT licence, see `LICENSE`. The data keep their own licences, listed for every file in `results/data_provenance.csv`. The BNT162b2 titers are the Source Data of the Nature paper and are not copied into `results/`.
