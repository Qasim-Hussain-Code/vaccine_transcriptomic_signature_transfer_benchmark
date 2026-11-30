# data

Nothing in this folder is tracked by git except this file. Everything else is downloaded by `scripts/01_download_data.py` or written by a later stage, and can be made again from `config/sources.tsv` and `config/cohorts.yaml`.

By default the data folder is `data/` inside the repository. If the repository sits on a small disk, point it somewhere else:

```bash
bash run_all.sh --data-dir /path/to/vtsb_data
```

## what is in it

| folder | written by | what it holds |
| --- | --- | --- |
| `download/` | stage 01 | the files of `config/sources.tsv` as they were downloaded |
| `processed/<cohort>/` | stage 02 | `expression.parquet` (genes by samples, log2 scale, one column per person and day), `samples.csv` and `subjects.csv` with the response labels |
| `features/` | stage 03 | the gene universe, the BTM and Hallmark sets mapped to it, and for every cohort the rank normal scores of each sample (`z.parquet`) and one table per regime and feature set |
| `predictions/` | stage 04 | the frozen predictions, the clinical predictions and the combined predictions of every person |
| `nulls/` | stages 04 and 05 | the AUROC of every label permutation and of every random module draw |

## how big it gets

At the end of my run the folder held 391 MB: 182 MB of downloads, 54 MB in `processed/`, 155 MB in `features/` and less than 1 MB each in `predictions/` and `nulls/`. Nothing is deleted on the way, so this is also the largest it gets.

## what is not in it

The BNT162b2 titers come from the Source Data of Fig. 1b of the paper and stay in this folder. They are not copied into `results/`, which only holds tables over whole cohorts.
