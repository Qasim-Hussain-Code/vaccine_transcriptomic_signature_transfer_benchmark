#!/usr/bin/env python3
# read the GEO files of every cohort, put the expression on genes and work out the response labels
# write one folder per cohort to data/processed/
# and the tables of samples, cohorts, gene mapping and exclusions to results/
# the numbers of samples, subjects and labelled subjects are checked against config/cohorts.yaml
# if any of them differs, the stage stops
#
# usage:
#   python scripts/02_prepare_cohorts.py
import os
import sys

import numpy as np
import pandas as pd

# the stages import lib_bench from this folder, also when python runs with -I
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_bench as lb

STAGE = "02_prepare_cohorts"
CFG = lb.settings()
COHORTS = lb.cohort_table()
ANNOT = {"GPL6244": "GPL6244.annot.gz", "GPL13158": "GPL13158.annot.gz",
         "GPL570": "GPL570.annot.gz", "GPL10558": "GPL10558.annot.gz"}
# the days that any regime needs
# samples from other days are not used
DAYS_USED = sorted({0} | {int(r["day"]) for r in CFG["regimes"].values()})


def titer_value(x):
    # titers written as "<20" are set to half of the limit
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return np.nan
    x = str(x).strip()
    if x in ("", "NA", "nan", "None"):
        return np.nan
    if x.startswith("<"):
        return float(x[1:]) / 2.0
    return float(x)


def median_split(values):
    # high responder when strictly above the median
    # a value at the median counts as low
    v = pd.Series(values, dtype=float)
    return (v > v.median()).astype(float).where(v.notna())


################## one reader per cohort ##################
# each reader returns the samples, one row per GEO sample, and the subjects, one row per person
def read_chi(cfg, s):
    # the subject and the day come from the sample characteristics in GEO
    s = s.assign(subject=s["individual id"].astype(str),
                 day=pd.to_numeric(s["sample collection time"].str.extract(r"\(day(-?\d+)\)")[0]))
    # titers on day 0 and day 70, one column per strain
    fields = cfg["titer_fields"]
    tit = s[fields].apply(lambda col: col.map(titer_value))
    tit[["subject", "day"]] = s[["subject", "day"]]
    d0 = tit.loc[tit["day"] == 0].drop_duplicates("subject").set_index("subject")[fields]
    d70 = tit.loc[tit["day"] == 70].drop_duplicates("subject").set_index("subject")[fields]
    first = s.drop_duplicates("subject").set_index("subject")
    subj = pd.DataFrame(index=first.index)
    both = d0.index.intersection(d70.index)
    # the response is the largest log2 fold change over the strains
    # the baseline titer is the mean log2 titer on day 0
    subj["response"] = np.log2(d70.loc[both] / d0.loc[both]).max(axis=1)
    subj["baseline_titer"] = np.log2(d0).mean(axis=1)
    subj["age"] = pd.to_numeric(first["age"])
    subj["sex"] = (first["gender"] == "male").astype(float)
    subj["label"] = median_split(subj["response"])
    subj["no_label_reason"] = np.where(subj["label"].isna(), "no day 0 or day 70 titer in GEO", "")
    return s, subj


def read_emory(cfg, s):
    # a GEO matrix can hold more than one group, the 2008 one also has the LAIV group
    # the start of the sample title picks our cohort
    s = s.loc[s["title"].str.startswith(cfg["title_prefix"])].copy()
    s["subject"] = s["subject id"].astype(str)
    s["day"] = pd.to_numeric(s["time point"].str.replace("D", "", regex=False))
    # HAI titers on day 0 and day 28, for the strains that have values in this cohort
    d0_cols = [c for c in s.columns if c.startswith("hai titer (day 0)") and s[c].notna().any()]
    d28_cols = [c.replace("(day 0)", "(day 28)") for c in d0_cols]
    first = s.drop_duplicates("subject").set_index("subject")
    t0 = first[d0_cols].apply(lambda col: col.map(titer_value))
    t28 = first[d28_cols].apply(lambda col: col.map(titer_value))
    t28.columns = t0.columns
    subj = pd.DataFrame(index=first.index)
    # the response is the largest log2 fold change over the strains
    # the baseline titer is the mean log2 titer on day 0
    subj["response"] = np.log2(t28 / t0).max(axis=1)
    subj["baseline_titer"] = np.log2(t0).mean(axis=1)
    subj["label"] = median_split(subj["response"])
    subj["no_label_reason"] = np.where(subj["label"].isna(), "no day 0 or day 28 titer in GEO", "")
    return s, subj


def read_yale(cfg, s):
    s = s.assign(subject=s["title"].str.split("_").str[0], day=pd.to_numeric(s["blood draw date"]))
    first = s.drop_duplicates("subject").set_index("subject")
    subj = pd.DataFrame(index=first.index)
    # the responder groups of the authors are the label
    # there is no titer in GEO to split on
    subj["label"] = first["phenotype"].map({"R": 1.0, "NR": 0.0})
    subj["response"] = subj["label"]
    # older is 1 for the age groups the authors call old and frail
    subj["older"] = first["age group"].isin(["Old", "Frail"]).astype(float)
    subj["age_group"] = first["age group"]
    subj["phenotype"] = first["phenotype"]
    subj["no_label_reason"] = np.where(subj["label"].isna(), "responder group " + first["phenotype"] + " has no definition", "")
    return s, subj


def read_yf(cfg, s):
    s = s.copy()
    s["trial"] = s["Trial"].astype(int)
    s["subject"] = "T" + s["trial"].astype(str) + "_" + s["title"].str.extract(r"Subject ID (\S+)")[0]
    s["day"] = pd.to_numeric(s["Time"])
    first = s.drop_duplicates("subject").set_index("subject")
    subj = pd.DataFrame(index=first.index)
    subj["trial"] = first["trial"]
    subj["response"] = pd.to_numeric(first["Neuralizing Antibody Titer"])
    # the titers of the two trials sit on different ranges
    # so we split at the median inside each trial
    subj["label"] = subj.groupby("trial")["response"].transform(median_split)
    subj["no_label_reason"] = np.where(subj["label"].isna(), "no neutralizing titer in GEO", "")
    return s, subj


def read_mrna(cfg, s):
    s = s.assign(subject=s["pt_id"].astype(str))
    # after each dose the authors took the next sample on day 1 or day 2, and a few people have both
    # we count day 2 as day 1 and day 23 as day 22
    actual = {"BL": 0, "Day1": 1, "Day2": 2, "Day7": 7, "Day21": 21, "Day22": 22, "Day23": 23, "Day28": 28}
    s["day_actual"] = s["day"].map(actual)
    s["day"] = s["day_actual"].replace({2: 1, 23: 22})
    # the titers come from the Source Data of Fig. 1b of the paper
    tit = pd.read_excel(lb.download_file(cfg["titers"]), sheet_name=cfg["titer_sheet"])
    tit = tit.loc[pd.to_numeric(tit["PID"], errors="coerce").notna()].copy()
    tit["subject"] = "PID" + pd.to_numeric(tit["PID"]).astype(int).astype(str)
    tit = tit.drop_duplicates("subject").set_index("subject")
    first = s.drop_duplicates("subject").set_index("subject")
    subj = pd.DataFrame(index=first.index)
    # the response is the titer on day 42, 21 days after the second dose
    subj["response"] = pd.to_numeric(tit["D_42"], errors="coerce").reindex(subj.index)
    subj["baseline_titer"] = np.log2(pd.to_numeric(tit["D_0"], errors="coerce")).reindex(subj.index)
    subj["day21_titer"] = pd.to_numeric(tit["D_21"], errors="coerce").reindex(subj.index)
    subj["age"] = pd.to_numeric(first["age"])
    subj["sex"] = (first["Sex"] == "Male").astype(float)
    subj["label"] = median_split(subj["response"])
    subj["no_label_reason"] = np.where(subj["label"].isna(), "no day 42 titer in the Source Data of Fig. 1b", "")
    return s, subj


READERS = {"chi": read_chi, "emory": read_emory, "yale": read_yale, "yf": read_yf, "mrna": read_mrna}


################## expression on genes ##################
def to_log2(expr, cohort):
    # most GEO matrices are on the log2 scale already
    # a 99th percentile above 50 means this one is not
    q99 = float(np.nanpercentile(expr.to_numpy(), 99))
    if q99 > 50:
        lb.say(STAGE, f"{cohort}: the values are not on the log2 scale (99th percentile {q99:.0f}), so we take log2")
        return np.log2(expr.clip(lower=1.0)), True
    return expr, False


def microarray_genes(cohort, cfg, expr, genes):
    expr, logged = to_log2(expr, cohort)
    # the yellow fever platform names its probes after UniGene clusters
    # the other platforms come with a GEO annotation file
    if cfg["platform"] == "GPL7567":
        probe_map = lb.unigene_to_genes(lb.download_file("gene2unigene"), expr.index, genes)
    else:
        probe_map = lb.probes_to_genes(lb.read_platform_annot(lb.download_file(ANNOT[cfg["platform"]])), genes)
    g = lb.collapse_probes(expr, probe_map)
    info = {"probes": len(expr), "probes_on_one_gene": int(expr.index.isin(probe_map.index).sum()),
            "genes": len(g), "log2_taken": logged}
    return g, info


def rnaseq_genes(cfg, s, genes):
    counts = pd.read_csv(lb.download_file(cfg["counts"]), compression="gzip")
    names = counts.pop("gene_names").astype(str)
    # the count table names the samples by their GEO title
    title_to_gsm = dict(zip(s["title"], s["gsm"]))
    counts = counts[[c for c in counts.columns if c in title_to_gsm]].rename(columns=title_to_gsm)
    # the library size counts every row, also the genes we cannot place
    lib_size = counts.sum(axis=0)
    gid = names.map(lambda n: genes.from_symbol(n))
    placed = counts.loc[gid.notna().values]
    # rows that land on the same gene are added up
    summed = placed.groupby(gid.loc[gid.notna()].values).sum()
    # log2 of the counts per million, plus 1
    g = np.log2(summed / lib_size * 1e6 + 1.0)
    info = {"probes": len(counts), "probes_on_one_gene": int(gid.notna().sum()), "genes": len(g), "log2_taken": True}
    return g, info


################## sample quality control ##################
def sample_qc(g):
    # correlation of each sample with the median profile of its cohort
    # turned into a z score with the median and the median absolute deviation
    # the deviation never goes below qc_mad_floor, see the note in config/analysis.yaml
    m = g.dropna()
    med = m.median(axis=1)
    r = m.apply(lambda col: np.corrcoef(col, med)[0, 1])
    mad = max(float(np.median(np.abs(r - r.median()))), float(CFG["qc_mad_floor"]))
    z = (r - r.median()) / (1.4826 * mad)
    return r, z


################## read every cohort ##################
genes = lb.GeneMap(lb.download_file("Homo_sapiens.gene_info.gz"))
lb.say(STAGE, f"{len(genes.id2sym)} current human gene ids in the NCBI gene table")

sample_rows, manifest_rows, mapping_rows, exclusion_rows = [], [], [], []
problems = []
for order, (cohort, cfg) in enumerate(COHORTS.items()):
    lb.say(STAGE, f"{cohort}: reading {cfg['matrix']}")
    s, expr = lb.read_series_matrix(lb.download_file(cfg["matrix"]))
    n_matrix = len(s)
    s, subj = READERS[cfg["parser"]](cfg, s)
    if "day_actual" not in s.columns:
        s["day_actual"] = s["day"]
    s = s.reset_index(drop=True)

    # compare the counts with config/cohorts.yaml
    # a difference stops the stage once every cohort has been read
    found = {"expected_samples": len(s), "expected_subjects": s["subject"].nunique(),
             "expected_labelled": int(subj["label"].notna().sum())}
    for key, value in found.items():
        if int(cfg[key]) != value:
            problems.append(f"{cohort}: {key} is {value} in GEO and {cfg[key]} in config/cohorts.yaml")

    # expression on genes, from counts for the RNA-seq cohort and from probes for the microarrays
    if cfg["parser"] == "mrna":
        g, info = rnaseq_genes(cfg, s, genes)
    else:
        g, info = microarray_genes(cohort, cfg, expr[s["gsm"]], genes)
    mapping_rows.append({"cohort": cohort, "platform": cfg["platform"], **info})

    # which samples we use, and why the others are left out
    s["reason"] = ""
    if "included_in_analysis" in s.columns:
        s.loc[s["included_in_analysis"] == "Removed", "reason"] = "failed the quality control of the authors"
    s.loc[(s["reason"] == "") & ~s["subject"].isin(subj.index[subj["label"].notna()]), "reason"] = "subject has no response label"
    s.loc[(s["reason"] == "") & ~s["day"].isin(DAYS_USED), "reason"] = "day not used by any regime"
    s.loc[(s["reason"] == "") & ~s["gsm"].isin(g.columns), "reason"] = "no expression values"
    r, z = sample_qc(g[[x for x in s["gsm"] if x in g.columns]])
    s["qc_correlation"] = s["gsm"].map(r)
    s["qc_robust_z"] = s["gsm"].map(z)
    s.loc[(s["reason"] == "") & (s["qc_robust_z"] < float(CFG["qc_robust_z_min"])), "reason"] = "outlier in sample quality control"
    s["used"] = s["reason"] == ""

    # technical replicates of the same person and day are averaged on the log2 scale
    # a person with samples from two actual days in one regime day keeps the earlier day
    use = s.loc[s["used"]].copy()
    first_day = use.groupby(["subject", "day"])["day_actual"].transform("min")
    later = use.index[use["day_actual"] != first_day]
    s.loc[later, ["used", "reason"]] = [False, "a sample from an earlier day of the same window is used"]
    use = use.loc[use["day_actual"] == first_day]
    use["sample_key"] = use["subject"] + "_d" + use["day"].astype(int).astype(str)
    s["sample_key"] = s.index.map(use["sample_key"])
    n_arrays = use.groupby("sample_key").size()
    averaged = pd.DataFrame({k: g[grp["gsm"].tolist()].mean(axis=1) for k, grp in use.groupby("sample_key", sort=True)})
    keys = use.drop_duplicates("sample_key").set_index("sample_key").loc[averaged.columns, ["subject", "day"]]
    keys["day"] = keys["day"].astype(int)
    keys["n_arrays"] = n_arrays.loc[keys.index]
    keys.index.name = "sample_key"

    # write the expression, the samples and the subjects of this cohort to data/processed/
    subj.index.name = "subject"
    subj = subj.reset_index()
    out_dir = os.path.join(lb.PROCESSED_DIR, cohort)
    averaged.index = averaged.index.astype(str)
    lb.write_parquet(averaged.astype("float32"), os.path.join(out_dir, "expression.parquet"))
    keys.reset_index().to_csv(os.path.join(out_dir, "samples.csv"), index=False, lineterminator="\n")
    subj.to_csv(os.path.join(out_dir, "subjects.csv"), index=False, lineterminator="\n")

    # count the samples and subjects we leave out, with their reasons
    for reason, n in s.loc[~s["used"], "reason"].value_counts().items():
        exclusion_rows.append({"cohort": cohort, "geo": cfg["geo"], "level": "sample", "reason": reason, "n": int(n)})
    for reason, n in subj.loc[subj["label"].isna(), "no_label_reason"].value_counts().items():
        exclusion_rows.append({"cohort": cohort, "geo": cfg["geo"], "level": "subject", "reason": reason, "n": int(n)})
    n_rep = int((keys["n_arrays"] > 1).sum())
    if n_rep:
        exclusion_rows.append({"cohort": cohort, "geo": cfg["geo"], "level": "sample",
                               "reason": f"technical replicate arrays averaged into {n_rep} samples (kept)",
                               "n": int(keys["n_arrays"].sum() - len(keys))})

    # one row per cohort for results/cohort_manifest.csv
    lab = subj.loc[subj["label"].notna()]
    manifest_rows.append({
        "order": order, "cohort": cohort, "display": cfg["display"], "vaccine_group": cfg["vaccine_group"],
        "vaccine": cfg["vaccine"], "geo": cfg["geo"], "pubmed": cfg["pubmed"], "platform": cfg["platform"],
        "platform_name": cfg["platform_name"], "tissue": cfg["tissue"],
        "samples_in_matrix": n_matrix, "samples_in_cohort": len(s), "samples_used": int(s["used"].sum()),
        "subjects": s["subject"].nunique(), "subjects_labelled": len(lab),
        "n_high": int((lab["label"] == 1).sum()), "n_low": int((lab["label"] == 0).sum()),
        "days_in_geo": " ".join(str(int(d)) for d in sorted(s["day_actual"].dropna().unique())),
        "days_used": " ".join(str(d) for d in sorted(keys["day"].astype(int).unique())),
        "genes": len(g), "outcome": " ".join(str(cfg["outcome"]).split()),
        "clinical": " ".join(cfg["clinical"]) if cfg["clinical"] else "none"})
    keep_cols = ["gsm", "title", "subject", "day", "day_actual", "used", "reason", "qc_correlation", "qc_robust_z", "sample_key"]
    sample_rows.append(s[keep_cols].assign(cohort=cohort))
    lb.say(STAGE, f"{cohort}: {len(s)} samples, {int(s['used'].sum())} used, {len(lab)} labelled subjects "
                  f"({manifest_rows[-1]['n_high']} high, {manifest_rows[-1]['n_low']} low), {len(g)} genes")

if problems:
    for p in problems:
        lb.say(STAGE, p)
    lb.say(STAGE, "GEO does not match config/cohorts.yaml, please check the cohorts before going on")
    sys.exit(1)

################## candidates that were left out ##################
for item in lb.read_yaml("cohorts.yaml")["excluded"]:
    exclusion_rows.append({"cohort": "not included", "geo": item["geo"], "level": "cohort",
                           "reason": " ".join(str(item["reason"]).split()), "n": item["samples"]})

################## tables ##################
samples = pd.concat(sample_rows, ignore_index=True)
cols = ["cohort"] + [c for c in samples.columns if c != "cohort"]
lb.write_csv(samples[cols], "samples.csv")
lb.write_csv(pd.DataFrame(manifest_rows), "cohort_manifest.csv")
lb.write_csv(pd.DataFrame(mapping_rows), "gene_mapping.csv")
lb.write_csv(pd.DataFrame(exclusion_rows), "exclusions.csv")
lb.say(STAGE, f"{int(samples['used'].sum())} of {len(samples)} samples are used, the rest are listed in results/samples.csv")
