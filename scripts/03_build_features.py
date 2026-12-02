#!/usr/bin/env python3
# build the features every model uses, one table per cohort, regime and feature set
# the scores are made inside each sample, from ranks turned into normal scores
# so no cohort borrows anything from another
# the change from day 0 is the score on the later day minus the score on day 0 of the same person
#
# usage:
#   python scripts/03_build_features.py
import os
import sys

import numpy as np
import pandas as pd

# the stages import lib_bench from this folder, also when python runs with -I
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_bench as lb

STAGE = "03_build_features"
CFG = lb.settings()
COHORTS = lb.cohort_table()
MIN_CLASS = int(CFG["min_per_class"])
CLINICAL_COLUMNS = {"age": "age", "sex": "sex", "baseline_titer": "baseline_titer", "older_age_group": "older"}


def load_cohort(cohort):
    # expression, samples and subjects of one cohort, as stage 02 wrote them
    folder = os.path.join(lb.PROCESSED_DIR, cohort)
    expr = pd.read_parquet(os.path.join(folder, "expression.parquet"))
    expr.index = expr.index.astype(str)
    samples = pd.read_csv(os.path.join(folder, "samples.csv"), dtype={"subject": str, "sample_key": str, "day": int})
    subjects = pd.read_csv(os.path.join(folder, "subjects.csv"), dtype={"subject": str}).set_index("subject")
    return expr, samples, subjects


################## which cohorts can be scored in which regime ##################
data = {c: load_cohort(c) for c in COHORTS}
rows = []
for regime, spec in CFG["regimes"].items():
    day = int(spec["day"])
    for order, (cohort, cfg) in enumerate(COHORTS.items()):
        expr, samples, subjects = data[cohort]
        labelled = subjects.index[subjects["label"].notna()]
        on_day0 = set(samples.loc[samples["day"] == 0, "subject"])
        on_day = set(samples.loc[samples["day"] == day, "subject"])
        # a person counts when they have a label and samples on day 0 and on the day of the regime
        keep = sorted(s for s in labelled if s in on_day0 and s in on_day)
        lab = subjects.loc[keep, "label"]
        n_high, n_low = int((lab == 1).sum()), int((lab == 0).sum())
        # in each regime a cohort is the source, an influenza target or a target after another vaccine
        if cohort == spec["source"]:
            role = "source"
        elif cfg["vaccine_group"] == "influenza":
            role = "positive_control"
        else:
            role = "heterologous"
        # a cohort is scored when it has samples on that day and at least min_per_class people in each class
        if not on_day:
            why = f"no samples on day {day}"
        elif min(n_high, n_low) < MIN_CLASS:
            why = f"fewer than {MIN_CLASS} subjects in one class"
        else:
            why = ""
        rows.append({"regime": regime, "day": day, "cohort": cohort, "display": cfg["display"],
                     "vaccine_group": cfg["vaccine_group"], "role": role, "order": order,
                     "n": len(keep), "n_high": n_high, "n_low": n_low, "evaluable": why == "", "not_scored_because": why,
                     "subjects": " ".join(keep)})
table = pd.DataFrame(rows)
# every regime needs a source we can train on
for regime, spec in CFG["regimes"].items():
    src = table.loc[(table["regime"] == regime) & (table["role"] == "source")].iloc[0]
    if not src["evaluable"]:
        lb.say(STAGE, f"the source of {regime} ({src['cohort']}) cannot be used: {src['not_scored_because']}")
        sys.exit(1)

################## genes measured in every cohort that takes part ##################
# a cohort takes part when it is a source or is scored in at least one regime
taking_part = [c for c in COHORTS if table.loc[table["cohort"] == c, "evaluable"].any()]
universe = None
gene_rows = []
for cohort in COHORTS:
    expr, samples, _ = data[cohort]
    measured = expr.index[expr.notna().all(axis=1)]
    gene_rows.append({"cohort": cohort, "genes_measured": len(measured), "takes_part": cohort in taking_part})
    if cohort in taking_part:
        universe = set(measured) if universe is None else universe & set(measured)
universe = sorted(universe, key=int)
lb.say(STAGE, f"{len(universe)} genes are measured in all {len(taking_part)} cohorts that take part")

# the universe goes to data/features/universe.csv, with the gene symbols
genes = lb.GeneMap(lb.download_file("Homo_sapiens.gene_info.gz"))
os.makedirs(lb.FEATURES_DIR, exist_ok=True)
pd.DataFrame({"gene_id": universe, "symbol": [genes.id2sym[g] for g in universe]}).to_csv(
    os.path.join(lb.FEATURES_DIR, "universe.csv"), index=False, lineterminator="\n")
gene_table = pd.DataFrame(gene_rows)
gene_table["genes_in_universe"] = len(universe)

################## gene sets ##################
raw_sets = {"btm": lb.read_btm(lb.download_file("btm2013.py.txt")),
            "hallmark": lb.read_gmt(lb.download_file("h.all.v2026.2.Hs.symbols.gmt"))}
in_universe = set(universe)
modules = {}
coverage = []
# a gene set is kept when at least module_min_genes of its genes are in the universe
for name, sets in raw_sets.items():
    mapped = lb.sets_to_ids(sets, genes)
    kept = {}
    for module, members in sets.items():
        hit = [g for g in mapped[module] if g in in_universe]
        ok = len(hit) >= int(CFG["module_min_genes"])
        coverage.append({"collection": name, "module": module, "genes_listed": len(members),
                         "genes_mapped": len(mapped[module]), "genes_in_universe": len(hit), "kept": ok})
        if ok:
            kept[module] = hit
    modules[name] = kept
    lb.write_json(kept, os.path.join(lb.FEATURES_DIR, f"modules_{name}.json"))
    lb.say(STAGE, f"{name}: {len(kept)} of {len(sets)} gene sets have at least {CFG['module_min_genes']} genes in the universe")

################## scores of every sample ##################
mats = {name: lb.module_matrix(m, universe) for name, m in modules.items()}
# rank normal scores of the universe genes in every sample, then the mean of every module
for cohort in taking_part:
    expr, samples, subjects = data[cohort]
    keys = samples["sample_key"].tolist()
    z = lb.rank_normal(expr.loc[universe, keys].to_numpy(dtype=float))
    zdf = pd.DataFrame(z.astype("float32"), index=universe, columns=keys)
    lb.write_parquet(zdf, lb.feature_path(cohort, "z.parquet"))
    samples.to_csv(lb.feature_path(cohort, "samples.csv"), index=False, lineterminator="\n")
    scores = {"genes": zdf}
    for name, (m, names) in mats.items():
        scores[name] = pd.DataFrame(m @ z, index=names, columns=keys)

    # one row per person for each regime, the later day minus day 0 or day 0 itself
    cfg = COHORTS[cohort]
    clinical = [CLINICAL_COLUMNS[c] for c in cfg["clinical"]]
    for regime, spec in CFG["regimes"].items():
        row = table.loc[(table["regime"] == regime) & (table["cohort"] == cohort)].iloc[0]
        if not row["evaluable"]:
            continue
        subj = row["subjects"].split()
        for name, sc in scores.items():
            out = lb.subject_features(sc, samples, subj, int(spec["day"])).astype("float32")
            lb.write_parquet(out, lb.feature_path(cohort, f"{regime}_{name}.parquet"))
        lab = subjects.loc[subj, ["label", "response"] + clinical].copy()
        lab.index.name = "subject"
        lab.reset_index().to_csv(lb.feature_path(cohort, f"{regime}_labels.csv"), index=False, lineterminator="\n")
    lb.say(STAGE, f"{cohort}: {len(keys)} samples scored")

################## tables ##################
table.drop(columns=["subjects"]).to_csv(os.path.join(lb.FEATURES_DIR, "regime_cohorts.csv"), index=False, lineterminator="\n")
lb.write_csv(table.drop(columns=["subjects"]), "regime_cohorts.csv")
lb.write_csv(gene_table, "gene_universe.csv")
lb.write_csv(pd.DataFrame(coverage), "gene_set_coverage.csv")
scored = table.loc[(table["role"] != "source") & table["evaluable"]]
lb.say(STAGE, f"{len(scored)} source and target pairs will be scored over {table['regime'].nunique()} regimes")
