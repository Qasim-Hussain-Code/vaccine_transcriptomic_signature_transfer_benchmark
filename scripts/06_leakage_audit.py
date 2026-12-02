#!/usr/bin/env python3
# compare the frozen transfer of stage 04 with a naive pipeline that normalizes source and target together
# the naive pipeline puts the samples of both cohorts through one quantile normalization and then ComBat
# ComBat runs once with the cohort as the only batch term and once with the response label kept as a covariate
# keeping the label is a common way to protect the biology, but here it hands the target labels to the features
#
# usage:
#   python scripts/06_leakage_audit.py
#   python scripts/06_leakage_audit.py --jobs 4
import argparse
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

# the stages import lib_bench from this folder, also when python runs with -I
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_bench as lb

STAGE = "06_leakage_audit"
ARMS = ["pooled_batch_only", "pooled_with_label"]


def log2_samples(cohort, universe):
    # log2 expression of the universe genes as stage 02 wrote it, one column per sample key
    expr = pd.read_parquet(os.path.join(lb.PROCESSED_DIR, cohort, "expression.parquet"))
    expr.index = expr.index.astype(str)
    return expr.loc[universe]


def pooled_features(parts, day, arm, mats):
    # parts holds (expression, samples, labels) of the source and of the target
    # every sample key gets the name of its side in front
    # so two cohorts can never share a key
    keys, renamed = [], {}
    for name, (expr, smp, lab) in parts.items():
        need = smp.loc[smp["subject"].isin(lab["subject"]) & smp["day"].isin({0, day})]
        e = expr[need["sample_key"].tolist()]
        e.columns = [f"{name}|{k}" for k in e.columns]
        keys.append(e)
        renamed[name] = smp.assign(sample_key=name + "|" + smp["sample_key"])
    # one quantile normalization over the samples of both cohorts
    pooled = pd.concat(keys, axis=1)
    qn = pd.DataFrame(lb.quantile_normalize(pooled.to_numpy(dtype=float)), index=pooled.index, columns=pooled.columns)

    # one row per subject, day 0 itself or the change from day 0
    # then ComBat over the subjects of both cohorts
    subj_tables, subj_batch, subj_label = [], [], []
    for name, (expr, smp, lab) in parts.items():
        f = lb.subject_features(qn, renamed[name], lab["subject"].tolist(), day)
        subj_tables.append(f)
        subj_batch += [name] * len(f)
        subj_label += lab["label"].astype(int).tolist()
    genes = pd.concat(subj_tables, axis=0)
    cov = None if arm == "pooled_batch_only" else np.asarray(subj_label, dtype=float)[:, None]
    adj = lb.combat(genes.to_numpy(dtype=float).T, np.asarray(subj_batch), cov).T

    # genes scaled over the pooled subjects, modules as the mean of their scaled genes
    mu, sd = adj.mean(axis=0), adj.std(axis=0)
    sd[sd == 0] = 1.0
    zg = (adj - mu) / sd
    feats = {"genes": pd.DataFrame(zg, index=genes.index, columns=genes.columns)}
    for coll, (m, names) in mats.items():
        feats[coll] = pd.DataFrame((m @ zg.T).T, index=genes.index, columns=names)
    return feats, np.asarray(subj_batch)


def run_pair(task):
    # one regime and one target, both pooled arms and all three feature sets
    regime, target, display, role, order = task
    cfg = lb.settings()
    n_boot = int(cfg["bootstrap"])
    day = int(cfg["regimes"][regime]["day"])
    src = cfg["regimes"][regime]["source"]
    universe = pd.read_csv(os.path.join(lb.FEATURES_DIR, "universe.csv"), dtype=str)["gene_id"].tolist()
    mats = {c: lb.module_matrix(lb.read_json(os.path.join(lb.FEATURES_DIR, f"modules_{c}.json")), universe)
            for c in ["btm", "hallmark"]}
    strict = pd.read_csv(os.path.join(lb.PREDICTIONS_DIR, "transfer_predictions.csv"), dtype={"subject": str})
    parts = {side: (log2_samples(c, universe), lb.load_samples(c),
                    pd.read_csv(lb.feature_path(c, f"{regime}_labels.csv"), dtype={"subject": str}))
             for side, c in [("source", src), ("target", target)]}
    ys = parts["source"][2]["label"].astype(int).to_numpy()
    yt = parts["target"][2]["label"].astype(int).to_numpy()
    rows = []
    for arm in ARMS:
        feats, batch = pooled_features(parts, day, arm, mats)
        for fs in lb.FEATURE_SETS:
            X = feats[fs]
            # the seed of the frozen source model of stage 04, so both pick C on the same folds
            # the two scores then differ only in how the features were normalized
            model = lb.SourceModel(fs, lb.seed_for("source_model", regime, fs)).fit(X[batch == "source"], ys)
            p_pool = model.predict(X[batch == "target"])
            # the frozen predictions of stage 04 for the same people
            ref = strict.loc[(strict["regime"] == regime) & (strict["feature_set"] == fs) & (strict["target"] == target)]
            ref = ref.set_index("subject").loc[parts["target"][2]["subject"]]
            sc = lb.score_predictions(yt, p_pool, n_boot, lb.seed_for("leakage_boot", regime, fs, target, arm))
            cmp = lb.compare_predictions(yt, p_pool, ref["p_signature"].to_numpy(), n_boot,
                                         lb.seed_for("leakage_compare", regime, fs, target, arm))
            rows.append({"regime": regime, "feature_set": fs, "source": src, "target": target,
                         "target_display": display, "role": role, "order": order, "n": len(yt), "arm": arm,
                         "strict_auroc": lb.roc_auc_score(yt, ref["p_signature"]),
                         "pooled_auroc": sc["auroc"], "pooled_auroc_lo": sc["auroc_lo"], "pooled_auroc_hi": sc["auroc_hi"],
                         "inflation": cmp["delta_auroc"], "inflation_lo": cmp["delta_auroc_lo"],
                         "inflation_hi": cmp["delta_auroc_hi"], "delong_p": cmp["delong_p"]})
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="pooled normalization against the frozen transfer")
    parser.add_argument("--jobs", type=int, default=1, help="number of worker processes (default: 1)")
    args = parser.parse_args()
    t0 = time.time()
    pairs = lb.scored_pairs()
    tasks = [(p.regime, p.cohort, p.display, p.role, p.order) for p in pairs.itertuples(index=False)]

    ################## one task per regime and target ##################
    rows = []
    if args.jobs > 1:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            for task, res in zip(tasks, pool.map(run_pair, tasks)):
                rows += res
                lb.say(STAGE, f"{task[0]} {task[1]}: done, {time.time() - t0:.0f} s so far")
    else:
        for task in tasks:
            rows += run_pair(task)
            lb.say(STAGE, f"{task[0]} {task[1]}: done, {time.time() - t0:.0f} s so far")

    res = pd.DataFrame(rows)
    # each pooled arm asks its own question
    # so the correction runs over the 36 scores of one arm
    res["delong_q"] = res.groupby("arm")["delong_p"].transform(lambda s: lb.bh_adjust(s.to_numpy()))
    lb.write_csv(res, "leakage_audit.csv")
    # one line per arm and feature set
    summary = res.groupby(["arm", "feature_set"]).agg(
        pairs=("inflation", "size"), mean_strict=("strict_auroc", "mean"), mean_pooled=("pooled_auroc", "mean"),
        mean_inflation=("inflation", "mean"), min_inflation=("inflation", "min"),
        max_inflation=("inflation", "max")).reset_index()
    lb.write_csv(summary, "leakage_audit_summary.csv")
    lb.say(STAGE, f"{len(res)} rows written to results/leakage_audit.csv")
