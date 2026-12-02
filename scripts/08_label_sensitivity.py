#!/usr/bin/env python3
# repeat the frozen transfer with response labels that do not lean on the baseline titer
# a fold change tends to be small when the titer was already high before vaccination
# so the median split of stage 02 partly sorts people by their baseline titer
# here we first correct the response value for the baseline titer, with a straight line fitted inside each cohort
# the high responders are then the people above the median of what is left
# only the cohorts whose baseline titer varies get new labels, CHI 2009 and the two Emory cohorts
# the other cohorts keep their labels
# every random step uses the seed of the same step in stage 04
# so the two runs differ only in the labels
#
# usage:
#   python scripts/08_label_sensitivity.py
#   python scripts/08_label_sensitivity.py --jobs 4
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

# the stages import lib_bench from this folder, also when python runs with -I
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_bench as lb

STAGE = "08_label_sensitivity"


def adjusted_labels(cohort):
    # the labelled people of a cohort with their old label and the label after the baseline correction
    subj = pd.read_csv(os.path.join(lb.PROCESSED_DIR, cohort, "subjects.csv"), dtype={"subject": str}).set_index("subject")
    subj = subj.loc[subj["label"].notna()]
    out = pd.DataFrame({"label": subj["label"].astype(int)})
    out["adjusted"] = out["label"]
    info = {"cohort": cohort, "labelled": len(subj), "corrected": False, "slope": np.nan}
    if "baseline_titer" in subj.columns and subj["baseline_titer"].nunique() > 1:
        # a straight line of the response on the baseline titer, then a median split of what is left
        x = subj["baseline_titer"].to_numpy(dtype=float)
        design = np.column_stack([np.ones(len(x)), x])
        resp = subj["response"].to_numpy(dtype=float)
        beta = np.linalg.lstsq(design, resp, rcond=None)[0]
        resid = pd.Series(resp - design @ beta, index=subj.index)
        out["adjusted"] = (resid > resid.median()).astype(int)
        base = pd.Series(x, index=subj.index)
        info.update({"corrected": True, "slope": float(beta[1]),
                     "corr_label_baseline_before": float(np.corrcoef(out["label"], base)[0, 1]),
                     "corr_label_baseline_after": float(np.corrcoef(out["adjusted"], base)[0, 1])})
    info.update({"labels_changed": int((out["label"] != out["adjusted"]).sum()),
                 "n_high_before": int(out["label"].sum()), "n_high_after": int(out["adjusted"].sum())})
    return out, info


def run_block(task):
    # one regime and one feature set, the source model on the new labels and every target of that regime
    regime, fs = task
    cfg = lb.settings()
    n_boot, n_perm = int(cfg["bootstrap"]), int(cfg["permutations"])
    source = cfg["regimes"][regime]["source"]
    targets = lb.scored_pairs()
    targets = targets.loc[targets["regime"] == regime]
    labels = {c: adjusted_labels(c)[0] for c in [source] + targets["cohort"].tolist()}

    ################## train on the source with the new labels ##################
    Xs, ls = lb.load_regime(source, regime, fs)
    ys = labels[source].loc[ls.index, "adjusted"].to_numpy()
    model = lb.SourceModel(fs, lb.seed_for("source_model", regime, fs)).fit(Xs, ys)
    w = model.weights()
    src = {"regime": regime, "feature_set": fs, "source": source, "n": len(ys), "n_high": int(ys.sum()),
           "labels_changed": int((labels[source].loc[ls.index, "label"] != labels[source].loc[ls.index, "adjusted"]).sum()),
           "features_nonzero": int((w.abs() > 0).sum()), "C": model.C, "cv_auroc_at_C": model.cv_auc,
           "nested_cv_auroc": lb.nested_cv_auc(Xs, ys, fs, lb.seed_for("nested", regime, fs))}

    ################## score the frozen model on each target ##################
    rows = []
    for t in targets.itertuples(index=False):
        Xt, lt = lb.load_regime(t.cohort, regime, fs)
        yt = labels[t.cohort].loc[lt.index, "adjusted"].to_numpy()
        p = model.predict(Xt)
        auc = lb.roc_auc_score(yt, p)
        idx, n_pos = lb.boot_matrix(yt, n_boot, lb.seed_for("bootstrap", regime, fs, t.cohort))
        lo, hi = lb.percentile_ci(lb.auc_rows(p[idx], n_pos))
        null = lb.permutation_aucs(yt, p, n_perm, lb.seed_for("permutation", regime, fs, t.cohort))
        rows.append({"regime": regime, "feature_set": fs, "source": source, "target": t.cohort,
                     "target_display": t.display, "role": t.role, "order": t.order, "n": len(yt), "n_high": int(yt.sum()),
                     "labels_changed": int((labels[t.cohort].loc[lt.index, "label"] != labels[t.cohort].loc[lt.index, "adjusted"]).sum()),
                     "auroc": auc, "auroc_lo": lo, "auroc_hi": hi, "perm_p": lb.permutation_p(null, auc)})
    return src, rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="frozen transfer with labels corrected for the baseline titer")
    parser.add_argument("--jobs", type=int, default=1, help="number of worker processes (default: 1)")
    args = parser.parse_args()

    ################## the new labels of every cohort ##################
    info = pd.DataFrame([adjusted_labels(c)[1] for c in lb.cohort_table()])
    lb.write_csv(info, "adjusted_labels.csv")
    for r in info.loc[info["corrected"]].itertuples(index=False):
        lb.say(STAGE, f"{r.cohort}: {r.labels_changed} of {r.labelled} labels change after the baseline correction")

    ################## one block per regime and feature set ##################
    tasks = [(regime, fs) for regime in lb.settings()["regimes"] for fs in lb.FEATURE_SETS]
    if args.jobs > 1:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            blocks = list(pool.map(run_block, tasks))
    else:
        blocks = [run_block(task) for task in tasks]

    ################## tables, next to the numbers with the labels of stage 02 ##################
    perf = pd.read_csv(os.path.join(lb.RESULTS_DIR, "transfer_performance.csv"))
    models = pd.read_csv(os.path.join(lb.RESULTS_DIR, "source_models.csv"))
    res = pd.DataFrame([row for _, rows in blocks for row in rows])
    res = res.merge(perf[["regime", "feature_set", "target", "auroc"]].rename(columns={"auroc": "auroc_stage04"}),
                    on=["regime", "feature_set", "target"], how="left")
    res["perm_q"] = lb.bh_adjust(res["perm_p"])
    lb.write_csv(res, "label_sensitivity.csv")
    src = pd.DataFrame([s for s, _ in blocks])
    src = src.merge(models[["regime", "feature_set", "nested_cv_auroc"]].rename(columns={"nested_cv_auroc": "nested_cv_auroc_stage04"}),
                    on=["regime", "feature_set"], how="left")
    lb.write_csv(src, "label_sensitivity_sources.csv")
    for r in src.itertuples(index=False):
        lb.say(STAGE, f"{r.regime} {r.feature_set}: nested cross validated AUROC in the source {r.nested_cv_auroc:.3f} "
                      f"(was {r.nested_cv_auroc_stage04:.3f})")
    lb.say(STAGE, f"{len(res)} source and target scores written to results/label_sensitivity.csv")
