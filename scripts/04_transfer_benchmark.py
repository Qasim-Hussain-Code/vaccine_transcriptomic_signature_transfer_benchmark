#!/usr/bin/env python3
# train each signature on the influenza source of a regime
# then score it, frozen, on every other cohort that can be scored in that regime
# for each source and target pair we report AUROC, AUPRC and Brier score with bootstrap intervals
# next to them go the label permutation null of the target and a comparison with a clinical model of the target
#
# usage:
#   python scripts/04_transfer_benchmark.py
#   python scripts/04_transfer_benchmark.py --jobs 4
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

# the stages import lib_bench from this folder, also when python runs with -I
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_bench as lb

STAGE = "04_transfer_benchmark"
CLINICAL_COLUMNS = {"age": "age", "sex": "sex", "baseline_titer": "baseline_titer", "older_age_group": "older"}


def clinical_matrix(cohort, labels):
    # the covariates of this cohort that vary between people
    # a column with only one value carries no information
    cols = [CLINICAL_COLUMNS[c] for c in lb.cohort_table()[cohort]["clinical"]]
    cols = [c for c in cols if c in labels.columns and labels[c].notna().all() and labels[c].nunique() > 1]
    return labels[cols], cols


def logit(p):
    # log odds, with p kept away from 0 and 1
    p = np.clip(np.asarray(p, dtype=float), 1e-6, 1 - 1e-6)
    return np.log(p / (1 - p))


def run_block(task):
    # one regime and one feature set, the source model and every target of that regime
    # every random step has its own seed
    # so the blocks give the same numbers in any order and on any worker
    regime, fs = task
    cfg = lb.settings()
    spec = cfg["regimes"][regime]
    n_boot, n_perm, c_clin = int(cfg["bootstrap"]), int(cfg["permutations"]), float(cfg["clinical_C"])
    source = spec["source"]
    targets = lb.scored_pairs()
    targets = targets.loc[targets["regime"] == regime]
    out = {"perf": [], "clinical": [], "model": [], "weights": [], "pred": [], "null": [], "log": []}

    ################## clinical model, cross validated inside each cohort ##################
    # the seed of the folds comes from the cohort and not from the regime
    # so a cohort with the same people in two regimes gets the same predictions in both
    clinical = {}
    for cohort in [source] + targets["cohort"].tolist():
        _, labels = lb.load_regime(cohort, regime, "btm")
        X, cols = clinical_matrix(cohort, labels)
        y = labels["label"].astype(int).to_numpy()
        p_clin = lb.cv_logistic(X.to_numpy(), y, c_clin, lb.seed_for("clinical_cv", cohort)) if cols else None
        # the same model fitted on everybody, as the other bound next to the cross validated one
        p_fit = lb.fitted_logistic(X.to_numpy(), y, c_clin) if cols else None
        clinical[cohort] = (p_clin, cols, X, p_fit)

    ################## train on the source ##################
    Xs, ls = lb.load_regime(source, regime, fs)
    ys = ls["label"].astype(int).to_numpy()
    model = lb.SourceModel(fs, lb.seed_for("source_model", regime, fs)).fit(Xs, ys)
    w = model.weights()
    p_clin_src, p_fit_src = clinical[source][0], clinical[source][3]
    out["model"].append({
        "regime": regime, "feature_set": fs, "source": source, "n": len(ys), "n_high": int(ys.sum()),
        "n_low": int(len(ys) - ys.sum()), "features_offered": Xs.shape[1], "features_in_model": len(w),
        "features_nonzero": int((w.abs() > 0).sum()), "C": model.C, "cv_auroc_at_C": model.cv_auc,
        "nested_cv_auroc": lb.nested_cv_auc(Xs, ys, fs, lb.seed_for("nested", regime, fs)),
        "clinical_covariates": " ".join(clinical[source][1]) or "none",
        "clinical_cv_auroc": lb.roc_auc_score(ys, p_clin_src) if p_clin_src is not None else np.nan,
        "clinical_fitted_auroc": lb.roc_auc_score(ys, p_fit_src) if p_fit_src is not None else np.nan})
    if fs != "genes":
        for module, value in w.items():
            out["weights"].append({"regime": regime, "feature_set": fs, "module": module, "weight": value})
    out["log"].append(f"{regime} {fs}: source {source}, C {model.C}, cross validated AUROC {model.cv_auc:.3f}")

    ################## score the frozen model on each target ##################
    for t in targets.itertuples(index=False):
        Xt, lt = lb.load_regime(t.cohort, regime, fs)
        yt = lt["label"].astype(int).to_numpy()
        p = model.predict(Xt)
        sc = lb.score_predictions(yt, p, n_boot, lb.seed_for("bootstrap", regime, fs, t.cohort))
        null = lb.permutation_aucs(yt, p, n_perm, lb.seed_for("permutation", regime, fs, t.cohort))
        perm_p = lb.permutation_p(null, sc["auroc"])
        out["perf"].append({
            "regime": regime, "day": int(spec["day"]), "feature_set": fs, "source": source, "target": t.cohort,
            "target_display": t.display, "role": t.role, "vaccine_group": t.vaccine_group, "order": t.order,
            "n": len(yt), "n_high": int(yt.sum()), "n_low": int(len(yt) - yt.sum()), **sc,
            "prevalence": float(yt.mean()), "perm_null_mean": float(null.mean()), "perm_null_sd": float(null.std()),
            "perm_null_lo": float(np.percentile(null, 2.5)), "perm_null_hi": float(np.percentile(null, 97.5)),
            "perm_p": perm_p})
        out["null"].append(pd.DataFrame({"regime": regime, "feature_set": fs, "target": t.cohort, "role": t.role,
                                         "auroc": null.astype("float32")}))

        # against the clinical model of the same people
        p_clin, cols, Xc, p_fit = clinical[t.cohort]
        row = {"regime": regime, "feature_set": fs, "target": t.cohort, "target_display": t.display, "role": t.role,
               "order": t.order, "n": len(yt), "clinical_covariates": " ".join(cols) or "none",
               "signature_auroc": sc["auroc"], "signature_brier": sc["brier"]}
        p_comb = None
        if p_clin is not None:
            csc = lb.score_predictions(yt, p_clin, n_boot, lb.seed_for("bootstrap_clinical", regime, t.cohort))
            row.update({"clinical_auroc": csc["auroc"], "clinical_auroc_lo": csc["auroc_lo"],
                        "clinical_auroc_hi": csc["auroc_hi"], "clinical_auprc": csc["auprc"],
                        "clinical_brier": csc["brier"], "clinical_fitted_auroc": lb.roc_auc_score(yt, p_fit)})
            row.update(lb.compare_predictions(yt, p, p_clin, n_boot, lb.seed_for("compare", regime, fs, t.cohort)))
            # the clinical covariates plus the frozen score, cross validated on the same folds as the clinical model
            # so the two models differ only by the frozen score
            both = np.column_stack([Xc.to_numpy(dtype=float), logit(p)])
            p_comb = lb.cv_logistic(both, yt, c_clin, lb.seed_for("clinical_cv", t.cohort))
            comb = lb.compare_predictions(yt, p_comb, p_clin, n_boot, lb.seed_for("combined", regime, fs, t.cohort))
            row.update({"combined_auroc": lb.roc_auc_score(yt, p_comb),
                        "combined_delta_auroc": comb["delta_auroc"], "combined_delta_auroc_lo": comb["delta_auroc_lo"],
                        "combined_delta_auroc_hi": comb["delta_auroc_hi"], "combined_delong_p": comb["delong_p"]})
        out["clinical"].append(row)
        # the predictions for every person, which the later stages read
        out["pred"].append(pd.DataFrame({
            "regime": regime, "feature_set": fs, "target": t.cohort, "subject": lt.index, "label": yt,
            "p_signature": p, "p_clinical": p_clin if p_clin is not None else np.nan,
            "p_combined": p_comb if p_comb is not None else np.nan}))
        out["log"].append(f"  {t.cohort}: AUROC {sc['auroc']:.3f} ({sc['auroc_lo']:.3f} to {sc['auroc_hi']:.3f}), "
                          f"permutation p {perm_p:.3f}")
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="zero shot transfer of the source signatures")
    parser.add_argument("--jobs", type=int, default=1, help="number of worker processes (default: 1)")
    args = parser.parse_args()

    ################## one block per regime and feature set ##################
    # the gene level blocks take most of the time
    # the elastic net is fitted 1,066 times in each, 1,025 of them in the nested cross validation
    tasks = [(regime, fs) for regime in lb.settings()["regimes"] for fs in lb.FEATURE_SETS]
    if args.jobs > 1:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            blocks = []
            for res in pool.map(run_block, tasks):
                blocks.append(res)
                for line in res["log"]:
                    lb.say(STAGE, line)
    else:
        blocks = []
        for task in tasks:
            res = run_block(task)
            blocks.append(res)
            for line in res["log"]:
                lb.say(STAGE, line)

    ################## tables ##################
    def gather(key):
        return [row for b in blocks for row in b[key]]

    perf = pd.DataFrame(gather("perf"))
    # q values over all the scores of each table
    perf["perm_q"] = lb.bh_adjust(perf["perm_p"])
    clin = pd.DataFrame(gather("clinical"))
    for col in ["delong_p", "combined_delong_p"]:
        if col in clin.columns:
            clin[col.replace("_p", "_q")] = lb.bh_adjust(clin[col])
    lb.write_csv(perf, "transfer_performance.csv")
    lb.write_csv(clin, "clinical_comparison.csv")
    lb.write_csv(pd.DataFrame(gather("model")), "source_models.csv")
    weights = pd.DataFrame(gather("weights"))
    # rank every module by its absolute weight inside its model
    weights["abs_rank"] = weights.groupby(["regime", "feature_set"])["weight"].transform(
        lambda s: s.abs().rank(ascending=False, method="first"))
    lb.write_csv(weights, "module_weights.csv")

    os.makedirs(lb.PREDICTIONS_DIR, exist_ok=True)
    pd.concat(gather("pred"), ignore_index=True).to_csv(os.path.join(lb.PREDICTIONS_DIR, "transfer_predictions.csv"),
                                                        index=False, lineterminator="\n")
    lb.write_parquet(pd.concat(gather("null"), ignore_index=True), os.path.join(lb.NULLS_DIR, "permutation_null.parquet"))
    lb.say(STAGE, f"{len(perf)} source and target scores written to results/transfer_performance.csv")
