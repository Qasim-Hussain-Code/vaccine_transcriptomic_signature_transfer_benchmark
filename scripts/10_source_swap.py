#!/usr/bin/env python3
# train the signatures on each influenza cohort in turn and score them, frozen, on the other influenza cohorts
# at day 0 and day 7 stage 04 trains on CHI 2009 only
# that cohort also got the pandemic H1N1 vaccine and had its titers measured on day 70
# so a failed positive control there could come from that one cohort
# here every influenza cohort with enough people takes a turn as the source at day 0 and day 7
# these are the only regimes where more than one influenza cohort has enough people
# every random step uses the seed of the same step in stages 04 and 09
# so with CHI 2009 as the source we should get their numbers back, and we check that we do
#
# usage:
#   python scripts/10_source_swap.py
#   python scripts/10_source_swap.py --jobs 4
import argparse
import os
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning

# the stages import lib_bench from this folder, also when python runs with -I
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_bench as lb

STAGE = "10_source_swap"
# the same number of label permutations for the mean over the targets as in stage 09
N_POOLED_PERM = 20000


def influenza_cohorts(regime):
    # the influenza cohorts of a regime with enough high and low responders, in the order of the other tables
    t = lb.regime_table()
    t = t.loc[(t["regime"] == regime) & (t["vaccine_group"] == "influenza") & t["evaluable"]]
    return t.sort_values("order").reset_index(drop=True)


def fits_at_limit(caught):
    # python prints a warning only once for each place in the code that raises it
    # so we count the convergence warnings ourselves
    # any other warning is printed again, every time it comes up
    n = 0
    for w in caught:
        if issubclass(w.category, ConvergenceWarning):
            n += 1
        else:
            warnings.showwarning(w.message, w.category, w.filename, w.lineno)
    return n


def run_block(task):
    # one regime, one source and one feature set, the source model and every other influenza cohort of that regime
    regime, source, fs = task
    cfg = lb.settings()
    n_boot, n_perm = int(cfg["bootstrap"]), int(cfg["permutations"])
    cohorts = influenza_cohorts(regime)
    display = dict(zip(cohorts["cohort"], cohorts["display"]))
    main = source == cfg["regimes"][regime]["source"]

    ################## train on this source ##################
    # a fit that does not converge gives a warning, and we count those fits
    # once for the source model with its choice of C, and once for the nested cross validation
    # the elastic net only warns when a fit reaches its iteration limit
    # the ridge models also warn when their line search fails
    Xs, ls = lb.load_regime(source, regime, fs)
    ys = ls["label"].astype(int).to_numpy()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model = lb.SourceModel(fs, lb.seed_for("source_model", regime, fs)).fit(Xs, ys)
    model_at_limit = fits_at_limit(caught)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        nested = lb.nested_cv_auc(Xs, ys, fs, lb.seed_for("nested", regime, fs))
    nested_at_limit = fits_at_limit(caught)
    # every fit of the source model, one per value of C, fold and repeat, and the final one
    fits = len(model.spec["C_grid"]) * model.folds * model.repeats + 1
    w = model.weights()
    src = {"regime": regime, "feature_set": fs, "source": source, "source_display": display[source], "main_source": main,
           "n": len(ys), "n_high": int(ys.sum()), "n_low": int(len(ys) - ys.sum()), "C": model.C,
           "features_nonzero": int((w.abs() > 0).sum()), "cv_auroc_at_C": model.cv_auc, "nested_cv_auroc": nested,
           "model_fits": fits, "model_fits_at_iteration_limit": model_at_limit,
           "nested_fits": fits * model.folds * int(cfg["nested_cv_repeats"]),
           "nested_fits_at_iteration_limit": nested_at_limit}

    ################## score the frozen model on the other influenza cohorts ##################
    rows, boots, perms = [], [], []
    for t in cohorts.itertuples(index=False):
        if t.cohort == source:
            continue
        Xt, lt = lb.load_regime(t.cohort, regime, fs)
        yt = lt["label"].astype(int).to_numpy()
        p = model.predict(Xt)
        auc = lb.roc_auc_score(yt, p)
        idx, n_pos = lb.boot_matrix(yt, n_boot, lb.seed_for("bootstrap", regime, fs, t.cohort))
        aucs = lb.auc_rows(p[idx], n_pos)
        lo, hi = lb.percentile_ci(aucs)
        null = lb.permutation_aucs(yt, p, n_perm, lb.seed_for("permutation", regime, fs, t.cohort))
        rows.append({"regime": regime, "day": int(cfg["regimes"][regime]["day"]), "feature_set": fs,
                     "source": source, "source_display": display[source], "main_source": main,
                     "target": t.cohort, "target_display": t.display, "n": len(yt), "n_high": int(yt.sum()),
                     "n_low": int(len(yt) - yt.sum()), "auroc": auc, "auroc_lo": lo, "auroc_hi": hi,
                     "perm_p": lb.permutation_p(null, auc)})
        boots.append(aucs)
        perms.append(lb.permutation_aucs(yt, p, N_POOLED_PERM, lb.seed_for("pooled_permutation", regime, fs, t.cohort)))

    ################## the mean over the targets of this source ##################
    # the targets are different people, so the mean of their draws is a draw of the mean, as in stage 09
    boot_mean = np.mean(boots, axis=0)
    perm_mean = np.mean(perms, axis=0)
    obs = float(np.mean([r["auroc"] for r in rows]))
    p_greater = lb.permutation_p(perm_mean, obs)
    p_less = lb.permutation_p(-perm_mean, -obs)
    src.update({"targets": " ".join(r["target"] for r in rows), "mean_auroc": obs,
                "mean_auroc_lo": float(np.percentile(boot_mean, 2.5)), "mean_auroc_hi": float(np.percentile(boot_mean, 97.5)),
                "permutations": N_POOLED_PERM, "null_lo": float(np.percentile(perm_mean, 2.5)),
                "null_hi": float(np.percentile(perm_mean, 97.5)), "perm_p_greater": p_greater, "perm_p_less": p_less,
                "perm_p_two_sided": min(1.0, 2 * min(p_greater, p_less))})
    return src, rows


def same_as_table(mine, stored):
    # the tables keep four significant digits, so we compare at that precision
    mine = np.array([float("%.4g" % v) for v in mine])
    return bool(np.array_equal(mine, np.asarray(stored, dtype=float)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="frozen transfer with each influenza cohort with enough people as the source in turn")
    parser.add_argument("--jobs", type=int, default=1, help="number of worker processes (default: 1)")
    args = parser.parse_args()

    ################## one block per regime, source and feature set ##################
    regimes = [r for r in lb.settings()["regimes"] if len(influenza_cohorts(r)) > 1]
    tasks = [(regime, source, fs) for regime in regimes for fs in lb.FEATURE_SETS
             for source in influenza_cohorts(regime)["cohort"]]
    if args.jobs > 1:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            blocks = list(pool.map(run_block, tasks))
    else:
        blocks = [run_block(task) for task in tasks]

    res = pd.DataFrame([row for _, rows in blocks for row in rows])
    res["perm_q"] = lb.bh_adjust(res["perm_p"])
    src = pd.DataFrame([s for s, _ in blocks])
    src["perm_q_greater"] = lb.bh_adjust(src["perm_p_greater"])
    src["perm_q_two_sided"] = lb.bh_adjust(src["perm_p_two_sided"])

    ################## with CHI 2009 as the source the numbers must be those of stages 04 and 09 ##################
    perf = pd.read_csv(os.path.join(lb.RESULTS_DIR, "transfer_performance.csv"))
    models = pd.read_csv(os.path.join(lb.RESULTS_DIR, "source_models.csv"))
    pooled = pd.read_csv(os.path.join(lb.RESULTS_DIR, "pooled_transfer.csv"))
    keys = ["regime", "feature_set", "target"]
    mine = res.loc[res["main_source"]].merge(perf, on=keys, suffixes=("", "_04"))
    mine_src = src.loc[src["main_source"]].merge(models, on=["regime", "feature_set"], suffixes=("", "_04"))
    mine_pool = src.loc[src["main_source"]].merge(pooled.loc[pooled["role"] == "positive_control"],
                                                  on=["regime", "feature_set"], suffixes=("", "_09"))
    # there must be rows to compare
    # empty tables would pass every check below
    n_main, n_main_src = int(res["main_source"].sum()), int(src["main_source"].sum())
    checks = [n_main > 0, n_main_src > 0, len(mine) == n_main, len(mine_src) == len(mine_pool) == n_main_src]
    checks += [same_as_table(mine[c], mine[c + "_04"]) for c in ["auroc", "auroc_lo", "auroc_hi", "perm_p"]]
    checks += [same_as_table(mine_src[c], mine_src[c + "_04"]) for c in ["C", "nested_cv_auroc"]]
    checks += [same_as_table(mine_pool[c], mine_pool[c + "_09"])
               for c in ["mean_auroc", "mean_auroc_lo", "mean_auroc_hi", "perm_p_greater", "perm_p_less"]]
    if not all(checks):
        lb.say(STAGE, "with CHI 2009 as the source the numbers differ from stages 04 and 09, please run those stages again")
        sys.exit(1)
    lb.say(STAGE, f"with CHI 2009 as the source the {len(mine)} scores and {len(mine_src)} source models match stages 04 and 09")

    ################## tables ##################
    lb.write_csv(res, "source_swap.csv")
    lb.write_csv(src, "source_swap_sources.csv")
    for r in src.itertuples(index=False):
        lb.say(STAGE, f"{r.regime} {r.feature_set} from {r.source}: nested cross validated AUROC {r.nested_cv_auroc:.3f}, "
                      f"mean AUROC over the other influenza cohorts {r.mean_auroc:.3f} (permutation p {r.perm_p_greater:.3f})")
    lb.say(STAGE, f"{int(src['model_fits_at_iteration_limit'].sum())} fits of the source models and "
                  f"{int(src['nested_fits_at_iteration_limit'].sum())} of {int(src['nested_fits'].sum())} fits "
                  f"in the nested cross validation stopped at the iteration limit")
    lb.say(STAGE, f"{len(res)} source and target scores written to results/source_swap.csv")
