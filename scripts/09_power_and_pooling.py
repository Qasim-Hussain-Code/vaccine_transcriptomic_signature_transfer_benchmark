#!/usr/bin/env python3
# how large a transfer each target could have shown, and the targets of one kind taken together
# the first table gives, for the number of high and low responders of every target, the AUROC a frozen score needs
# for a one sided permutation p of 0.05 or below, and the true AUROC that gets there in 80% of cohorts of that size
# the second table averages the AUROC over the influenza targets of a regime and over its heterologous targets,
# with the bootstrap and the label permutations of stage 04 averaged draw by draw over the targets
#
# usage:
#   python scripts/09_power_and_pooling.py
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

# the stages import lib_bench from this folder, also when python runs with -I
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_bench as lb

STAGE = "09_power_and_pooling"
CFG = lb.settings()
ALPHA = 0.05
POWER = 0.8
N_SIM = 20000
GRID = np.round(np.arange(0.5, 1.0, 0.005), 3)


def u_distribution(n1, n0):
    # exact null distribution of the Mann Whitney U for n1 high and n0 low responders without ties
    # built up one person at a time: the person with the largest score is either a high responder,
    # who then beats every low responder, or a low responder, who adds nothing
    f = np.zeros((n1 + 1, n0 + 1, n1 * n0 + 1))
    f[0, :, 0] = 1.0
    f[:, 0, 0] = 1.0
    for i in range(1, n1 + 1):
        for j in range(1, n0 + 1):
            f[i, j] = f[i, j - 1]
            f[i, j, j:] += f[i - 1, j, : n1 * n0 + 1 - j]
    return f[n1, n0] / f[n1, n0].sum()


def auroc_needed(n1, n0, alpha):
    # the smallest AUROC whose one sided p is alpha or below
    prob = u_distribution(n1, n0)
    tail = np.cumsum(prob[::-1])[::-1]
    return float(np.argmax(tail <= alpha) / (n1 * n0))


def auroc_for_power(n1, n0, needed, seed):
    # the smallest true AUROC that reaches the needed AUROC in 80% of simulated cohorts of this size
    # scores are normal with the same spread in both groups, so a true AUROC A means a shift of sqrt(2) * z(A)
    # the same random numbers are used for every A, which keeps the power curve from going down by chance
    rng = np.random.default_rng(seed)
    high = rng.standard_normal((N_SIM, n1))
    low = rng.standard_normal((N_SIM, n0))
    for a in GRID:
        shift = np.sqrt(2.0) * stats.norm.ppf(a)
        r = stats.rankdata(np.hstack([high + shift, low]), axis=1)
        auc = (r[:, :n1].sum(axis=1) - n1 * (n1 + 1) / 2.0) / (n1 * n0)
        if np.mean(auc >= needed - 1e-12) >= POWER:
            return float(a)
    return np.nan


perf = pd.read_csv(os.path.join(lb.RESULTS_DIR, "transfer_performance.csv"))
pairs = lb.scored_pairs()

################## the AUROC each target could have shown ##################
# 0.05 is the level for one score on its own
# the stricter level is what a single real effect needs to hold up after the correction over all frozen scores
n_scores = len(perf)
strict = ALPHA / n_scores
rows = []
for t in pairs.itertuples(index=False):
    n1, n0 = int(t.n_high), int(t.n_low)
    needed, needed_strict = auroc_needed(n1, n0, ALPHA), auroc_needed(n1, n0, strict)
    best = perf.loc[(perf["regime"] == t.regime) & (perf["target"] == t.cohort)].sort_values("auroc").iloc[-1]
    rows.append({"regime": t.regime, "target": t.cohort, "target_display": t.display, "role": t.role, "order": t.order,
                 "n": int(t.n), "n_high": n1, "n_low": n0,
                 "auroc_needed": needed,
                 "auroc_80_power": auroc_for_power(n1, n0, needed, lb.seed_for("power", t.regime, t.cohort, "nominal")),
                 "alpha_corrected": strict, "auroc_needed_corrected": needed_strict,
                 "auroc_80_power_corrected": auroc_for_power(n1, n0, needed_strict,
                                                             lb.seed_for("power", t.regime, t.cohort, "corrected")),
                 "best_observed_auroc": best["auroc"], "best_feature_set": best["feature_set"]})
detect = pd.DataFrame(rows)
lb.write_csv(detect, "detectable_auroc.csv")
for r in detect.itertuples(index=False):
    lb.say(STAGE, f"{r.regime} {r.target}: an AUROC of {r.auroc_needed:.2f} gives p 0.05 or below, "
                  f"a true AUROC of {r.auroc_80_power:.3f} gets there 80% of the time")

################## the targets of one kind taken together ##################
# the bootstrap and permutation draws of stage 04 come back exactly when its seeds are used on the same predictions,
# so every target keeps its own draws and the mean over the targets is taken draw by draw
# the targets are different people, so their draws are independent and the mean of the draws is a draw of the mean
pred = pd.read_csv(os.path.join(lb.PREDICTIONS_DIR, "transfer_predictions.csv"), dtype={"subject": str})
null = pd.read_parquet(os.path.join(lb.NULLS_DIR, "permutation_null.parquet"))
n_boot, n_perm = int(CFG["bootstrap"]), int(CFG["permutations"])
pooled = []
for (regime, role, fs), grp in perf.groupby(["regime", "role", "feature_set"], sort=False):
    if len(grp) < 2:
        continue
    boots, perms, exact = [], [], []
    for t in grp.itertuples(index=False):
        p = pred.loc[(pred["regime"] == regime) & (pred["feature_set"] == fs) & (pred["target"] == t.target)]
        y = p["label"].astype(int).to_numpy()
        # the AUROC again from the predictions, the table of stage 04 rounds it to four digits
        exact.append(lb.roc_auc_score(y, p["p_signature"]))
        idx, n_pos = lb.boot_matrix(y, n_boot, lb.seed_for("bootstrap", regime, fs, t.target))
        aucs = lb.auc_rows(p["p_signature"].to_numpy(dtype=float)[idx], n_pos)
        perm = lb.permutation_aucs(y, p["p_signature"].to_numpy(dtype=float), n_perm,
                                   lb.seed_for("permutation", regime, fs, t.target))
        # the draws must give back the interval and the stored null of stage 04, or something has changed in between
        stored = null.loc[(null["regime"] == regime) & (null["feature_set"] == fs) & (null["target"] == t.target),
                          "auroc"].to_numpy(dtype=float)
        if not np.allclose(lb.percentile_ci(aucs), (t.auroc_lo, t.auroc_hi), atol=6e-4) or not np.allclose(perm, stored, atol=1e-6):
            lb.say(STAGE, f"{regime} {fs} {t.target}: the draws do not match stage 04, please run stage 04 again")
            sys.exit(1)
        boots.append(aucs)
        perms.append(perm)
    boot_mean = np.mean(boots, axis=0)
    perm_mean = np.mean(perms, axis=0)
    obs = float(np.mean(exact))
    p_greater = lb.permutation_p(perm_mean, obs)
    p_less = lb.permutation_p(-perm_mean, -obs)
    pooled.append({"regime": regime, "role": role, "feature_set": fs, "targets": " ".join(grp["target"]),
                   "n_targets": len(grp), "subjects": int(grp["n"].sum()), "mean_auroc": obs,
                   "mean_auroc_lo": float(np.percentile(boot_mean, 2.5)), "mean_auroc_hi": float(np.percentile(boot_mean, 97.5)),
                   "null_lo": float(np.percentile(perm_mean, 2.5)), "null_hi": float(np.percentile(perm_mean, 97.5)),
                   "perm_p_greater": p_greater, "perm_p_less": p_less, "perm_p_two_sided": min(1.0, 2 * min(p_greater, p_less))})
pooled = pd.DataFrame(pooled)
pooled["perm_q_greater"] = lb.bh_adjust(pooled["perm_p_greater"])
pooled["perm_q_two_sided"] = lb.bh_adjust(pooled["perm_p_two_sided"])
lb.write_csv(pooled, "pooled_transfer.csv")
lb.say(STAGE, f"{len(pooled)} pooled scores written to results/pooled_transfer.csv")
