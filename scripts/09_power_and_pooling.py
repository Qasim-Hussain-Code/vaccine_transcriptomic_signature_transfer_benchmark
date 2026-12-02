#!/usr/bin/env python3
# work out how large a transfer each target could have shown, and take the targets of one kind together
# the first table looks at every target on its own, with its numbers of high and low responders
# it gives the AUROC a frozen score needs for a one sided p of 0.05
# and the true AUROC that gets there in 80% of cohorts of that size, with the permutation test of stage 04
# it does the same at the stricter level a score needs to hold up after the correction
# the second table averages the AUROC over the influenza targets of a regime and over its heterologous targets
# the bootstrap draws of stage 04 and new label permutations are averaged over the targets draw by draw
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
# the pooled means get more permutations than a single target in stage 04
# so their p values move less from one seed to the next
N_POOLED_PERM = 20000


def u_tail(n1, n0):
    # exact chance under shuffled labels that the Mann Whitney U is at least u, for every u, without ties
    # the counts are built up one person at a time
    # the person with the largest score is either a high responder, who then beats every low responder,
    # or a low responder, who adds nothing
    f = np.zeros((n1 + 1, n0 + 1, n1 * n0 + 1))
    f[0, :, 0] = 1.0
    f[:, 0, 0] = 1.0
    for i in range(1, n1 + 1):
        for j in range(1, n0 + 1):
            f[i, j] = f[i, j - 1]
            f[i, j, j:] += f[i - 1, j, : n1 * n0 + 1 - j]
    prob = f[n1, n0] / f[n1, n0].sum()
    return np.cumsum(prob[::-1])[::-1]


def rejection_chance(tail, alpha, n_perm):
    # for every possible U, the chance that the permutation test of stage 04 gives p of alpha or below
    # with n_perm draws the p value is (1 + k) / (1 + n_perm), where k draws reach the observed AUROC
    # k follows a binomial distribution with the exact tail chance of the observed U
    k_max = int(np.floor(alpha * (1 + n_perm) - 1 + 1e-9))
    if k_max < 0:
        return np.zeros(len(tail))
    return stats.binom.cdf(k_max, n_perm, np.clip(tail, 0.0, 1.0))


def auroc_for_power(n1, n0, reject, seed):
    # the smallest true AUROC at which the test gives a low enough p in 80% of simulated cohorts of this size
    # the scores are normal with the same spread in both groups
    # a true AUROC A then means a shift of sqrt(2) * z(A) between the groups
    # the same random numbers are used for every A, which keeps the power curve from going down by chance
    rng = np.random.default_rng(seed)
    high = rng.standard_normal((N_SIM, n1))
    low = rng.standard_normal((N_SIM, n0))
    for a in GRID:
        shift = np.sqrt(2.0) * stats.norm.ppf(a)
        r = stats.rankdata(np.hstack([high + shift, low]), axis=1)
        u = np.rint(r[:, :n1].sum(axis=1) - n1 * (n1 + 1) / 2.0).astype(int)
        if np.mean(reject[u]) >= POWER:
            return float(a)
    return np.nan


# the frozen scores of stage 04 and the pairs that were scored
perf = pd.read_csv(os.path.join(lb.RESULTS_DIR, "transfer_performance.csv"))
pairs = lb.scored_pairs()
n_boot, n_perm = int(CFG["bootstrap"]), int(CFG["permutations"])

################## the AUROC each target could have shown ##################
# 0.05 is the level for one score on its own
# the stricter level is what a single real effect needs to hold up after the correction over all frozen scores
# with 1,000 permutations that level is only reached when no shuffle at all does as well as the observed score
strict = ALPHA / len(perf)
rows = []
for t in pairs.itertuples(index=False):
    n1, n0 = int(t.n_high), int(t.n_low)
    tail = u_tail(n1, n0)
    best = perf.loc[(perf["regime"] == t.regime) & (perf["target"] == t.cohort)].sort_values("auroc").iloc[-1]
    rows.append({"regime": t.regime, "target": t.cohort, "target_display": t.display, "role": t.role, "order": t.order,
                 "n": int(t.n), "n_high": n1, "n_low": n0, "permutations": n_perm,
                 "auroc_needed": float(np.argmax(tail <= ALPHA) / (n1 * n0)),
                 "auroc_80_power": auroc_for_power(n1, n0, rejection_chance(tail, ALPHA, n_perm),
                                                   lb.seed_for("power", t.regime, t.cohort, "nominal")),
                 "alpha_corrected": strict,
                 "auroc_80_power_corrected": auroc_for_power(n1, n0, rejection_chance(tail, strict, n_perm),
                                                             lb.seed_for("power", t.regime, t.cohort, "corrected")),
                 "best_observed_auroc": best["auroc"], "best_feature_set": best["feature_set"]})
detect = pd.DataFrame(rows)
lb.write_csv(detect, "detectable_auroc.csv")
for r in detect.itertuples(index=False):
    lb.say(STAGE, f"{r.regime} {r.target}: an AUROC of {r.auroc_needed:.2f} gives p 0.05 or below, "
                  f"a true AUROC of {r.auroc_80_power:.3f} gets there 80% of the time")

################## the targets of one kind taken together ##################
# with the seeds of stage 04 on the same predictions we get the bootstrap draws of stage 04 back exactly
# every target keeps its own draws, and we take the mean over the targets draw by draw
# the targets are different people, so their draws are independent and the mean of the draws is a draw of the mean
# the label permutations are drawn again, more of them this time, and averaged over the targets the same way
pred = pd.read_csv(os.path.join(lb.PREDICTIONS_DIR, "transfer_predictions.csv"), dtype={"subject": str})
pooled = []
for (regime, role, fs), grp in perf.groupby(["regime", "role", "feature_set"], sort=False):
    if len(grp) < 2:
        continue
    boots, perms, exact = [], [], []
    for t in grp.itertuples(index=False):
        p = pred.loc[(pred["regime"] == regime) & (pred["feature_set"] == fs) & (pred["target"] == t.target)]
        y = p["label"].astype(int).to_numpy()
        score = p["p_signature"].to_numpy(dtype=float)
        # the AUROC again from the predictions, the table of stage 04 rounds it to four digits
        exact.append(lb.roc_auc_score(y, score))
        idx, n_pos = lb.boot_matrix(y, n_boot, lb.seed_for("bootstrap", regime, fs, t.target))
        aucs = lb.auc_rows(score[idx], n_pos)
        # the draws must give back the interval of stage 04, or something has changed in between
        if not np.allclose(lb.percentile_ci(aucs), (t.auroc_lo, t.auroc_hi), atol=6e-4):
            lb.say(STAGE, f"{regime} {fs} {t.target}: the bootstrap does not match stage 04, please run stage 04 again")
            sys.exit(1)
        boots.append(aucs)
        perms.append(lb.permutation_aucs(y, score, N_POOLED_PERM, lb.seed_for("pooled_permutation", regime, fs, t.target)))
    boot_mean = np.mean(boots, axis=0)
    perm_mean = np.mean(perms, axis=0)
    obs = float(np.mean(exact))
    p_greater = lb.permutation_p(perm_mean, obs)
    p_less = lb.permutation_p(-perm_mean, -obs)
    pooled.append({"regime": regime, "role": role, "feature_set": fs, "targets": " ".join(grp["target"]),
                   "n_targets": len(grp), "subjects": int(grp["n"].sum()), "mean_auroc": obs,
                   "mean_auroc_lo": float(np.percentile(boot_mean, 2.5)), "mean_auroc_hi": float(np.percentile(boot_mean, 97.5)),
                   "permutations": N_POOLED_PERM,
                   "null_lo": float(np.percentile(perm_mean, 2.5)), "null_hi": float(np.percentile(perm_mean, 97.5)),
                   "perm_p_greater": p_greater, "perm_p_less": p_less, "perm_p_two_sided": min(1.0, 2 * min(p_greater, p_less))})
pooled = pd.DataFrame(pooled)
pooled["perm_q_greater"] = lb.bh_adjust(pooled["perm_p_greater"])
pooled["perm_q_two_sided"] = lb.bh_adjust(pooled["perm_p_two_sided"])
lb.write_csv(pooled, "pooled_transfer.csv")
lb.say(STAGE, f"{len(pooled)} pooled scores written to results/pooled_transfer.csv")
