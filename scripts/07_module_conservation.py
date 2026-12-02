#!/usr/bin/env python3
# work out how each module relates to the response inside every cohort
# and whether that direction is the same as in the source
# the effect is the rank biserial correlation, 2 * AUROC - 1
# 0 means no relation, and the sign gives the direction
# this stage looks at the target labels on purpose
# it describes the cohorts and is not part of the frozen transfer
# the one exception is the last table, where the strongest single module of the source is scored, frozen, in the targets
#
# usage:
#   python scripts/07_module_conservation.py
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

# the stages import lib_bench from this folder, also when python runs with -I
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_bench as lb

STAGE = "07_module_conservation"
CFG = lb.settings()
COLLECTIONS = ["btm", "hallmark"]
N_PERM = int(CFG["permutations"])
N_BOOT = int(CFG["bootstrap"])
# how many of the modules with the largest source weights go into the conservation table
TOP = 15


def effects(X, y):
    # rank biserial correlation of every module at once, through the rank sums of the high responders
    # the rank sums are whole or half numbers, so an AUROC of exactly 0.5 gives an effect of exactly 0
    r = stats.rankdata(X, axis=0)
    n1 = int(y.sum())
    n0 = len(y) - n1
    auc = (r[y == 1].sum(axis=0) - n1 * (n1 + 1) / 2.0) / (n1 * n0)
    return 2 * auc - 1


def shuffled_effects(X, y, seed):
    # the same effects with the labels shuffled, one row per shuffle
    rng = np.random.default_rng(seed)
    r = stats.rankdata(X, axis=0)
    n = len(y)
    n1 = int(y.sum())
    pick = np.argsort(rng.random((N_PERM, n)), axis=1)[:, :n1]
    high = np.zeros((N_PERM, n))
    np.put_along_axis(high, pick, 1.0, axis=1)
    auc = (high @ r - n1 * (n1 + 1) / 2.0) / (n1 * (n - n1))
    return 2 * auc - 1


def spearman_rows(a, B):
    # Spearman correlation of the vector a with every row of B
    ra = stats.rankdata(a)
    rb = stats.rankdata(B, axis=1)
    ra = (ra - ra.mean()) / ra.std()
    rb = (rb - rb.mean(axis=1, keepdims=True)) / rb.std(axis=1, keepdims=True)
    return (rb * ra).mean(axis=1)


# the scored pairs, and the module weights of the source models of stage 04
pairs = lb.scored_pairs()
weights = pd.read_csv(os.path.join(lb.RESULTS_DIR, "module_weights.csv"))

################## effect of every module in every cohort ##################
rows = []
for regime, spec in CFG["regimes"].items():
    here = [(spec["source"], "source")] + [(t.cohort, t.role) for t in pairs.loc[pairs["regime"] == regime].itertuples()]
    for coll in COLLECTIONS:
        for cohort, role in here:
            X, lab = lb.load_regime(cohort, regime, coll)
            y = lab["label"].astype(int).to_numpy()
            for module, e in zip(X.columns, effects(X.to_numpy(dtype=float), y)):
                rows.append({"regime": regime, "collection": coll, "cohort": cohort, "role": role,
                             "module": module, "n": len(y), "effect": e})
assoc = pd.DataFrame(rows)
lb.write_csv(assoc, "module_associations.csv")

################## how much the modules relate to the label inside each cohort ##################
# two summaries over all modules, each set against 1,000 shuffles of the labels of that cohort
# the mean squared effect picks up many weak relations
# the largest absolute effect picks up one strong module
# we keep the shuffles, so the agreement with the source below can use them as well
signal, shuffles = [], {}
for regime, spec in CFG["regimes"].items():
    here = [(spec["source"], "source")] + [(t.cohort, t.role) for t in pairs.loc[pairs["regime"] == regime].itertuples()]
    for coll in COLLECTIONS:
        for cohort, role in here:
            X, lab = lb.load_regime(cohort, regime, coll)
            y = lab["label"].astype(int).to_numpy()
            e = effects(X.to_numpy(dtype=float), y)
            null = shuffled_effects(X.to_numpy(dtype=float), y, lb.seed_for("module_signal", regime, coll, cohort))
            shuffles[(regime, coll, cohort)] = pd.DataFrame(null, columns=X.columns)
            ms, ms_null = float(np.mean(e ** 2)), np.mean(null ** 2, axis=1)
            mx, mx_null = float(np.max(np.abs(e))), np.max(np.abs(null), axis=1)
            signal.append({"regime": regime, "collection": coll, "cohort": cohort, "role": role, "n": len(y),
                           "n_high": int(y.sum()), "modules": len(e),
                           "mean_sq_effect": ms, "mean_sq_null_median": float(np.median(ms_null)),
                           "mean_sq_p": lb.permutation_p(ms_null, ms),
                           "max_abs_effect": mx, "max_abs_module": X.columns[int(np.argmax(np.abs(e)))],
                           "max_abs_null_median": float(np.median(mx_null)), "max_abs_p": lb.permutation_p(mx_null, mx)})
signal = pd.DataFrame(signal)
signal["mean_sq_q"] = lb.bh_adjust(signal["mean_sq_p"])
signal["max_abs_q"] = lb.bh_adjust(signal["max_abs_p"])
lb.write_csv(signal, "module_signal.csv")

################## agreement with the source over all modules ##################
# the modules overlap and move together, so the usual test of a correlation would be too optimistic
# we set it against the same shuffles of the target labels instead
conc = []
for (regime, coll), grp in assoc.groupby(["regime", "collection"], sort=False):
    src = grp.loc[grp["role"] == "source"].set_index("module")["effect"]
    for cohort, g in grp.loc[grp["role"] != "source"].groupby("cohort", sort=False):
        tgt = g.set_index("module")["effect"].loc[src.index]
        rho, _ = stats.spearmanr(src, tgt)
        # the shuffled effects in the module order of the source, like the observed ones
        null = spearman_rows(src.to_numpy(), shuffles[(regime, coll, cohort)][src.index].to_numpy())
        conc.append({"regime": regime, "collection": coll, "target": cohort, "role": g["role"].iloc[0],
                     "modules": len(src), "spearman_rho": rho, "same_sign_fraction": float(np.mean(np.sign(src) == np.sign(tgt))),
                     "rho_null_sd": float(np.std(null)), "rho_null_lo": float(np.percentile(null, 2.5)),
                     "rho_null_hi": float(np.percentile(null, 97.5)),
                     "rho_perm_p": lb.permutation_p(np.abs(null), abs(rho))})
conc = pd.DataFrame(conc)
conc["rho_perm_q"] = lb.bh_adjust(conc["rho_perm_p"])
lb.write_csv(conc, "module_concordance.csv")

################## the top source modules, conserved or not ##################
# the rows are the modules with the largest absolute weights in the source model
# a module counts as conserved when its effect has the same sign as in the source in every scored target of the regime
# we use the sign of the effect and not the sign of the weight
# next to the other modules of the model, a weight can point the other way from the module's own effect in the source
out = []
for (regime, coll), w in weights.groupby(["regime", "feature_set"], sort=False):
    top = w.loc[w["abs_rank"] <= TOP].sort_values("abs_rank")
    eff = assoc.loc[(assoc["regime"] == regime) & (assoc["collection"] == coll)]
    wide = eff.pivot_table(index="module", columns="cohort", values="effect")
    source = eff.loc[eff["role"] == "source", "cohort"].iloc[0]
    targets = [c for c in eff.loc[eff["role"] != "source", "cohort"].unique()]
    for r in top.itertuples(index=False):
        src_effect = wide.loc[r.module, source]
        signs = np.sign(wide.loc[r.module, targets].to_numpy()) == np.sign(src_effect)
        row = {"regime": regime, "collection": coll, "module": r.module, "weight": r.weight, "abs_rank": int(r.abs_rank),
               "source_effect": src_effect, "weight_matches_effect": bool(np.sign(r.weight) == np.sign(src_effect)),
               "targets_same_sign": int(signs.sum()), "targets": len(targets),
               "conserved": bool(signs.all()) and src_effect != 0}
        for c in wide.columns:
            row[f"effect_{c}"] = wide.loc[r.module, c]
        out.append(row)
lb.write_csv(pd.DataFrame(out), "module_conservation.csv")

################## the simplest signature, one module ##################
# the module with the largest absolute effect in the source, scored in each target with the sign it had in the source
# only the source picks the module and its sign
# so this is a frozen transfer, like the models of stage 04
single = []
for (regime, coll), grp in assoc.groupby(["regime", "collection"], sort=False):
    src = grp.loc[grp["role"] == "source"].set_index("module")["effect"]
    module = src.abs().idxmax()
    sign = 1.0 if src[module] > 0 else -1.0
    for t in pairs.loc[pairs["regime"] == regime].itertuples(index=False):
        X, lab = lb.load_regime(t.cohort, regime, coll)
        y = lab["label"].astype(int).to_numpy()
        score = sign * X[module].to_numpy(dtype=float)
        auc = lb.roc_auc_score(y, score)
        idx, n_pos = lb.boot_matrix(y, N_BOOT, lb.seed_for("single_module_boot", regime, coll, t.cohort))
        lo, hi = lb.percentile_ci(lb.auc_rows(score[idx], n_pos))
        null = lb.permutation_aucs(y, score, N_PERM, lb.seed_for("single_module_perm", regime, coll, t.cohort))
        single.append({"regime": regime, "collection": coll, "module": module, "source": grp.loc[grp["role"] == "source", "cohort"].iloc[0],
                       "source_effect": src[module], "target": t.cohort, "target_display": t.display, "role": t.role,
                       "order": t.order, "n": len(y), "n_high": int(y.sum()), "auroc": auc, "auroc_lo": lo, "auroc_hi": hi,
                       "perm_p": lb.permutation_p(null, auc)})
single = pd.DataFrame(single)
single["perm_q"] = lb.bh_adjust(single["perm_p"])
lb.write_csv(single, "single_module_transfer.csv")
lb.say(STAGE, f"module effects for {assoc['cohort'].nunique()} cohorts over {assoc['regime'].nunique()} regimes written to results/")
lb.say(STAGE, f"{len(single)} single module scores written to results/single_module_transfer.csv")
