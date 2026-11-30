#!/usr/bin/env python3
# how each module relates to the response inside every cohort, and whether that direction is the same as in the source
# the effect is the rank biserial correlation, 2 * AUROC - 1, so 0 is no relation and the sign gives the direction
# this stage looks at the target labels on purpose, it describes the cohorts and is not part of any prediction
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
# the modules with the largest source weights that go into the conservation table
TOP = 15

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
            for module in X.columns:
                auc = lb.roc_auc_score(y, X[module].to_numpy())
                rows.append({"regime": regime, "collection": coll, "cohort": cohort, "role": role,
                             "module": module, "n": len(y), "effect": 2 * auc - 1})
assoc = pd.DataFrame(rows)
lb.write_csv(assoc, "module_associations.csv")

################## agreement with the source over all modules ##################
conc = []
for (regime, coll), grp in assoc.groupby(["regime", "collection"], sort=False):
    src = grp.loc[grp["role"] == "source"].set_index("module")["effect"]
    for cohort, g in grp.loc[grp["role"] != "source"].groupby("cohort", sort=False):
        tgt = g.set_index("module")["effect"].loc[src.index]
        rho, _ = stats.spearmanr(src, tgt)
        conc.append({"regime": regime, "collection": coll, "target": cohort, "role": g["role"].iloc[0],
                     "modules": len(src), "spearman_rho": rho, "same_sign_fraction": float(np.mean(np.sign(src) == np.sign(tgt)))})
lb.write_csv(pd.DataFrame(conc), "module_concordance.csv")

################## the top source modules, conserved or not ##################
# a module counts as conserved when its effect has the sign of its source weight in every scored target of the regime
out = []
for (regime, coll), w in weights.groupby(["regime", "feature_set"], sort=False):
    top = w.loc[w["abs_rank"] <= TOP].sort_values("abs_rank")
    eff = assoc.loc[(assoc["regime"] == regime) & (assoc["collection"] == coll)]
    wide = eff.pivot_table(index="module", columns="cohort", values="effect")
    targets = [c for c in eff.loc[eff["role"] != "source", "cohort"].unique()]
    for r in top.itertuples(index=False):
        signs = np.sign(wide.loc[r.module, targets].to_numpy()) == np.sign(r.weight)
        row = {"regime": regime, "collection": coll, "module": r.module, "weight": r.weight, "abs_rank": int(r.abs_rank),
               "targets_same_sign": int(signs.sum()), "targets": len(targets), "conserved": bool(signs.all())}
        for c in wide.columns:
            row[f"effect_{c}"] = wide.loc[r.module, c]
        out.append(row)
lb.write_csv(pd.DataFrame(out), "module_conservation.csv")
lb.say(STAGE, f"module effects for {assoc['cohort'].nunique()} cohorts over {assoc['regime'].nunique()} regimes written to results/")
