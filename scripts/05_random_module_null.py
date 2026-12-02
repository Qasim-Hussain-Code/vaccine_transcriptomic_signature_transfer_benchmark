#!/usr/bin/env python3
# swap the curated gene sets for random gene modules of the same sizes, as a null for the curated sets
# each draw replaces every BTM module and every Hallmark pathway by the same number of random genes of the universe
# then it trains and scores them like stage 04
# this shows what any gene sets of these sizes give
#
# usage:
#   python scripts/05_random_module_null.py
#   python scripts/05_random_module_null.py --jobs 4
#   python scripts/05_random_module_null.py --tables-only
import argparse
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy import sparse

# the stages import lib_bench from this folder, also when python runs with -I
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_bench as lb

STAGE = "05_random_module_null"
COLLECTIONS = ["btm", "hallmark"]
DATA = {}


def load_data():
    # sample scores, samples and labels of every cohort we need, read once per process
    cfg = lb.settings()
    pairs = lb.scored_pairs()
    needed = sorted(set(pairs["cohort"]) | {spec["source"] for spec in cfg["regimes"].values()})
    DATA["universe"] = pd.read_csv(os.path.join(lb.FEATURES_DIR, "universe.csv"), dtype=str)["gene_id"].tolist()
    DATA["modules"] = {c: lb.read_json(os.path.join(lb.FEATURES_DIR, f"modules_{c}.json")) for c in COLLECTIONS}
    DATA["pairs"] = pairs
    DATA["needed"] = needed
    DATA["z"] = {c: pd.read_parquet(lb.feature_path(c, "z.parquet")) for c in needed}
    DATA["samples"] = {c: lb.load_samples(c) for c in needed}
    labels = {}
    for regime, spec in cfg["regimes"].items():
        for c in [spec["source"]] + pairs.loc[pairs["regime"] == regime, "cohort"].tolist():
            labels[(regime, c)] = pd.read_csv(lb.feature_path(c, f"{regime}_labels.csv"), dtype={"subject": str})
    DATA["labels"] = labels


def random_matrix(sizes, rng, n_genes):
    # one random gene set per curated module, of the same size
    # a gene is drawn at most once inside a set
    rows, cols, vals = [], [], []
    for r, size in enumerate(sizes):
        hit = rng.choice(n_genes, size=size, replace=False)
        rows += [r] * size
        cols += hit.tolist()
        vals += [1.0 / size] * size
    return sparse.csr_matrix((vals, (rows, cols)), shape=(len(sizes), n_genes))


def run_draw(draw):
    # one draw for both collections, scored in every regime and target
    # with one process the data are read here, on the first draw
    if not DATA:
        load_data()
    cfg = lb.settings()
    rows = []
    for coll in COLLECTIONS:
        # the seed comes from the collection and the draw, so a draw gives the same genes in any process
        rng = np.random.default_rng(lb.seed_for("random_modules", coll, draw))
        m = random_matrix([len(v) for v in DATA["modules"][coll].values()], rng, len(DATA["universe"]))
        names = [f"random_{i + 1}" for i in range(m.shape[0])]
        scores = {c: pd.DataFrame(m @ DATA["z"][c].to_numpy(dtype=float), index=names, columns=DATA["z"][c].columns)
                  for c in DATA["needed"]}
        for regime, spec in cfg["regimes"].items():
            day = int(spec["day"])
            src = spec["source"]
            ls = DATA["labels"][(regime, src)]
            Xs = lb.subject_features(scores[src], DATA["samples"][src], ls["subject"].tolist(), day)
            model = lb.SourceModel(coll, lb.seed_for("random_model", coll, draw, regime)).fit(Xs, ls["label"].astype(int))
            for t in DATA["pairs"].loc[DATA["pairs"]["regime"] == regime].itertuples(index=False):
                lt = DATA["labels"][(regime, t.cohort)]
                Xt = lb.subject_features(scores[t.cohort], DATA["samples"][t.cohort], lt["subject"].tolist(), day)
                rows.append({"draw": draw, "collection": coll, "regime": regime, "target": t.cohort, "role": t.role,
                             "auroc": lb.roc_auc_score(lt["label"].astype(int), model.predict(Xt))})
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="random gene modules of the same sizes as the curated ones")
    parser.add_argument("--jobs", type=int, default=1, help="number of worker processes (default: 1)")
    parser.add_argument("--tables-only", action="store_true",
                        help="skip the draws and write the table again from data/nulls/random_module_null.parquet")
    args = parser.parse_args()
    draws = int(lb.settings()["random_module_draws"])
    null_path = os.path.join(lb.NULLS_DIR, "random_module_null.parquet")
    t0 = time.time()

    ################## draws ##################
    if args.tables_only:
        null = pd.read_parquet(null_path)
        lb.say(STAGE, f"read {null['draw'].nunique()} draws from data/nulls/random_module_null.parquet")
    else:
        rows = []
        if args.jobs > 1:
            with ProcessPoolExecutor(max_workers=args.jobs, initializer=load_data) as pool:
                for i, res in enumerate(pool.map(run_draw, range(1, draws + 1)), start=1):
                    rows += res
                    if i % 10 == 0:
                        lb.say(STAGE, f"{i} of {draws} draws done, {time.time() - t0:.0f} s so far")
        else:
            for i in range(1, draws + 1):
                rows += run_draw(i)
                if i % 10 == 0:
                    lb.say(STAGE, f"{i} of {draws} draws done, {time.time() - t0:.0f} s so far")
        null = pd.DataFrame(rows)
        lb.write_parquet(null, null_path)

    ################## curated sets against the random ones ##################
    # we work out the curated AUROC again from the predictions of stage 04
    # its table rounds to four digits, and a rounded value would split the random draws that tie with it
    perf = pd.read_csv(os.path.join(lb.RESULTS_DIR, "transfer_performance.csv"))
    pred = pd.read_csv(os.path.join(lb.PREDICTIONS_DIR, "transfer_predictions.csv"), dtype={"subject": str})
    out = []
    for (coll, regime, target), grp in null.groupby(["collection", "regime", "target"], sort=False):
        cur = perf.loc[(perf["feature_set"] == coll) & (perf["regime"] == regime) & (perf["target"] == target)].iloc[0]
        p = pred.loc[(pred["feature_set"] == coll) & (pred["regime"] == regime) & (pred["target"] == target)]
        auc = lb.roc_auc_score(p["label"].astype(int), p["p_signature"])
        v = grp["auroc"].to_numpy(dtype=float)
        out.append({"regime": regime, "collection": coll, "target": target, "target_display": cur["target_display"],
                    "role": cur["role"], "order": cur["order"], "n": cur["n"], "curated_auroc": auc,
                    "random_mean": v.mean(), "random_sd": v.std(), "random_lo": np.percentile(v, 2.5),
                    "random_hi": np.percentile(v, 97.5), "draws": len(v),
                    "curated_percentile": 100.0 * np.mean(v < auc - 1e-9),
                    "empirical_p": lb.permutation_p(v, auc)})
    res = pd.DataFrame(out).sort_values(["regime", "collection", "order"])
    lb.write_csv(res, "random_module_null.csv")
    lb.say(STAGE, f"{draws} draws for {len(res)} regime, collection and target combinations in {time.time() - t0:.0f} s")
