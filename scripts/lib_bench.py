#!/usr/bin/env python3
# functions that all the python stages share
# on its own this file does nothing, the stages import it
import ast
import functools
import gzip
import hashlib
import json
import os
import zlib

import numpy as np
import pandas as pd
import yaml
from scipy import sparse, stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold


################## folders and settings ##################
REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CONFIG_DIR = os.path.join(REPO_DIR, "config")
RESULTS_DIR = os.path.join(REPO_DIR, "results")
FIGURES_DIR = os.path.join(REPO_DIR, "figures")
LOG_DIR = os.path.join(REPO_DIR, "logs")

# the data folder can also sit outside the repository
# run_all.sh --data-dir sets VTSB_DATA_DIR for that
DATA_DIR = os.environ.get("VTSB_DATA_DIR") or os.path.join(REPO_DIR, "data")
DOWNLOAD_DIR = os.path.join(DATA_DIR, "download")
PROCESSED_DIR = os.path.join(DATA_DIR, "processed")
FEATURES_DIR = os.path.join(DATA_DIR, "features")
PREDICTIONS_DIR = os.path.join(DATA_DIR, "predictions")
NULLS_DIR = os.path.join(DATA_DIR, "nulls")

FEATURE_SETS = ["btm", "hallmark", "genes"]
SET_NAMES = {"btm": "BTM modules", "hallmark": "Hallmark pathways", "genes": "gene level"}


def read_yaml(name):
    with open(os.path.join(CONFIG_DIR, name), encoding="utf-8") as fh:
        return yaml.safe_load(fh)


@functools.lru_cache(maxsize=None)
def settings():
    return read_yaml("analysis.yaml")


@functools.lru_cache(maxsize=None)
def cohort_table():
    return read_yaml("cohorts.yaml")["cohorts"]


def sources():
    return pd.read_csv(os.path.join(CONFIG_DIR, "sources.tsv"), sep="\t", dtype=str)


def download_file(name):
    return os.path.join(DOWNLOAD_DIR, name)


def say(stage, text):
    print(f"[{stage}] {text}", flush=True)


def seed_for(*parts):
    # every random step gets its own seed
    # we make it from the seed in config/analysis.yaml and the name of the step
    key = "|".join(str(p) for p in parts)
    return (int(settings()["seed"]) + zlib.crc32(key.encode("utf-8"))) % (2 ** 31 - 1)


################## files ##################
def md5sum(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write_csv(df, name, folder=RESULTS_DIR):
    # four significant digits are enough for every number we report
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, name)
    df.to_csv(path, index=False, float_format="%.4g", lineterminator="\n")
    return path


def write_parquet(df, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_parquet(path)


def write_json(obj, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1, sort_keys=True)


def read_json(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


################## GEO files ##################
def sample_records(lines):
    # one row per sample
    # each characteristic becomes a column, named after the text before its colon
    rows = {}
    n_char = 0
    for line in lines:
        if not line.startswith("!Sample_"):
            continue
        parts = line.split("\t")
        key = parts[0][len("!Sample_"):]
        vals = [v.strip().strip('"') for v in parts[1:]]
        if key == "characteristics_ch1":
            n_char += 1
            for j, v in enumerate(vals):
                if ":" in v:
                    name, x = v.split(":", 1)
                    name = name.strip()
                else:
                    name, x = f"characteristic_{n_char}", v
                rows.setdefault(name, [None] * len(vals))[j] = x.strip()
        elif key in ("geo_accession", "title", "source_name_ch1", "platform_id", "description"):
            # some fields have more than one line, we keep the first
            rows.setdefault(key, vals)
    return pd.DataFrame(rows).rename(columns={"geo_accession": "gsm"})


def read_series_matrix(path):
    # the sample records come first
    # the expression table follows, between two marker lines
    head = []
    table_line = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for i, line in enumerate(fh):
            if line.startswith("!series_matrix_table_begin"):
                table_line = i + 1
                break
            head.append(line.rstrip("\r\n"))
    samples = sample_records(head)
    expr = pd.read_csv(path, sep="\t", skiprows=table_line, index_col=0, compression="gzip", low_memory=False)
    expr = expr.loc[~expr.index.astype(str).str.startswith("!")]
    expr.index = expr.index.astype(str)
    expr = expr.apply(pd.to_numeric, errors="coerce")
    return samples, expr


def read_platform_annot(path):
    # GEO annot files have a header block and then one table of probes
    start = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for i, line in enumerate(fh):
            if line.startswith("!platform_table_begin"):
                start = i + 1
                break
    tab = pd.read_csv(path, sep="\t", skiprows=start, dtype=str, compression="gzip",
                      usecols=["ID", "Gene symbol", "Gene ID"], low_memory=False)
    return tab.loc[~tab["ID"].astype(str).str.startswith("!")]


################## gene ids ##################
class GeneMap:
    # current NCBI gene ids with their symbols
    # an old symbol is only used when it points to exactly one current gene
    def __init__(self, path):
        gi = pd.read_csv(path, sep="\t", dtype=str, compression="gzip",
                         usecols=["#tax_id", "GeneID", "Symbol", "Synonyms", "type_of_gene"])
        gi = gi.loc[gi["#tax_id"] == "9606"]
        self.id2sym = dict(zip(gi["GeneID"], gi["Symbol"]))
        n_sym = gi["Symbol"].value_counts()
        self.sym2id = {s: g for g, s in zip(gi["GeneID"], gi["Symbol"]) if n_sym[s] == 1}
        # HBD and a few other symbols belong to a protein coding gene and to a placeholder entry
        # for those we take the protein coding gene, when there is only one
        coding = gi.loc[gi["Symbol"].map(n_sym) > 1]
        coding = coding.loc[coding["type_of_gene"] == "protein-coding"]
        for s, grp in coding.groupby("Symbol"):
            if len(grp) == 1:
                self.sym2id[s] = grp["GeneID"].iloc[0]
        syn = {}
        for g, s in zip(gi["GeneID"], gi["Synonyms"].fillna("-")):
            if s == "-":
                continue
            for x in s.split("|"):
                syn.setdefault(x, set()).add(g)
        self.syn2id = {x: next(iter(ids)) for x, ids in syn.items() if len(ids) == 1 and x not in self.sym2id}

    def from_symbol(self, sym):
        if sym in self.sym2id:
            return self.sym2id[sym]
        return self.syn2id.get(sym)

    def resolve(self, gene_id=None, symbol=None):
        # the gene id when it is still current, the symbol otherwise
        if gene_id and gene_id in self.id2sym:
            return gene_id
        if symbol:
            return self.from_symbol(symbol)
        return None


def probes_to_genes(annot, genes):
    # probes that hit more than one gene are left out
    out = {}
    for probe, gid, sym in zip(annot["ID"], annot["Gene ID"].fillna(""), annot["Gene symbol"].fillna("")):
        gid, sym = gid.strip(), sym.strip()
        if "///" in gid or "///" in sym or (gid == "" and sym == ""):
            continue
        g = genes.resolve(gid or None, sym or None)
        if g is not None:
            out[str(probe)] = g
    return pd.Series(out, dtype=str)


def unigene_to_genes(path, probe_ids, genes):
    # the yellow fever platform names its probe sets after UniGene clusters, for example Hs.100043_at
    # NCBI keeps the last UniGene to gene table in its archive
    tab = pd.read_csv(path, sep="\t", dtype=str)
    tab.columns = ["GeneID", "UniGene"]
    tab = tab.loc[tab["GeneID"].isin(genes.id2sym)]
    per_cluster = tab.groupby("UniGene")["GeneID"].agg(lambda s: sorted(set(s)))
    out = {}
    for p in probe_ids:
        cluster = p[:-3] if p.endswith("_at") else p
        ids = per_cluster.get(cluster)
        if ids is not None and len(ids) == 1:
            out[p] = ids[0]
    return pd.Series(out, dtype=str)


def collapse_probes(expr, probe_map):
    # a gene is the mean of its probes inside each sample
    # no other sample is used
    keep = expr.index.intersection(probe_map.index)
    e = expr.loc[keep]
    return e.groupby(probe_map.loc[keep].values).mean()


################## gene sets ##################
def read_btm(path):
    # the module file is python source
    # we read the literals in it with ast and never run it
    # the modules are the largest dictionary in the file
    with open(path, encoding="utf-8") as fh:
        tree = ast.parse(fh.read())
    best = None
    for node in tree.body:
        if isinstance(node, ast.Assign) and isinstance(node.value, ast.Dict):
            d = ast.literal_eval(node.value)
            if best is None or len(d) > len(best):
                best = d
    return {str(k): [str(g) for g in v] for k, v in best.items()}


def read_gmt(path):
    # one gene set per line, its name first, then a description, then the genes
    out = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) > 2:
                out[parts[0]] = [g for g in parts[2:] if g]
    return out


def sets_to_ids(sets, genes):
    # gene symbols to current gene ids, the symbols we cannot place are dropped
    out = {}
    for name, members in sets.items():
        ids = {genes.from_symbol(s) for s in members}
        out[name] = sorted(g for g in ids if g is not None)
    return out


################## scores inside one sample ##################
def rank_normal(values):
    # rank the genes inside each sample (column) and turn the ranks into normal scores
    # nothing but the sample itself is used
    # so the scores of a sample do not depend on the other samples or cohorts
    r = stats.rankdata(values, axis=0, method="average")
    return stats.norm.ppf((r - 0.5) / values.shape[0])


def module_matrix(modules, universe):
    # sparse matrix of modules by genes where each row sums to one
    # multiplied with a gene by sample matrix it gives the mean of each module in each sample
    index = {g: i for i, g in enumerate(universe)}
    rows, cols, vals, names = [], [], [], []
    for name, members in modules.items():
        hit = [index[g] for g in members if g in index]
        if not hit:
            continue
        r = len(names)
        names.append(name)
        rows += [r] * len(hit)
        cols += hit
        vals += [1.0 / len(hit)] * len(hit)
    m = sparse.csr_matrix((vals, (rows, cols)), shape=(len(names), len(universe)))
    return m, names


################## pooled normalization for the leakage audit ##################
def quantile_normalize(values):
    # every column gets the same distribution, the mean of the sorted columns
    ref = np.sort(values, axis=0).mean(axis=1)
    r = stats.rankdata(values, axis=0, method="average")
    return np.interp(r - 1.0, np.arange(len(ref)), ref)


def combat(values, batch, covariates=None, max_iter=1000, tol=1e-4):
    # parametric empirical Bayes ComBat (Johnson, Li and Rabinovic 2007), written out in numpy
    # values are genes by samples, and batch has one label per sample
    # the effect of the covariates is kept
    # we take it out before the batch effect is estimated and put it back afterwards
    y = np.asarray(values, dtype=float)
    batch = np.asarray(batch)
    levels = list(dict.fromkeys(batch.tolist()))
    design_b = np.column_stack([(batch == b).astype(float) for b in levels])
    design = design_b if covariates is None else np.column_stack([design_b, np.asarray(covariates, dtype=float)])
    # standardize every gene with its mean and pooled variance from a fit of batch and covariates
    n = y.shape[1]
    n_b = design_b.sum(axis=0)
    beta = np.linalg.lstsq(design, y.T, rcond=None)[0]
    grand = (n_b / n) @ beta[:len(levels)]
    var_pooled = ((y - (design @ beta).T) ** 2).mean(axis=1)
    ok = var_pooled > 1e-12
    sd = np.sqrt(np.where(ok, var_pooled, 1.0))
    stand = np.repeat(grand[:, None], n, axis=1)
    if covariates is not None:
        stand = stand + (np.asarray(covariates, dtype=float) @ beta[len(levels):]).T
    s = (y - stand) / sd[:, None]

    # batch effects of each gene, then the priors over genes of each batch
    gamma_hat = np.vstack([s[:, batch == b].mean(axis=1) for b in levels])
    delta_hat = np.vstack([s[:, batch == b].var(axis=1, ddof=1) for b in levels])
    gamma_bar = gamma_hat.mean(axis=1)
    tau2 = gamma_hat.var(axis=1, ddof=1)
    m = delta_hat.mean(axis=1)
    v = delta_hat.var(axis=1, ddof=1)
    a_prior = (2 * v + m ** 2) / v
    b_prior = (m * v + m ** 3) / v

    # shrink the batch effects of every batch towards its priors, until the estimates stop changing
    out = s.copy()
    for i, b in enumerate(levels):
        cols = batch == b
        sb = s[:, cols]
        nb = sb.shape[1]
        g_old, d_old = gamma_hat[i].copy(), delta_hat[i].copy()
        for _ in range(max_iter):
            g_new = (nb * tau2[i] * gamma_hat[i] + d_old * gamma_bar[i]) / (nb * tau2[i] + d_old)
            d_new = (0.5 * ((sb - g_new[:, None]) ** 2).sum(axis=1) + b_prior[i]) / (nb / 2.0 + a_prior[i] - 1.0)
            change = max(np.max(np.abs(g_new - g_old) / np.maximum(np.abs(g_old), 1e-12)),
                         np.max(np.abs(d_new - d_old) / np.maximum(np.abs(d_old), 1e-12)))
            g_old, d_old = g_new, d_new
            if change < tol:
                break
        out[:, cols] = (sb - g_old[:, None]) / np.sqrt(d_old)[:, None]
    # back to the scale of the data, genes without any variance stay as they were
    out = out * sd[:, None] + stand
    out[~ok] = y[~ok]
    return out


################## models ##################
class SourceModel:
    # logistic regression trained on the source cohort only
    # the scaling, the gene filter and C all come from the source
    # the target is never looked at
    def __init__(self, kind, seed):
        cfg = settings()
        self.kind = kind
        self.seed = seed
        self.spec = cfg["gene_model"] if kind == "genes" else cfg["module_model"]
        self.folds = int(cfg["cv_folds"])
        self.repeats = int(cfg["cv_repeats"])

    def make(self, C):
        # the penalty comes from config/analysis.yaml, elastic net for the genes and ridge for the module scores
        if self.spec["penalty"] == "elasticnet":
            return LogisticRegression(C=C, penalty="elasticnet", l1_ratio=float(self.spec["l1_ratio"]),
                                      solver="saga", max_iter=int(self.spec["max_iter"]), random_state=self.seed)
        return LogisticRegression(C=C, penalty="l2", solver="lbfgs", max_iter=5000)

    def fit(self, X, y):
        self.columns = list(X.columns)
        x = X.to_numpy(dtype=float)
        if self.kind == "genes":
            # keep the most variable genes of the source
            top = np.sort(np.argsort(-x.var(axis=0), kind="stable")[: int(self.spec["n_top_variance"])])
            self.columns = [self.columns[i] for i in top]
            x = x[:, top]
        self.mean = x.mean(axis=0)
        self.sd = x.std(axis=0)
        self.sd[self.sd == 0] = 1.0
        xs = (x - self.mean) / self.sd
        y = np.asarray(y, dtype=int)
        self.C, self.cv_auc = self.choose_C(xs, y)
        self.model = self.make(self.C).fit(xs, y)
        return self

    def choose_C(self, xs, y):
        # pick C by the mean AUROC over repeated stratified folds of the source
        # when two values of C score the same, argmax keeps the first, which is the stronger penalty
        # the scaling and the gene filter were fitted on the whole source before the folds
        # they use no labels, but they still make cv_auroc_at_C a little optimistic
        # the nested cross validation below fits both again inside every fold
        grid = [float(c) for c in self.spec["C_grid"]]
        cv = RepeatedStratifiedKFold(n_splits=self.folds, n_repeats=self.repeats, random_state=self.seed)
        splits = list(cv.split(xs, y))
        scores = []
        for C in grid:
            aucs = []
            for tr, te in splits:
                m = self.make(C).fit(xs[tr], y[tr])
                aucs.append(roc_auc_score(y[te], m.decision_function(xs[te])))
            scores.append(float(np.mean(aucs)))
        best = int(np.argmax(scores))
        return grid[best], scores[best]

    def predict(self, X):
        # the frozen model on new people, with the genes, means and spreads of the source
        x = X[self.columns].to_numpy(dtype=float)
        return self.model.predict_proba((x - self.mean) / self.sd)[:, 1]

    def weights(self):
        # coefficients on the standardized features of the source
        return pd.Series(self.model.coef_[0], index=self.columns)


def nested_cv_auc(X, y, kind, seed):
    # how well the model does inside the source, with C picked again inside every training fold
    # in cohorts this small one split into folds gives a noisy number
    # so we repeat the split and average the AUROC over all folds of all repeats
    cfg = settings()
    y = np.asarray(y, dtype=int)
    cv = RepeatedStratifiedKFold(n_splits=int(cfg["cv_folds"]), n_repeats=int(cfg["nested_cv_repeats"]), random_state=seed)
    aucs = []
    for tr, te in cv.split(X, y):
        m = SourceModel(kind, seed).fit(X.iloc[tr], y[tr])
        aucs.append(roc_auc_score(y[te], m.predict(X.iloc[te])))
    return float(np.mean(aucs))


def cv_logistic(X, y, C, seed):
    # cross validated predictions of a ridge logistic regression, one per person
    # in each repeat of stratified folds every person is predicted once, by a model that never saw them
    # the predictions of the repeats are then averaged
    # we do not use leave one out here
    # leaving out a high responder lowers the share of high responders in the training data
    # a weak model then scores that person lower, and its AUROC drops below 0.5
    # stratified folds keep that share, so the drop is smaller, though it is still there
    # the scaling is fitted on the training part of every fold
    cfg = settings()
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=int)
    p = np.zeros(len(y))
    seen = np.zeros(len(y))
    cv = RepeatedStratifiedKFold(n_splits=int(cfg["clinical_cv_folds"]), n_repeats=int(cfg["clinical_cv_repeats"]),
                                 random_state=seed)
    for tr, te in cv.split(X, y):
        mu = X[tr].mean(axis=0)
        sd = X[tr].std(axis=0)
        sd[sd == 0] = 1.0
        m = LogisticRegression(C=C, penalty="l2", solver="lbfgs", max_iter=5000).fit((X[tr] - mu) / sd, y[tr])
        p[te] += m.predict_proba((X[te] - mu) / sd)[:, 1]
        seen[te] += 1
    return p / seen


def fitted_logistic(X, y, C):
    # predictions of the same ridge logistic regression fitted on everybody, without cross validation
    # with one to three covariates this flatters the model a little
    # the cross validation above goes the other way and understates it
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=int)
    mu = X.mean(axis=0)
    sd = X.std(axis=0)
    sd[sd == 0] = 1.0
    m = LogisticRegression(C=C, penalty="l2", solver="lbfgs", max_iter=5000).fit((X - mu) / sd, y)
    return m.predict_proba((X - mu) / sd)[:, 1]


################## metrics ##################
def boot_matrix(y, n_boot, seed):
    # stratified bootstrap, every resample keeps the number of high and low responders
    # the high responders fill the first columns, and auc_rows below relies on that
    rng = np.random.default_rng(seed)
    pos = np.flatnonzero(y == 1)
    neg = np.flatnonzero(y == 0)
    return np.hstack([rng.choice(pos, (n_boot, len(pos))), rng.choice(neg, (n_boot, len(neg)))]), len(pos)


def auc_rows(scores, n_pos):
    # AUROC of every row at once
    # it comes from the rank sum of the high responders, who sit in the first n_pos columns
    r = stats.rankdata(scores, axis=1)
    n_neg = scores.shape[1] - n_pos
    return (r[:, :n_pos].sum(axis=1) - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)


def permutation_aucs(y, p, n_perm, seed):
    # AUROC of the fixed predictions against shuffled labels
    rng = np.random.default_rng(seed)
    r = stats.rankdata(p)
    n1 = int(np.sum(y))
    n0 = len(y) - n1
    pick = np.argsort(rng.random((n_perm, len(y))), axis=1)[:, :n1]
    return (r[pick].sum(axis=1) - n1 * (n1 + 1) / 2.0) / (n1 * n0)


def permutation_p(null, observed):
    # one sided p value, the share of null draws at least as large as the observed value
    # the observed value counts as one of the draws
    # two ways of working out the same AUROC can differ in the last digit
    # so a draw within 1e-9 of the observed value counts as a tie
    # a missing observed value gives a missing p
    # this happens, for example, with the correlation of effects that are all equal
    if not np.isfinite(observed):
        return np.nan
    null = np.asarray(null, dtype=float)
    return float((1 + np.sum(null >= observed - 1e-9)) / (1 + len(null)))


def percentile_ci(values):
    # the 2.5 and 97.5 percentiles, a 95% interval
    lo, hi = np.percentile(values, [2.5, 97.5])
    return float(lo), float(hi)


def score_predictions(y, p, n_boot, seed):
    # AUROC, AUPRC and Brier score, each with a 95% interval from the stratified bootstrap
    y = np.asarray(y, dtype=int)
    p = np.asarray(p, dtype=float)
    idx, n_pos = boot_matrix(y, n_boot, seed)
    aucs = auc_rows(p[idx], n_pos)
    aps = np.array([average_precision_score(y[row], p[row]) for row in idx])
    briers = ((p[idx] - y[idx]) ** 2).mean(axis=1)
    out = {"auroc": roc_auc_score(y, p), "auprc": average_precision_score(y, p), "brier": float(np.mean((p - y) ** 2))}
    out["auroc_lo"], out["auroc_hi"] = percentile_ci(aucs)
    out["auprc_lo"], out["auprc_hi"] = percentile_ci(aps)
    out["brier_lo"], out["brier_hi"] = percentile_ci(briers)
    return out


def compare_predictions(y, p_a, p_b, n_boot, seed):
    # a minus b on the same subjects, with a paired bootstrap and the paired DeLong test for the AUROC
    y = np.asarray(y, dtype=int)
    p_a = np.asarray(p_a, dtype=float)
    p_b = np.asarray(p_b, dtype=float)
    idx, n_pos = boot_matrix(y, n_boot, seed)
    d_auc = auc_rows(p_a[idx], n_pos) - auc_rows(p_b[idx], n_pos)
    d_ap = np.array([average_precision_score(y[r], p_a[r]) - average_precision_score(y[r], p_b[r]) for r in idx])
    d_brier = ((p_a[idx] - y[idx]) ** 2).mean(axis=1) - ((p_b[idx] - y[idx]) ** 2).mean(axis=1)
    out = {"delta_auroc": roc_auc_score(y, p_a) - roc_auc_score(y, p_b),
           "delta_auprc": average_precision_score(y, p_a) - average_precision_score(y, p_b),
           "delta_brier": float(np.mean((p_a - y) ** 2) - np.mean((p_b - y) ** 2)),
           "delong_p": delong_paired_p(y, p_a, p_b)}
    out["delta_auroc_lo"], out["delta_auroc_hi"] = percentile_ci(d_auc)
    out["delta_auprc_lo"], out["delta_auprc_hi"] = percentile_ci(d_ap)
    out["delta_brier_lo"], out["delta_brier_hi"] = percentile_ci(d_brier)
    return out


def midrank(x):
    # ranks from 1 up, tied values share the mean of their ranks
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    n = len(x)
    t = np.zeros(n)
    i = 0
    while i < n:
        j = i
        while j < n and xs[j] == xs[i]:
            j += 1
        t[i:j] = 0.5 * (i + j - 1) + 1
        i = j
    out = np.empty(n)
    out[order] = t
    return out


def delong(y, preds):
    # fast DeLong (Sun and Xu 2014)
    # the AUROCs of several predictions on the same subjects, and their covariance
    y = np.asarray(y, dtype=int)
    pos = y == 1
    m = int(pos.sum())
    n = len(y) - m
    k = len(preds)
    tx = np.empty((k, m))
    ty = np.empty((k, n))
    tz = np.empty((k, m + n))
    for r, p in enumerate(preds):
        p = np.asarray(p, dtype=float)
        a, b = p[pos], p[~pos]
        tx[r] = midrank(a)
        ty[r] = midrank(b)
        tz[r] = midrank(np.concatenate([a, b]))
    aucs = tz[:, :m].sum(axis=1) / m / n - (m + 1.0) / 2.0 / n
    v01 = (tz[:, :m] - tx) / n
    v10 = 1.0 - (tz[:, m:] - ty) / m
    cov = np.atleast_2d(np.cov(v01)) / m + np.atleast_2d(np.cov(v10)) / n
    return aucs, cov


def delong_paired_p(y, p_a, p_b):
    # two sided p value for the difference between two AUROCs on the same subjects
    aucs, cov = delong(y, [p_a, p_b])
    var = cov[0, 0] + cov[1, 1] - 2 * cov[0, 1]
    # when the difference has no variance there is nothing to test
    if not np.isfinite(var) or var <= 1e-15:
        return np.nan
    z = (aucs[0] - aucs[1]) / np.sqrt(var)
    return float(2 * stats.norm.sf(abs(z)))


def bh_adjust(p):
    # Benjamini and Hochberg adjusted p values, missing values stay missing
    p = np.asarray(p, dtype=float)
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return out
    q = p[ok]
    order = np.argsort(q)
    ranked = q[order] * len(q) / np.arange(1, len(q) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(len(q))
    adj[order] = np.minimum(ranked, 1.0)
    out[ok] = adj
    return out


################## features written by stage 03 ##################
def feature_path(cohort, name):
    return os.path.join(FEATURES_DIR, cohort, name)


def load_regime(cohort, regime, feature_set):
    # features and labels of one cohort in one regime, with the subjects in the same order
    labels = pd.read_csv(feature_path(cohort, f"{regime}_labels.csv"), dtype={"subject": str}).set_index("subject")
    X = pd.read_parquet(feature_path(cohort, f"{regime}_{feature_set}.parquet"))
    X.index = X.index.astype(str)
    return X.loc[labels.index], labels


def subject_features(scores, samples, subjects, day):
    # scores has one row per feature and one column per sample key
    # the result has one row per subject
    # day 0 gives the score before vaccination, a later day gives the change from day 0
    by_key = samples.set_index(["subject", "day"])["sample_key"]
    k0 = [by_key[(s, 0)] for s in subjects]
    base = scores[k0].to_numpy().T
    if day == 0:
        values = base
    else:
        values = scores[[by_key[(s, day)] for s in subjects]].to_numpy().T - base
    out = pd.DataFrame(values, index=pd.Index(subjects, name="subject"), columns=[str(c) for c in scores.index])
    return out


def load_samples(cohort):
    return pd.read_csv(feature_path(cohort, "samples.csv"), dtype={"subject": str, "sample_key": str, "day": int})


def regime_table():
    # one row per regime and cohort, written by stage 03
    return pd.read_csv(os.path.join(FEATURES_DIR, "regime_cohorts.csv"))


def scored_pairs():
    # the source and target pairs that are scored, in a fixed order
    t = regime_table()
    t = t.loc[(t["role"] != "source") & t["evaluable"]]
    return t.sort_values(["regime", "order"]).reset_index(drop=True)
