#!/usr/bin/env python3
# draw the four figures of the README from the tables in results/ and the null draws in data/nulls/
# every figure is a 300 dpi PNG in figures/
#
# usage:
#   python scripts/11_figures.py
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# the stages import lib_bench from this folder, also when python runs with -I
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_bench as lb

STAGE = "11_figures"
CFG = lb.settings()
COHORTS = lb.cohort_table()

################## style ##################
# three colours that stay apart for colour blind readers, each with its own marker shape
# orange and aqua are light on white, so the shapes and the legend tell the sets apart as well
COLOR = {"btm": "#257de0", "hallmark": "#f47230", "genes": "#00b894"}
MARKER = {"btm": "o", "hallmark": "s", "genes": "^"}
INK, INK2, GRID, AXIS, NEUTRAL = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#9a9a9a"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "axes.unicode_minus": False, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "xtick.color": INK2, "ytick.color": INK2,
    "axes.labelcolor": INK, "text.color": INK, "axes.titlecolor": INK, "grid.color": GRID,
    "grid.linewidth": 0.6, "savefig.dpi": 300, "savefig.facecolor": "white", "figure.facecolor": "white"})

REGIME_TITLE = {"day0": "Day 0, before vaccination", "day1": "Day 1, change from day 0",
                "day3": "Day 3, change from day 0", "day7": "Day 7, change from day 0"}
SOURCE_SHORT = {c: COHORTS[c]["display"] for c in COHORTS}


def save(fig, name):
    os.makedirs(lb.FIGURES_DIR, exist_ok=True)
    path = os.path.join(lb.FIGURES_DIR, name)
    fig.savefig(path, dpi=300)
    plt.close(fig)
    lb.say(STAGE, f"wrote figures/{name}")


def read(name):
    return pd.read_csv(os.path.join(lb.RESULTS_DIR, name))


################## tables ##################
perf = read("transfer_performance.csv")
clin = read("clinical_comparison.csv")
models = read("source_models.csv")
detect = read("detectable_auroc.csv").set_index(["regime", "target"])
regimes = [r for r in CFG["regimes"] if r in set(perf["regime"])]
# the dashed mark of figure 1, the AUROC a frozen score needed in that target for a permutation p of 0.05 or below
NEEDED = dict(color=INK, lw=1.0, ls=(0, (2.2, 1.6)), zorder=2)

################## figure 1, transfer forest plot ##################
# one row per target, a marker for each feature set and the clinical model at the bottom of the row
offsets = {"btm": 0.27, "hallmark": 0.09, "genes": -0.09, "clinical": -0.27}
rows_per = {r: perf.loc[perf["regime"] == r, "target"].nunique() for r in regimes}
fig = plt.figure(figsize=(7.2, 1.5 + 0.5 * sum(rows_per.values()) + 0.35 * len(regimes)))
gs = fig.add_gridspec(len(regimes), 1, height_ratios=[rows_per[r] + 0.6 for r in regimes], hspace=0.55,
                      left=0.25, right=0.97, top=0.89, bottom=0.08)
for i, regime in enumerate(regimes):
    ax = fig.add_subplot(gs[i])
    sub = perf.loc[perf["regime"] == regime]
    targets = sub.drop_duplicates("target").sort_values("order", ascending=False)
    ylabels = []
    for y, t in enumerate(targets.itertuples(index=False)):
        for fs in lb.FEATURE_SETS:
            r = sub.loc[(sub["target"] == t.target) & (sub["feature_set"] == fs)].iloc[0]
            ax.errorbar(r["auroc"], y + offsets[fs], xerr=[[r["auroc"] - r["auroc_lo"]], [r["auroc_hi"] - r["auroc"]]],
                        fmt=MARKER[fs], color=COLOR[fs], ms=4.5, mec="white", mew=0.8, elinewidth=1.2, capsize=0, zorder=3)
            # a source model with every weight at zero gives the same score to everybody, so its AUROC is 0.5 exactly
            kept = models.loc[(models["regime"] == regime) & (models["feature_set"] == fs), "features_nonzero"].iloc[0]
            if kept == 0:
                ax.text(r["auroc"] + 0.02, y + offsets[fs], "model kept no features", fontsize=6.5, color=INK2, va="center",
                        zorder=4, bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
        c = clin.loc[(clin["regime"] == regime) & (clin["target"] == t.target)].iloc[0]
        if pd.notna(c.get("clinical_auroc", np.nan)):
            ax.errorbar(c["clinical_auroc"], y + offsets["clinical"],
                        xerr=[[c["clinical_auroc"] - c["clinical_auroc_lo"]], [c["clinical_auroc_hi"] - c["clinical_auroc"]]],
                        fmt="D", color=INK2, ms=4, mec="white", mew=0.8, elinewidth=1.2, capsize=0, zorder=3)
            # the same clinical model fitted on everybody, an open diamond on the same line
            ax.plot(c["clinical_fitted_auroc"], y + offsets["clinical"], marker="D", ls="", ms=4.2,
                    mfc="white", mec=INK2, mew=1.0, zorder=4)
        else:
            ax.text(0.015, y + offsets["clinical"], "no clinical covariates", fontsize=6.5, color=INK2, va="center")
        needed = detect.loc[(regime, t.target), "auroc_needed"]
        ax.plot([needed, needed], [y - 0.42, y + 0.42], **NEEDED)
        ylabels.append(f"{t.target_display}\nn = {t.n}, {t.n_high} high")
    ax.axvline(0.5, color=AXIS, lw=0.9, zorder=1)
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.6, len(targets) - 0.4)
    ax.set_yticks(range(len(targets)))
    ax.set_yticklabels(ylabels)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", zorder=0)
    ax.set_title(f"{REGIME_TITLE[regime]}, trained on {SOURCE_SHORT[CFG['regimes'][regime]['source']]}", loc="left")
    if i == len(regimes) - 1:
        ax.set_xlabel("AUROC in the target cohort (95% bootstrap interval)")
    else:
        ax.set_xticklabels([])
handles = [Line2D([], [], marker=MARKER[fs], color=COLOR[fs], ls="", ms=5, label=lb.SET_NAMES[fs]) for fs in lb.FEATURE_SETS]
handles.append(Line2D([], [], marker="D", color=INK2, ls="", ms=4.5, label="clinical model, cross validated in the target"))
handles.append(Line2D([], [], marker="D", ls="", ms=4.5, mfc="white", mec=INK2, mew=1.0,
                      label="clinical model fitted on everybody of the target"))
handles.append(Line2D([], [], label="AUROC needed in that target for permutation p 0.05", **{k: v for k, v in NEEDED.items() if k != "zorder"}))
fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.25, 0.99), ncol=2, frameon=False, handletextpad=0.3,
           columnspacing=1.5)
save(fig, "fig1_transfer_forest.png")

################## figure 2, positive and negative controls ##################
perm = pd.read_parquet(os.path.join(lb.NULLS_DIR, "permutation_null.parquet"))
rand = pd.read_parquet(os.path.join(lb.NULLS_DIR, "random_module_null.parquet"))
# the observed scores of the two kinds of target, then the draws of the two nulls
groups = [("Influenza\npositive controls", "observed", perf.loc[perf["role"] == "positive_control"]),
          ("Heterologous\ntargets", "observed", perf.loc[perf["role"] == "heterologous"]),
          ("Random gene\nmodules (null)", "null", rand),
          ("Label\npermutation (null)", "null", perm)]
fig = plt.figure(figsize=(6.4, 6.9))
ax = fig.add_axes([0.11, 0.515, 0.87, 0.385])
rng = np.random.default_rng(lb.seed_for("figure2_jitter"))
labels = []
for x, (name, kind, d) in enumerate(groups):
    if kind == "null":
        v = d["auroc"].to_numpy(dtype=float)
        parts = ax.violinplot([v], positions=[x], widths=0.7, showextrema=False)
        for b in parts["bodies"]:
            b.set_facecolor("#d9d9d9")
            b.set_edgecolor("none")
            b.set_alpha(1.0)
        lo, med, hi = np.percentile(v, [2.5, 50, 97.5])
        ax.plot([x, x], [lo, hi], color=INK2, lw=1.2, zorder=3)
        ax.plot([x - 0.12, x + 0.12], [med, med], color=INK, lw=1.6, zorder=3)
        labels.append(f"{name}\n{len(v):,} draws")
    else:
        for fs in lb.FEATURE_SETS:
            v = d.loc[d["feature_set"] == fs, "auroc"].to_numpy(dtype=float)
            jitter = (rng.random(len(v)) - 0.5) * 0.36
            ax.scatter(x + jitter, v, s=22, marker=MARKER[fs], color=COLOR[fs], edgecolor="white", linewidth=0.6, zorder=3)
        med = d["auroc"].median()
        ax.plot([x - 0.25, x + 0.25], [med, med], color=INK, lw=1.6, zorder=2)
        labels.append(f"{name}\n{len(d)} scores")
ax.axhline(0.5, color=AXIS, lw=0.9, zorder=1)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels(labels)
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.6, len(groups) - 0.4)
ax.set_ylim(0, 1)
ax.set_ylabel("AUROC in the target cohort")
ax.grid(axis="y", zorder=0)
ax.set_title("Every frozen score next to the two nulls", loc="left")
handles = [Line2D([], [], marker=MARKER[fs], color=COLOR[fs], ls="", ms=5, label=lb.SET_NAMES[fs]) for fs in lb.FEATURE_SETS]
handles += [Line2D([], [], color=INK, lw=1.6, label="median"),
            Line2D([], [], color=INK2, lw=1.2, label="2.5 to 97.5 percentile of a null")]
fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.11, 0.995), ncol=3, frameon=False, handletextpad=0.3)

# the mean over the influenza targets and over the heterologous targets of each regime
# the grey bar behind each mean is the 2.5 to 97.5 percentile of the same mean under shuffled labels
pool = read("pooled_transfer.csv")
groups = pool.drop_duplicates(["regime", "role"])[["regime", "role", "n_targets", "subjects"]].reset_index(drop=True)
ROLE_NAME = {"positive_control": "Influenza targets", "heterologous": "Heterologous targets"}
POOL_Y = {"btm": 0.24, "hallmark": 0.0, "genes": -0.24}
bx = fig.add_axes([0.30, 0.115, 0.68, 0.29])
for y, g in enumerate(groups.itertuples(index=False)):
    yy = len(groups) - 1 - y
    for fs in lb.FEATURE_SETS:
        r = pool.loc[(pool["regime"] == g.regime) & (pool["role"] == g.role) & (pool["feature_set"] == fs)].iloc[0]
        bx.barh(yy + POOL_Y[fs], r["null_hi"] - r["null_lo"], left=r["null_lo"], height=0.17, color="#e3e3e3",
                edgecolor="none", zorder=1)
        bx.errorbar(r["mean_auroc"], yy + POOL_Y[fs], xerr=[[r["mean_auroc"] - r["mean_auroc_lo"]], [r["mean_auroc_hi"] - r["mean_auroc"]]],
                    fmt=MARKER[fs], color=COLOR[fs], ms=4.5, mec="white", mew=0.8, elinewidth=1.2, capsize=0, zorder=3)
bx.axvline(0.5, color=AXIS, lw=0.9, zorder=0)
bx.set_xlim(0, 1)
bx.set_ylim(-0.55, len(groups) - 0.45)
bx.set_yticks(range(len(groups)))
bx.set_yticklabels([f"{ROLE_NAME[g.role]}, {g.regime.replace('day', 'day ')}\n{g.n_targets} cohorts, {g.subjects} people"
                    for g in groups.itertuples(index=False)][::-1])
bx.tick_params(axis="y", length=0)
bx.grid(axis="x", zorder=0)
bx.set_xlabel("Mean AUROC over the targets (95% bootstrap interval)")
bx.set_title("Mean over the targets of one kind", loc="left")
fig.legend(handles=[Patch(facecolor="#e3e3e3", edgecolor="none",
                          label="the same mean with shuffled labels, 2.5 to 97.5 percentile")],
           loc="lower left", bbox_to_anchor=(0.30, 0.0), frameon=False, handletextpad=0.5)
save(fig, "fig2_controls.png")

################## figure 3, leakage audit ##################
la = read("leakage_audit.csv")
ARM_COLOR = {"strict": "#257de0", "pooled_batch_only": "#00b894", "pooled_with_label": "#f47230"}
ARM_MARK = {"strict": "o", "pooled_batch_only": "s", "pooled_with_label": "^"}
ARM_NAME = {"strict": "frozen transfer, everything fitted on the source",
            "pooled_batch_only": "pooled quantile normalization and ComBat, batch only",
            "pooled_with_label": "pooled quantile normalization and ComBat, response label kept as covariate"}
keys = la.drop_duplicates(["regime", "target"]).copy()
keys["rorder"] = keys["regime"].map({r: i for i, r in enumerate(regimes)})
keys = keys.sort_values(["rorder", "order"], ascending=[False, False]).reset_index(drop=True)
# each arm sits a little above or below the row, with a thin line from the frozen score to each pooled score
ARM_Y = {"strict": 0.22, "pooled_batch_only": 0.0, "pooled_with_label": -0.22}
fig, axes = plt.subplots(1, 3, figsize=(7.4, 1.5 + 0.36 * len(keys)), sharey=True)
fig.subplots_adjust(left=0.27, right=0.97, top=0.84, bottom=0.10, wspace=0.12)
for ax, fs in zip(axes, lb.FEATURE_SETS):
    for y, k in enumerate(keys.itertuples(index=False)):
        sub = la.loc[(la["regime"] == k.regime) & (la["target"] == k.target) & (la["feature_set"] == fs)]
        vals = {"strict": sub["strict_auroc"].iloc[0]}
        for arm in ["pooled_batch_only", "pooled_with_label"]:
            vals[arm] = sub.loc[sub["arm"] == arm, "pooled_auroc"].iloc[0]
        for arm in ["pooled_batch_only", "pooled_with_label"]:
            ax.plot([vals["strict"], vals[arm]], [y + ARM_Y["strict"], y + ARM_Y[arm]], color=AXIS, lw=0.9, zorder=1)
        for arm, v in vals.items():
            ax.scatter(v, y + ARM_Y[arm], s=24, marker=ARM_MARK[arm], color=ARM_COLOR[arm], edgecolor="white",
                       linewidth=0.6, zorder=3, clip_on=False)
    ax.axvline(0.5, color=AXIS, lw=0.9, zorder=0)
    ax.set_xlim(-0.03, 1.03)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0", "0.5", "1"])
    ax.set_xticks([0.25, 0.75], minor=True)
    ax.grid(axis="x", which="both", zorder=0)
    ax.tick_params(axis="x", which="minor", length=0)
    ax.set_title(lb.SET_NAMES[fs], loc="left")
    ax.set_xlabel("AUROC in the target")
    ax.tick_params(axis="y", length=0)
axes[0].set_yticks(range(len(keys)))
axes[0].set_yticklabels([f"{k.regime.replace('day', 'Day ')}, {k.target_display}" for k in keys.itertuples(index=False)])
axes[0].set_ylim(-0.6, len(keys) - 0.4)
handles = [Line2D([], [], marker=ARM_MARK[a], color=ARM_COLOR[a], ls="", ms=5, label=ARM_NAME[a]) for a in ARM_NAME]
fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.27, 0.995), ncol=1, frameon=False, handletextpad=0.3)
save(fig, "fig3_leakage_audit.png")

################## figure 4, module effects across cohorts ##################
mc = read("module_conservation.csv")
show = [r for r in ["day0", "day7"] if r in set(mc["regime"])]
# the 10 BTM modules and 5 Hallmark sets with the largest absolute weights in each regime
n_top = {"btm": 10, "hallmark": 5}
diverging = LinearSegmentedColormap.from_list("blue_gray_red", ["#0f4a96", "#6aabf1", "#efefef", "#f29a9a", "#b42d2e"])


TAG = {"btm": "BTM", "hallmark": "Hallmark"}


def module_label(coll, name, width=44):
    # Hallmark names lose their prefix and underscores
    # long BTM names keep their start and the module id
    if coll == "hallmark":
        name = name.replace("HALLMARK_", "").replace("_", " ")
    if len(name) > width:
        tail = name[name.rfind("("):] if name.endswith(")") else ""
        name = name[: width - len(tail) - 4].rstrip(" ,") + "... " + tail
    return f"{TAG[coll]}  {name}"


blocks = []
for regime in show:
    sub = mc.loc[mc["regime"] == regime]
    rows = pd.concat([sub.loc[(sub["collection"] == c) & (sub["abs_rank"] <= n_top[c])].sort_values("abs_rank") for c in n_top])
    cols = list(dict.fromkeys([CFG["regimes"][regime]["source"]] + list(COHORTS)))
    cols = [c for c in cols if f"effect_{c}" in rows.columns and rows[f"effect_{c}"].notna().any()]
    blocks.append((regime, rows, cols))
vmax = max(np.nanmax(np.abs(rows[[f"effect_{c}" for c in cols]].to_numpy())) for _, rows, cols in blocks)
vmax = float(np.ceil(vmax * 10) / 10)
# the cohort names go under the last panel only when every panel has the same columns
same_cols = all(b[2] == blocks[0][2] for b in blocks)
height = 2.8 + sum(0.21 * len(rows) + 0.35 for _, rows, _ in blocks) + (0 if same_cols else 1.0 * (len(blocks) - 1))
fig, axes = plt.subplots(len(blocks), 1, figsize=(7.6, height),
                         gridspec_kw={"height_ratios": [len(rows) for _, rows, _ in blocks],
                                      "hspace": 0.18 if same_cols else 0.75})
axes = np.atleast_1d(axes)
fig.subplots_adjust(left=0.41, right=0.84, top=1 - 1.15 / height, bottom=1.25 / height)
for i, (ax, (regime, rows, cols)) in enumerate(zip(axes, blocks)):
    mat = rows[[f"effect_{c}" for c in cols]].to_numpy(dtype=float)
    im = ax.imshow(mat, cmap=diverging, vmin=-vmax, vmax=vmax, aspect="auto", interpolation="nearest")
    ax.set_xticks(range(len(cols)))
    if i == len(blocks) - 1 or not same_cols:
        ax.set_xticklabels([COHORTS[c]["display"] + (" (source)" if c == CFG["regimes"][regime]["source"] else "")
                            for c in cols], rotation=30, ha="right")
    else:
        ax.set_xticklabels([])
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([module_label(r.collection, r.module) for r in rows.itertuples()], fontsize=7)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks(np.arange(-0.5, len(cols)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rows)), minor=True)
    ax.grid(which="minor", color="white", lw=1.5)
    ax.tick_params(which="minor", length=0)
    # filled dot when the direction holds in every scored target, open dot when it does not
    for y, r in enumerate(rows.itertuples()):
        ax.scatter(len(cols) - 0.2, y, s=26, marker="o", clip_on=False, zorder=4,
                   facecolor=INK if r.conserved else "white", edgecolor=INK, linewidth=0.9)
    ax.set_xlim(-0.5, len(cols) - 0.5)
    ax.set_title(REGIME_TITLE[regime], loc="left")
cax = fig.add_axes([0.905, 0.38, 0.018, 0.26])
cb = fig.colorbar(im, cax=cax)
cb.set_label("effect in the cohort (2 x AUROC - 1)")
cb.outline.set_visible(False)
handles = [Line2D([], [], marker="o", ls="", color=INK, ms=5,
                  label="same direction as in the source in every scored target"),
           Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=INK, ms=5,
                  label="direction differs in at least one target"),
           Line2D([], [], ls="", label="rows are the 10 BTM and 5 Hallmark sets with the largest absolute weights"),
           Line2D([], [], ls="", label="in the source model")]
fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.41, 1.0), ncol=1, frameon=False, handletextpad=0.4)
save(fig, "fig4_module_conservation.png")
