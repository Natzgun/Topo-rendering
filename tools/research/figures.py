#!/usr/bin/env python3
"""Figures F1-F5 and paired statistics for one assembled run (WP4).

    figures.py --run results/test-v1

Writes results/<run>/figures/F*.pdf, stats.csv and summary.md. Patients are the unit of
analysis: structures are averaged within a patient and group before taking medians, and
differences are paired by patient with a bootstrap CI (10 000 resamples, fixed seed).
"""
import argparse
import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

# Validated categorical slots (dataviz reference palette, light mode): colour follows the field family.
FAMILY_COLOURS = {"raw": "#2a78d6", "gauss": "#eb6834", "tgv": "#1baf7a", "bm4d": "#eda100"}
CRITERION_STYLE = {"persistence": (":", "o"), "volume": ("-", "s"), "hypervolume": ("--", "^")}
TEXT, MUTED, SURFACE = "#0b0b0b", "#52514e", "#fcfcfb"
DIVERGING = LinearSegmentedColormap.from_list("blue_gray_red", ["#d03b3b", "#f0efec", "#2a78d6"])
GROUPS = ["compact", "vessel", "thin", "bone", "lung"]


def family(field):
    return next((f for f in ("gauss", "tgv", "bm4d") if field.startswith(f)), "raw")


def field_order(fields):
    return sorted(set(fields), key=lambda f: (list(FAMILY_COLOURS).index(family(f)), f))


def bootstrap_ci(values, repeats=10000, seed=20261123, level=0.95):
    values = np.asarray(values, float)
    values = values[~np.isnan(values)]
    if values.size == 0:
        return (np.nan, np.nan)
    random = np.random.default_rng(seed)
    means = values[random.integers(0, values.size, (repeats, values.size))].mean(axis=1)
    tail = (1 - level) / 2
    return (float(np.quantile(means, tail)), float(np.quantile(means, 1 - tail)))


def auc(scores, labels):
    """Mann-Whitney AUC (ties count 1/2); NaN without both classes."""
    scores, labels = np.asarray(scores, float), np.asarray(labels, bool)
    keep = ~np.isnan(scores)
    scores, labels = scores[keep], labels[keep]
    positive, negative = scores[labels], scores[~labels]
    if positive.size == 0 or negative.size == 0:
        return np.nan
    greater = (positive[:, None] > negative[None, :]).sum()
    ties = (positive[:, None] == negative[None, :]).sum()
    return float((greater + 0.5 * ties) / (positive.size * negative.size))


def markdown_table(frame):
    """Markdown table of a DataFrame (index included) without the optional tabulate package."""
    index = frame.index
    names = [" / ".join(filter(None, map(str, index.names))) or "", *map(str, frame.columns)]
    lines = ["| " + " | ".join(names) + " |", "|" + "---|" * len(names)]
    for key, row in frame.iterrows():
        label = " / ".join(map(str, key)) if isinstance(key, tuple) else str(key)
        cells = ["" if pd.isna(v) else f"{v:.3g}" if isinstance(v, float) else str(v) for v in row]
        lines.append("| " + " | ".join([label, *cells]) + " |")
    return "\n".join(lines)


def style(ax, title=None):
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=8)
    ax.grid(True, color="#e4e3df", linewidth=0.6)
    ax.set_axisbelow(True)
    if title:
        ax.set_title(title, fontsize=9, color=TEXT, loc="left")


SEQUENTIAL = LinearSegmentedColormap.from_list(
    "blue_ramp", ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"])
FROZEN = pathlib.Path(__file__).resolve().parent / "params-frozen.json"


def figure_fields(structures, frozen=FROZEN):
    """Fields shown in the figures: raw plus the frozen fields (all full-coverage fields when
    nothing is frozen). Fields evaluated on fewer patients are excluded and reported."""
    ok = structures[structures["status"] == "ok"]
    coverage = ok.groupby("field")["case"].nunique()
    patients = ok["case"].nunique()
    excluded = {f: int(n) for f, n in coverage.items() if n < patients}
    complete = [f for f in field_order(coverage.index) if f not in excluded]
    frozen = pathlib.Path(frozen)
    if frozen.exists():
        chosen = json.loads(frozen.read_text()).get("chosen", {}).values()
        complete = [f for f in complete if f == "raw" or f in chosen]
    return complete, excluded


def per_patient_group(structures):
    ok = structures[structures["status"] == "ok"]
    return ok.groupby(["field", "criterion", "group", "M", "case"], as_index=False)["ceiling"].mean()


def legend_above(fig, handles, labels):
    fig.legend(handles, labels, loc="upper center", ncol=len(labels), fontsize=7, frameon=False,
               bbox_to_anchor=(0.5, 1.0))


def figure_ceiling(structures, fields, out):
    data = per_patient_group(structures[structures["field"].isin(fields)])
    groups = [g for g in GROUPS if g in set(data["group"])]
    criteria = list(CRITERION_STYLE)
    fig, axes = plt.subplots(len(criteria), len(groups), figsize=(2.3 * len(groups), 2.0 * len(criteria) + 0.6),
                             sharex=True, sharey=True, squeeze=False)
    for r, criterion in enumerate(criteria):
        for c, group in enumerate(groups):
            ax = axes[r][c]
            for field in fields:
                rows = data[(data["group"] == group) & (data["field"] == field) & (data["criterion"] == criterion)]
                if rows.empty:
                    continue
                stats = rows.groupby("M")["ceiling"].quantile([0.25, 0.5, 0.75]).unstack()
                colour = FAMILY_COLOURS[family(field)]
                ax.plot(stats.index, stats[0.5], "-", marker="o", markersize=3, linewidth=2, color=colour, label=field)
                ax.fill_between(stats.index, stats[0.25], stats[0.75], color=colour, alpha=0.12, linewidth=0)
            ax.set_xscale("log", base=2)
            ax.set_ylim(0, 1)
            style(ax, group if r == 0 else None)
            if c == 0:
                ax.set_ylabel(f"{criterion}\nDice ceiling", fontsize=8, color=MUTED)
            if r == len(criteria) - 1:
                ax.set_xlabel("visible branches M", fontsize=8, color=MUTED)
    legend_above(fig, *axes[0][0].get_legend_handles_labels())
    fig.suptitle("F1 · Dice ceiling vs. visible branches (median and IQR over patients)", fontsize=10,
                 x=0.01, y=1.04, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(out / "F1-ceiling.pdf", bbox_inches="tight")
    plt.close(fig)


def same_polarity_pairs(pairs):
    return pairs[(pairs["status"] == "ok") & (pairs["criterion"] == "volume")]


def figure_z_matrix(pairs, fields, out):
    data = same_polarity_pairs(pairs[pairs["field"].isin(fields)])
    names = sorted(set(data["a"]) | set(data["b"]))
    fig, axes = plt.subplots(1, len(fields), figsize=(4.8 * len(fields), 4.6), squeeze=False)
    upper = float(np.nanquantile(data["z"], 0.99)) if len(data) else 1.0
    for ax, field in zip(axes[0], fields):
        median = data[data["field"] == field].groupby(["a", "b"])["z"].median()
        matrix = np.full((len(names), len(names)), np.nan)
        for (a, b), z in median.items():
            i, j = names.index(a), names.index(b)
            matrix[i, j] = matrix[j, i] = z
        image = ax.imshow(np.ma.masked_invalid(matrix), cmap=SEQUENTIAL, vmin=0, vmax=max(upper, 1e-6))
        ax.set_facecolor(SURFACE)
        ax.set_xticks(range(len(names)), names, rotation=90, fontsize=6)
        ax.set_yticks(range(len(names)), names, fontsize=6)
        ax.set_title(f"{field}: median z (blank = different polarity)", fontsize=9, loc="left", color=TEXT)
        bar = fig.colorbar(image, ax=ax, shrink=0.7, extend="max")
        bar.ax.tick_params(labelsize=7)
    fig.suptitle("F2 · Bulk separability z = s / sigma_hat of same-polarity pairs (0 = no barrier)", fontsize=10,
                 x=0.01, ha="left")
    fig.savefig(out / "F2-z-matrix.pdf", bbox_inches="tight")
    plt.close(fig)


def separated(pairs):
    return (pairs[["ceiling_a", "ceiling_b"]].min(axis=1) >= 0.7) & (pairs[["leak_ab", "leak_ba"]].max(axis=1) <= 0.1)


def figure_z_outcomes(pairs, fields, out):
    data = same_polarity_pairs(pairs[pairs["field"].isin(fields)])
    fig, axes = plt.subplots(1, len(fields), figsize=(3.4 * len(fields), 3.0), sharey=True, squeeze=False)
    aucs = {}
    random = np.random.default_rng(0)
    for ax, field in zip(axes[0], fields):
        rows = data[data["field"] == field]
        outcome = separated(rows)
        aucs[field] = auc(rows["z"], outcome)
        colour = FAMILY_COLOURS[family(field)]
        for y, (label, mask) in enumerate((("not separated", ~outcome), ("separated", outcome))):
            values = rows["z"][mask].dropna().to_numpy()
            ax.scatter(values, y + random.uniform(-0.18, 0.18, values.size), s=9, color=colour, alpha=0.5,
                       edgecolors=SURFACE, linewidths=0.4)
            if values.size:
                ax.vlines(np.median(values), y - 0.3, y + 0.3, color=TEXT, linewidth=1.6)
            ax.text(1.0, y + 0.33, f"n={values.size}", transform=ax.get_yaxis_transform(), fontsize=7,
                    color=MUTED, ha="right")
        ax.set_xscale("symlog", linthresh=1)
        ax.set_yticks([0, 1], ["not separated", "separated"], fontsize=8)
        ax.set_xlabel("z = s / sigma_hat (symlog)", fontsize=8, color=MUTED)
        style(ax, f"{field} · AUC {aucs[field]:.2f}")
    fig.suptitle("F3 · z of pairs that the hierarchy separates (ceiling >= 0.7, leak <= 0.1) vs. the rest", fontsize=10,
                 x=0.01, y=1.06, ha="left")
    fig.savefig(out / "F3-z-outcomes.pdf", bbox_inches="tight")
    plt.close(fig)
    return aucs


def pooled_discovery(discovery):
    data = discovery[(discovery["ranking"] == "volume") & (discovery["criterion"] == "volume")].copy()
    data = data[data["structures"] > 0]
    for column in ("recall", "random_mean"):
        data[column] = data[column] * data["structures"]
    pooled = data.groupby(["field", "case", "k"], as_index=False)[["recall", "random_mean", "structures"]].sum()
    pooled["recall"] /= pooled["structures"]
    pooled["random_mean"] /= pooled["structures"]
    return pooled


def figure_discovery(discovery, fields, out):
    data = pooled_discovery(discovery[discovery["field"].isin(fields)])
    fig, ax = plt.subplots(figsize=(4.4, 3.2))
    for field in fields:
        rows = data[data["field"] == field].groupby("k")[["recall", "random_mean"]].median()
        colour = FAMILY_COLOURS[family(field)]
        ax.plot(rows.index, rows["recall"], "-o", markersize=4, color=colour, linewidth=2, label=f"{field} suggested")
        ax.plot(rows.index, rows["random_mean"], ":", color=colour, linewidth=1.6, label=f"{field} random")
    ax.set_xlabel("k suggested branches (M = 64)", fontsize=8, color=MUTED)
    ax.set_ylabel("recall@k (Dice >= 0.5), median", fontsize=8, color=MUTED)
    ax.set_ylim(0, 1)
    style(ax, "F4 · Discovery without seeds")
    ax.legend(fontsize=7, frameon=False)
    fig.savefig(out / "F4-recall.pdf", bbox_inches="tight")
    plt.close(fig)


def figure_nodes(fields_table, fields, out):
    data = fields_table[fields_table["field"].isin(fields)].copy()
    data["nodes"] = data["maxima"] + data["saddles"]
    fig, ax = plt.subplots(figsize=(1.2 + 1.0 * len(fields), 3.0))
    for x, field in enumerate(fields):
        values = data[data["field"] == field]["nodes"]
        colour = FAMILY_COLOURS[family(field)]
        jitter = (np.arange(len(values)) % 7 - 3) * 0.03
        ax.scatter(x + jitter, values, s=10, color=colour, alpha=0.7, edgecolors=SURFACE, linewidths=0.4)
        ax.hlines(values.median(), x - 0.25, x + 0.25, color=TEXT, linewidth=1.5)
    ax.set_xticks(range(len(fields)), fields, fontsize=8)
    ax.set_yscale("log")
    ax.set_ylabel("critical nodes per tree (maxima + saddles)", fontsize=8, color=MUTED)
    style(ax, "F5 · Tree size per analysis field")
    fig.savefig(out / "F5-nodes.pdf", bbox_inches="tight")
    plt.close(fig)


def paired_rows(structures):
    """Paired per-patient differences at M = 64 (P1 and P3)."""
    ok = structures[(structures["status"] == "ok") & (structures["M"] == 64)]
    rows = []
    patient = ok.groupby(["field", "criterion", "group", "case"])[["ceiling", "best_subtree", "oracle_dice"]].mean()

    def add(question, comparison, group, a, b):
        joined = pd.concat([a.rename("a"), b.rename("b")], axis=1, join="inner").dropna()
        if joined.empty:
            return
        difference = joined["a"] - joined["b"]
        low, high = bootstrap_ci(difference.values)
        rows.append({"question": question, "comparison": comparison, "group": group, "patients": len(joined),
                     "mean_difference": difference.mean(), "ci_low": low, "ci_high": high})

    fields = field_order(ok["field"])
    for group in sorted(ok["group"].dropna().unique()):
        for field in fields:
            if field != "raw":
                for criterion in CRITERION_STYLE:
                    try:
                        add("H1a", f"{field} - raw ceiling ({criterion})", group,
                            patient.loc[(field, criterion, group)]["ceiling"], patient.loc[("raw", criterion, group)]["ceiling"])
                    except KeyError:
                        pass
            for criterion in ("volume", "hypervolume"):
                try:
                    add("H1b", f"{criterion} - persistence ceiling ({field})", group,
                        patient.loc[(field, criterion, group)]["ceiling"],
                        patient.loc[(field, "persistence", group)]["ceiling"])
                except KeyError:
                    pass
            try:
                volume = patient.loc[(field, "volume", group)]
                add("H3", f"ceiling (unions) - best single subtree ({field}, volume)", group,
                    volume["ceiling"], volume["best_subtree"])
                add("H3", f"best single subtree - oracle threshold ({field}, volume)", group,
                    volume["best_subtree"], volume["oracle_dice"])
            except KeyError:
                pass
    return pd.DataFrame(rows)


def make_figures(run):
    run = pathlib.Path(run)
    out = run / "figures"
    out.mkdir(exist_ok=True)
    structures = pd.read_csv(run / "structures.csv")
    pairs = pd.read_csv(run / "pairs.csv")
    discovery = pd.read_csv(run / "discovery.csv")
    fields = pd.read_csv(run / "fields.csv")
    shown, excluded = figure_fields(structures)
    # F5 shows every complete field: tree size is a property of the field, not a selection.
    complete = [f for f in field_order(structures["field"]) if f not in excluded]
    figure_ceiling(structures, shown, out)
    figure_z_matrix(pairs, shown, out)
    aucs = figure_z_outcomes(pairs, shown, out)
    figure_discovery(discovery, shown, out)
    figure_nodes(fields, complete, out)
    stats = paired_rows(structures[~structures["field"].isin(list(excluded))])
    stats.to_csv(run / "stats.csv", index=False)

    ok = structures[(structures["status"] == "ok") & (structures["M"] == 64)]
    table = (ok.groupby(["field", "criterion", "group", "case"])["ceiling"].mean()
             .groupby(["field", "criterion", "group"]).median().unstack("group").round(3))
    ok = ok[~ok["field"].isin(list(excluded))]
    table = (ok.groupby(["field", "criterion", "group", "case"])["ceiling"].mean()
             .groupby(["field", "criterion", "group"]).median().unstack("group").round(3))
    lines = [f"# Run {run.name}", "", f"Patients: {structures['case'].nunique()}; fields: {', '.join(complete)}",
             f"Figures F1-F4 show: {', '.join(shown)}.",
             "Excluded (partial coverage, patients): " + (", ".join(f"{f} ({n})" for f, n in excluded.items()) or "none"),
             "", "## Median Dice ceiling at M = 64 (patients; structures averaged per group)", "",
             markdown_table(table), "",
             "## AUC of z for 'ceiling >= 0.7 and leak <= 0.1' (same-polarity pairs)", ""]
    lines += [f"- {field}: {value:.3f}" for field, value in aucs.items()]
    lines += ["", "## Paired differences (mean, 95% bootstrap CI over patients)", ""]
    for row in stats.itertuples():
        lines.append(f"- {row.question} [{row.group}] {row.comparison}: {row.mean_difference:+.3f} "
                     f"({row.ci_low:+.3f}, {row.ci_high:+.3f}), n={row.patients}")
    excluded = structures[structures["status"] != "ok"].groupby("status")["structure"].count()
    lines += ["", "## Non-evaluable structure rows", ""] + [f"- {s}: {n}" for s, n in excluded.items()]
    (run / "summary.md").write_text("\n".join(lines) + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", type=pathlib.Path, required=True)
    args = parser.parse_args(argv)
    make_figures(args.run)
    print(f"figures in {args.run / 'figures'}")


if __name__ == "__main__":
    main()
