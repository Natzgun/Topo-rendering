#!/usr/bin/env python3
"""Tables and slice overlays of one run of the viewer-tree tests.

    viewer_report.py --run results/viewer-pilot-1

Writes results/<run>/report/report.md and report/overlays/*.png.
"""
import argparse
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import nibabel as nib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
TREES = ["trilinear", "contour", "merge", "split"]
NAMES = {"trilinear": "Contorno trilineal", "contour": "Contorno PL", "merge": "Join (baja intensidad)",
         "split": "Split (alta intensidad)"}
LEVELS = ["16", "64", "256", "all"]
MEASURES = [("block_dice", "Mejor rama visible"), ("subtree_dice", "Mejor subárbol"),
            ("union3_dice", "Mejor unión de 3"), ("ceiling_dice", "Techo sin límite"),
            ("trunk_fraction", "Fracción en el tronco")]


def read(run, name):
    path = run / f"{name}.csv"
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path, dtype={"level": str})


def cell(value):
    if isinstance(value, (float, np.floating)):
        return "" if np.isnan(value) else f"{value:.2f}"
    return str(value)


def table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(cell(v) for v in row) + " |" for row in rows]
    return "\n".join(lines) + "\n"


def present(frame):
    return [t for t in TREES if len(frame) and t in set(frame["tree"])]


def main_rows(structures):
    """Rows of the main table: scored structures of the viewer's own configuration."""
    return structures[(structures["status"] == "ok") & (structures["config"] == "viewer")
                      & (structures["viewer_default"] == 1)]


def terminal_summary(run, threshold=0.70):
    """Plain-text table for the terminal: per tree and field, scored structures, those whose best
    visible branch reaches Dice >= threshold in some level or criterion, and pairs separated."""
    structures, pairs = read(run, "structures"), read(run, "pairs")
    needed = {"case", "tree", "field", "structure", "block_dice", "status", "config", "viewer_default"}
    scored = main_rows(structures) if needed <= set(structures.columns) else structures.iloc[0:0]
    if not len(scored):
        return f"Resumen de {run.name}: sin resultados todavía (structures.csv vacío o sin estructuras evaluadas).\n"
    lines = [f"Resumen de {run.name} (Dice >= {threshold:.2f} en la mejor rama visible, en algún nivel o criterio)"]
    lines.append(f"{'árbol':<10} {'campo':<10} {'evaluadas':>9} {'con Dice':>9} {'parejas sep.':>13}")
    for (tree, field), group in scored.groupby(["tree", "field"], sort=True):
        best = group.groupby(["case", "structure"])["block_dice"].max()
        separated = 0
        if len(pairs) and {"case", "status", "separated", "a", "b"} <= set(pairs.columns):
            sub = pairs[(pairs["tree"] == tree) & (pairs["field"] == field) & (pairs["status"] == "ok")]
            separated = sub[sub["separated"] == 1].drop_duplicates(["case", "a", "b"]).shape[0]
        lines.append(f"{tree:<10} {field:<10} {len(best):>9} {int((best >= threshold).sum()):>9} {separated:>13}")
    return "\n".join(lines) + "\n"


def medians(frame, tree, column):
    values = frame.loc[frame["tree"] == tree, column].dropna()
    return float(values.median()) if len(values) else np.nan


def verification(trees, failures):
    text = "## Verificación\n\n"
    if len(trees):
        text += (f"{int(trees['verified'].sum())} de {len(trees)} árboles construidos pasaron la prueba 0: "
                 "la región puntuada es la misma que el visor colorea o exporta.\n\n")
    if len(failures):
        text += "Combinaciones que fallaron:\n\n" + table(
            ["paciente", "campo", "árbol", "configuración", "error"],
            failures[["case", "field", "tree", "config", "error"]].values.tolist())
    else:
        text += "Ninguna combinación falló.\n"
    return text


def anatomy(structures):
    shown = main_rows(structures)
    trees = present(shown)
    text = "\n## Estructura por árbol\n\nDice con la configuración del visor y 64 ramas visibles.\n"
    for field in sorted(shown["field"].unique()):
        at = shown[(shown["field"] == field) & (shown["level"] == "64")]
        if not len(at):
            continue
        text += f"\n### Campo {field}\n\nMedianas sobre las estructuras:\n\n"
        text += table(["medida", *[NAMES[t] for t in trees]],
                      [[label, *[medians(at, t, column) for t in trees]] for column, label in MEASURES])
        text += "\nMejor rama visible, estructura por estructura:\n\n"
        pivot = at.pivot_table(index=["case", "structure"], columns="tree", values="block_dice")
        text += table(["paciente", "estructura", *[NAMES[t] for t in trees]],
                      [[case, name, *[row.get(t, np.nan) for t in trees]] for (case, name), row in pivot.iterrows()])
    text += "\n## Simplificación\n\nMediana del Dice de la mejor rama visible según el número de ramas.\n\n"
    rows = []
    for field in sorted(shown["field"].unique()):
        for t in trees:
            rows.append([field, NAMES[t], *[medians(shown[(shown["field"] == field) & (shown["level"] == level)],
                                                    t, "block_dice") for level in LEVELS]])
    text += table(["campo", "árbol", "16", "64", "256", "todas"], rows)
    expanded = shown[(shown["level"] == "64") & shown.get("expand_dice", pd.Series(dtype=float)).notna()]
    if len(expanded):
        text += ("\n## Expandir una rama\n\nExpandir la rama que más contiene la estructura (elegida con la "
                 "referencia) frente a subir el límite global en la misma cantidad.\n\n")
        text += table(["árbol", "casos", "Dice expandiendo", "Dice con límite global", "expandir es mejor"],
                      [[NAMES[t], len(e), float(e["expand_dice"].median()), float(e["global_dice"].median()),
                        int((e["expand_dice"] > e["global_dice"] + 1e-9).sum())]
                       for t in trees for e in [expanded[expanded["tree"] == t]]])
    every = structures[(structures["status"] == "ok") & (structures["level"] == "64")]
    text += "\n## Criterios de simplificación\n\nMediana a 64 ramas, mejor rama visible y mejor unión de 3.\n\n"
    rows = []
    for (field, tree, config, criterion), g in every.groupby(["field", "tree", "config", "criterion"]):
        rows.append([field, NAMES[tree], config, criterion, float(g["block_dice"].median()),
                     float(g["union3_dice"].median())])
    text += table(["campo", "árbol", "configuración", "criterio", "rama", "unión de 3"], rows)
    outside = structures[structures["status"] != "ok"]
    if len(outside):
        listed = outside[["case", "structure", "status", "inside"]].drop_duplicates(["case", "structure"])
        text += "\n## Fuera de la tabla principal\n\n" + table(
            ["paciente", "estructura", "motivo", "fracción dentro de la mejor caja"], listed.values.tolist())
    return text


def separability(pairs):
    text = "\n## Separabilidad\n\n"
    if not len(pairs):
        return text + "No hubo pares candidatos.\n"
    ok = pairs[(pairs["status"] == "ok") & (pairs["viewer_default"] == 1)]
    text += ("Separado: dos selecciones sin ramas compartidas, Dice ≥ 0.70 en ambas y fuga ≤ 0.10. "
             "k es el máximo de ramas por estructura.\n\n")
    rows = []
    for (field, config, tree, level), g in ok.groupby(["field", "config", "tree", "level"], sort=False):
        counts = [f"{int(g.loc[g['k'] == k, 'separated'].sum())}/{int((g['k'] == k).sum())}" for k in (1, 3)]
        rows.append([field, config, NAMES[tree], level, *counts])
    text += table(["campo", "configuración", "árbol", "ramas", "separados k=1", "separados k=3"], rows)
    best = ok[(ok["config"] == "viewer") & (ok["level"] == "64") & (ok["k"] == 3)]
    if len(best):
        text += "\nDetalle a 64 ramas y k=3 (configuración del visor):\n\n"
        text += table(["paciente", "campo", "árbol", "A", "B", "Dice A", "Dice B", "separado", "barrera s"],
                      [[r.case, r.field, NAMES[r.tree], r.a, r.b, r.dice_a, r.dice_b, "sí" if r.separated else "no",
                        r.barrier_s] for r in best.itertuples()])
    barred = ok[ok["tree"].isin(["merge", "split"]) & (ok["config"] == "viewer") & ok["barrier_s"].notna()]
    if len(barred):
        any_level = barred.groupby(["field", "tree", "case", "a", "b"], as_index=False).agg(
            s=("barrier_s", "first"), separated=("separated", "max"))
        rows = []
        for (field, tree), g in any_level.groupby(["field", "tree"]):
            with_barrier, without = g[g["s"] > 0], g[g["s"] <= 0]
            rows.append([field, NAMES[tree], f"{int(with_barrier['separated'].sum())}/{len(with_barrier)}",
                         f"{int(without['separated'].sum())}/{len(without)}"])
        text += ("\n### Barrera de intensidad\n\nPares separados con alguna configuración de ramas (64, 256 o "
                 "todas; k ≤ 3), según exista barrera (s > 0) en el mismo árbol.\n\n")
        text += table(["campo", "árbol", "con barrera", "sin barrera"], rows)
    return text


def comparators(baselines, structures):
    if not len(baselines):
        return ""
    ok = baselines[baselines["status"] == "ok"]
    shown = main_rows(structures)
    shown = shown[shown["level"] == "64"]
    text = ("\n## Comparadores\n\nAmbos se eligen mirando la referencia, igual que las ramas. Medianas sobre las "
            "estructuras.\n\n")
    rows = []
    for field, g in ok.groupby("field"):
        at = shown[shown["field"] == field]
        best = at.groupby(["case", "structure"])["union3_dice"].max()
        rows.append([field, float(g["interval_dice"].median()), float(g["connected_dice"].median()),
                     float(best.median()) if len(best) else np.nan])
    return text + table(["campo", "intervalo global de HU", "umbral conectado con semilla",
                         "unión de 3 ramas, mejor árbol"], rows)


def navigation(frame):
    if not len(frame):
        return ""
    ok = frame[frame["tree"] == "trilinear"]
    rows = [[field, int(k), float(g["recall_block"].mean()), float(g["random_block"].mean()),
             float(g["recall_subtree"].mean()), float(g["random_subtree"].mean())]
            for (field, k), g in ok.groupby(["field", "k"])]
    return ("\n## Navegación (sugerencias del árbol trilineal)\n\nFracción de estructuras con Dice ≥ 0.50 entre "
            "las k ramas sugeridas sin referencia, frente a k ramas al azar.\n\n"
            + table(["campo", "k", "rama", "rama al azar", "subárbol", "subárbol al azar"], rows))


def cost(trees, timings):
    if not len(trees):
        return ""
    rows = []
    keys = ["case", "field", "tree", "config"]
    paused = timings.set_index(keys)["paused_s"].to_dict() if "paused_s" in timings else {}
    for key, g in trees.groupby(keys):
        case, field, tree, config = key
        rows.append([case, field, NAMES[tree], config, len(g), int(g["voxels"].max()), int(g["nodes"].sum()),
                     float(g["build_s"].sum()), int(g["peak_mb"].max()), float(paused.get(key, np.nan))])
    return ("\n## Costo\n\nSi hubo pausa térmica, el tiempo de construcción la incluye y no es comparable.\n\n"
            + table(["paciente", "campo", "árbol", "configuración", "cajas", "vóxeles por caja", "nodos",
                     "construcción (s)", "memoria máxima (MB)", "pausa térmica (s)"], rows))


def canonical(path):
    return np.asarray(nib.as_closest_canonical(nib.load(path)).dataobj)


def overlay(run, dataset, case, field, name, scores, out):
    reference_path = dataset / case / "segmentations" / f"{name}.nii.gz"
    if not reference_path.exists():
        return False
    reference = canonical(reference_path) > 0
    if not reference.any():
        return False
    ct = canonical(dataset / case / "ct.nii.gz")
    z = int(reference.sum(axis=(0, 1)).argmax())
    figure, axes = plt.subplots(1, len(TREES), figsize=(4 * len(TREES), 5.0))
    found = False
    for axis, tree in zip(axes, TREES):
        axis.imshow(np.clip(ct[:, :, z].T, -200, 300), cmap="gray", origin="lower")
        path = run / "cases" / case / field / f"{tree}-viewer" / "masks" / f"{name}.nii.gz"
        title = NAMES[tree]
        if path.exists():
            selected = (canonical(path) > 0)[:, :, z].T
            colour = np.zeros((*selected.shape, 4))
            colour[selected] = (0.92, 0.41, 0.20, 0.55)
            axis.imshow(colour, origin="lower")
            found = True
        else:
            title += "\n(sin rama)"
        score = scores.get(tree)
        if score is not None:
            title += f"\nDice 3D {score:.2f}"
        if reference[:, :, z].any():
            axis.contour(reference[:, :, z].T, levels=[0.5], colors=["#1baf7a"], linewidths=1.4)
        axis.invert_xaxis()  # Radiological view: the patient's right on the left.
        axis.set_title(title, fontsize=10)
        axis.axis("off")
    figure.suptitle(f"{case} · {field} · {name} (verde: referencia; naranja: mejor rama visible, 64 ramas)",
                    fontsize=11)
    if found:
        figure.tight_layout(rect=(0, 0, 1, 0.92))
        figure.savefig(out / f"{case}-{field}-{name}.png", dpi=110)
    plt.close(figure)
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", type=pathlib.Path, required=True)
    parser.add_argument("--dataset", type=pathlib.Path, default=ROOT / "dataset/Totalsegmentator_dataset_small_v201")
    parser.add_argument("--overlays", default="liver,spleen,kidney_right,aorta,vertebrae_L1,lung_upper_lobe_left")
    args = parser.parse_args(argv)
    run = args.run
    structures, pairs, trees = read(run, "structures"), read(run, "pairs"), read(run, "trees")
    baselines, failures = read(run, "baselines"), read(run, "failures")
    out = run / "report"
    (out / "overlays").mkdir(parents=True, exist_ok=True)

    cases = sorted(structures["case"].unique())
    text = (f"# Resultados: {run.name}\n\nPacientes: {', '.join(cases)}. Piloto de desarrollo: sirve para revisar "
            "que las pruebas estén bien hechas, no para concluir sobre la hipótesis.\n\n")
    text += verification(trees, failures) + anatomy(structures) + separability(pairs)
    text += comparators(baselines, structures) + navigation(read(run, "navigation")) + cost(trees, read(run, "timings"))

    images = []
    shown = main_rows(structures)
    shown = shown[shown["level"] == "64"]
    for case in cases:
        for field in sorted(shown.loc[shown["case"] == case, "field"].unique()):
            for name in args.overlays.split(","):
                rows = shown[(shown["case"] == case) & (shown["field"] == field) & (shown["structure"] == name)]
                scores = dict(zip(rows["tree"], rows["block_dice"]))
                if overlay(run, args.dataset, case, field, name, scores, out / "overlays"):
                    images.append(f"overlays/{case}-{field}-{name}.png")
    if images:
        text += "\n## Cortes\n\n" + "".join(f"![{p}]({p})\n\n" for p in images)
    (out / "report.md").write_text(text)
    print(f"{out / 'report.md'} ({len(images)} images)")


if __name__ == "__main__":
    main()
