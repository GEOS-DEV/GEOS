"""Compare the sensitivity setups of a case and recommend the level to submit.

    python compareSensitivity.py --case HFB1a

Reads results/<CASE>/SensitivityStudy/<setup>.json (written by runSensitivity.py --convert), the
study.json saved there by runSensitivity.py --generate-xml and <CASE>/sensitivityCheck.json (tolerance,
metrics), and writes report.md, metrics.csv and plots/ next to them.

The baseline is the committed deck; mesh and time-step levels are factors relative to it. Each
level is compared with the next finer one of its series (mesh series at the baseline time step,
time-step series at the baseline mesh, residual-aperture series from the largest to the smallest
value, meanPermCoefficient series from the smallest to the largest value and far-field series
from the fewest to the most size doublings, all at the baseline mesh and time step; no order/GCI
for these three). Pressures are compared as net pressures
relative to the payzone normal stress. Every pair is compared at the metric times of the case
(sensitivityCheck.json metric_times_s, snapshot times after the start-up), one table per time:
relative difference |a - b| / |b| of each primary metric, front mismatch (area inside only one of the two fronts / area of the finer one)
and relative L2 difference of the opening field. The recommended level is the coarsest one whose
difference with the next level is within the tolerance for every primary metric at every metric
time.
"""
import argparse
import csv
import math
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utilities import workspace    # noqa: E402
from utilities.convergence import (    # noqa: E402
    Result, field_difference_at, front_mismatch_at, gci_fine, observed_order, richardson, value_difference)
from utilities.deckInfo import Deck    # noqa: E402
from utilities.variants import (deck_far_field_doublings, element_size_label, mean_perm_coefficient, mesh_size_levels,
                                residual_aperture, variant_name)    # noqa: E402

BASELINE_DECK = None    # committed deck of the case (the baseline), set in main(); names setups by element size
BASELINE = {"mesh": 1, "dt": 1}    # the baseline is the committed deck as is; levels are factors relative to it


def label(mesh, dt, prefix="", suffix=""):
    return variant_name(BASELINE_DECK, mesh, dt, prefix, suffix)


def pair_metrics(res, ref, study, t):
    """{metric: relative difference} of res against ref at time t (nan where unavailable)."""
    out = {}
    for name in study["primary_metrics"]:
        try:
            out[name] = value_difference(res, ref, name, t)
        except KeyError:
            out[name] = math.nan
    out["front"] = front_mismatch_at(res, ref, t)
    out["opening field"] = field_difference_at(res, ref, "opening_mm", t)
    return out


# Per series: section title, table column and the value shown for a level (f, setup name).
TITLES = {
    "mesh": ("Element size", "element size"),
    "dt": ("Time step", "time step (× baseline)"),
    "aperture": ("Residual hydraulic aperture", "residual aperture"),
    "meanperm": ("meanPermCoefficient", "meanPermCoefficient"),
    "far": ("Far-field doubling blocks", "doubling blocks"),
}


def level_value(kind, f):
    """The studied parameter's value for level f of a series."""
    if kind == "mesh":
        text = element_size_label(BASELINE_DECK, f)[1:]    # e.g. "8m", "5x2.5m", "6.25mm"
        return re.sub(r"(mm|m)$", r" \1", text).replace("x", " × ")
    if kind == "dt":
        return f"×{1.0 / f:g}"
    if kind == "aperture":
        return f"{f:g} m"
    return f"{f:g}"


def cell(x):
    return f"{x:.2%}" if np.isfinite(x) else "n/a"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", required=True)
    parser.add_argument("--workdir")
    parser.add_argument("--no-plots", action="store_true")
    parser.add_argument("--tag", default="SensitivityStudy", help="study folder name (default: SensitivityStudy)")
    args = parser.parse_args()

    case = workspace.check_case(args.case)
    work = workspace.workdir(args.workdir)
    # The setups generated for this tag (saved by runSensitivity.py --generate-xml).
    saved = workspace.study_file(work, case, args.tag)
    study = workspace.read_json(saved)
    if study is None:
        raise SystemExit(f"{saved} not found; generate the study with runSensitivity.py --generate-xml first.")
    study.update(workspace.sensitivity_check(case))    # current criteria
    out_dir = workspace.results_dir(work, case) / args.tag
    global BASELINE_DECK
    BASELINE_DECK = Deck(workspace.deck_path(case, study.get("deck", "symmetric")))
    p_ref = Deck(workspace.deck_path(case, "symmetric")).payzone_normal_stress()
    results = {}
    for path in sorted(out_dir.glob("*.json")):
        if path.name != saved.name:    # study.json holds the settings, not a result
            results[path.stem] = Result(workspace.read_json(path), p_ref)
    if not results:
        raise SystemExit(f"No setup JSON in {out_dir}; run runSensitivity.py --convert first.")

    ref = BASELINE
    tol = study["tolerance"]
    series = {
    # Coarsest first; the first entry is the refinement relative to the baseline (for the order/GCI ratio).
        "mesh": [(1.0 / s, label(1.0 / s, ref["dt"])) for s in sorted(mesh_size_levels(study), reverse=True)],
        "dt": [(1.0 / d, label(ref["mesh"], d)) for d in sorted(study.get("dt_levels", []), reverse=True)],
    }
    if study.get("aperture_levels_m"):
        # Largest (most regularized) first; the deck value is the baseline run itself.
        w_deck = residual_aperture(Deck(workspace.deck_path(case, study.get("deck", "symmetric"))))
        series["aperture"] = [(w, label(ref["mesh"], ref["dt"]) if abs(w - w_deck) <= 1e-12 *
                               w_deck else label(ref["mesh"], ref["dt"], suffix=f"_w{w:g}"))
                              for w in sorted(study["aperture_levels_m"], reverse=True)]
    if study.get("mean_perm_levels"):
        # Smallest coefficient (most regularized) first; the deck value is the baseline run itself.
        c_deck = mean_perm_coefficient(Deck(workspace.deck_path(case, study.get("deck", "symmetric"))))
        series["meanperm"] = [(c, label(ref["mesh"], ref["dt"])
                               if abs(c - c_deck) <= 1e-12 else label(ref["mesh"], ref["dt"], suffix=f"_mpc{c:g}"))
                              for c in sorted(study["mean_perm_levels"])]
    if study.get("far_field_doublings"):
        # Fewest doublings (smallest domain) first; the deck value is the baseline run itself.
        n_deck = deck_far_field_doublings(workspace.deck_path(case, study.get("deck", "symmetric")))
        series["far"] = [
            (n, label(ref["mesh"], ref["dt"]) if n == n_deck else label(ref["mesh"], ref["dt"], suffix=f"_far{n}"))
            for n in sorted(study["far_field_doublings"])
        ]
    csv_rows, md = [], [f"# {case} mesh / time-step / regularization / far-field sensitivity", ""]
    times = study["metric_times_s"]
    columns = study["primary_metrics"] + ["front", "opening field"]
    md.append(
        f"Compared at t = {', '.join(f'{t:g}' for t in times)} s. Tolerance on primary metrics: {tol:.1%} "
        "(relative difference |a - b| / |b| at each time; front = area inside only one of the two fronts / area of the finer one; opening field = "
        "relative L2 over the reporting grid).")
    md.append(
        f"Net pressures relative to the payzone sigma_y = {p_ref * 1e-6:g} MPa. Available setups: {', '.join(results)}."
    )
    # Runs that stopped early are compared only up to their final time, and never recommended.
    partial = {
        n: r.raw["metadata"].get("final_time_s")
        for n, r in results.items() if r.raw.get("metadata", {}).get("simulation_complete") is False
    }
    if partial:
        md.append("**Partial runs** (stopped early; compared only up to their final time, never recommended): " +
                  ", ".join(f"{n} (stopped at {t:g} s)" for n, t in partial.items()) + ".")
    recommendation = {}
    for kind, levels in series.items():
        avail = [(f, n) for f, n in levels if n in results]
        title, column = TITLES[kind]
        base = label(ref["mesh"], ref["dt"])
        shown = {
            n: level_value(kind, f) + (" (baseline)" if n == base else "") + (" (partial)" if n in partial else "")
            for f, n in avail
        }
        md += ["", f"## {title}", ""]
        if len(avail) < 2:
            md.append("Fewer than two finished levels; nothing to compare yet.")
            continue
        vs = "compared with (next finer)" if kind in ("mesh", "dt") else "compared with (next level)"
        pairs = list(zip(avail[:-1], avail[1:]))
        diffs = {
            (na, nb, t): pair_metrics(results[na], results[nb], study, t)
            for (_, na), (_, nb) in pairs
            for t in times
        }
        for t in times:
            md += ([""] if md[-1] else []) + [
                f"### t = {t:g} s ({t / 60:g} min)", "", f"| {column} | {vs} | " + " | ".join(columns) + " |", "|---" *
                (len(columns) + 2) + "|"
            ]
            for (_, na), (_, nb) in pairs:
                d = diffs[(na, nb, t)]
                md.append(f"| {shown[na]} | {shown[nb]} | " + " | ".join(cell(d[c]) for c in columns) + " |")
                for c in columns:
                    csv_rows.append({
                        "series": kind,
                        "level": na,
                        "compared_with": nb,
                        "level_value": level_value(kind,
                                                   dict((n, f) for f, n in avail)[na]),
                        "compared_value": level_value(kind,
                                                      dict((n, f) for f, n in avail)[nb]),
                        "time_s": t,
                        "metric": c,
                        "rel_diff": d[c]
                    })
        accepted = None
        for (_, na), (_, nb) in pairs:
            ok = all(diffs[(na, nb, t)][m] <= tol for t in times for m in study["primary_metrics"]
                     if np.isfinite(diffs[(na, nb, t)][m]))
            if ok and na not in partial and nb not in partial and accepted is None:
                accepted = na
        recommendation[kind] = accepted
        if len(avail) >= 3 and kind in ("mesh", "dt"):
            md += ["", f"Three-level estimates ({', '.join(shown[n] for _, n in avail[-3:])}):", ""]
            md.append("| metric @ time | coarse | medium | fine | order | extrapolated | GCI fine |")
            md.append("|---|---|---|---|---|---|---|")
            ratio = avail[-1][0] / avail[-2][0]    # both series hold refinement factors
            for m in study["primary_metrics"]:
                for tm in study["metric_times_s"]:
                    vals = []
                    for _, n in avail[-3:]:
                        try:
                            t, v = results[n].series(m)
                        except KeyError:
                            break
                        hit = np.flatnonzero(np.abs(t - tm) <= 1e-6)
                        vals.append(float(v[hit[0]]) if len(hit) else math.nan)
                    if len(vals) != 3 or not np.all(np.isfinite(vals)):
                        continue
                    p = observed_order(*vals, ratio)
                    md.append(
                        f"| {m} @ {tm:g} s | {vals[0]:.5g} | {vals[1]:.5g} | {vals[2]:.5g} | {p:.2f} | "
                        f"{richardson(vals[1], vals[2], ratio, p):.5g} | {gci_fine(vals[1], vals[2], ratio, p):.2%} |")
        further = {
            "aperture": "decrease the residual aperture further",
            "meanperm": "regularization matters; report the spread",
            "far": "add far-field doublings"
        }.get(kind, "refine further")
        chosen = f"{shown[accepted]} (setup {accepted})" if accepted else "none within tolerance; " + further
        md += ["", f"Recommended {column}: **{chosen}**"]

    full, baseline = label(ref["mesh"], ref["dt"], "full_"), label(ref["mesh"], ref["dt"])
    if full in results and baseline in results:
        md += [
            "", f"## symmetry check: full deck against the baseline {baseline}", "",
            "| time | " + " | ".join(columns) + " |", "|---" * (len(columns) + 1) + "|"
        ]
        for t in times:
            d = pair_metrics(results[full], results[baseline], study, t)
            md.append(f"| {t:g} s | " + " | ".join(cell(d[c]) for c in columns) + " |")
            for c in columns:
                csv_rows.append({
                    "series": "symmetry",
                    "level": full,
                    "compared_with": baseline,
                    "time_s": t,
                    "metric": c,
                    "rel_diff": d[c]
                })

    md += ["", "Record the chosen level in the case README (Final chosen parameters)."]
    (out_dir / "report.md").write_text("\n".join(md) + "\n")
    keys = sorted(
        {k
         for r in csv_rows
         for k in r},
        key=lambda k:
        (["series", "level", "compared_with", "level_value", "compared_value", "time_s", "metric"] + [k]).index(k))
    with open(out_dir / "metrics.csv", "w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(csv_rows)
    if not args.no_plots:
        plotted = dict(series)
        if full in results and baseline in results:    # symmetry check: same plots as a two-level series
            plotted["symmetry"] = [(None, baseline), (None, full)]
        plot(results, study, plotted, out_dir / "plots", case)
    print("\n".join(md))
    print(f"\nWrote {out_dir / 'report.md'} and {out_dir / 'metrics.csv'}")


def plot(results, study, series, folder, case):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    folder.mkdir(parents=True, exist_ok=True)
    for kind, levels in series.items():
        avail = [n for _, n in levels if n in results]
        if not avail:
            continue
        metrics = study["primary_metrics"]
        fig, axes = plt.subplots(1, len(metrics), figsize=(4.2 * len(metrics), 3.4), constrained_layout=True)
        for ax, m in zip(np.atleast_1d(axes), metrics):
            for n in avail:
                try:
                    t, v = results[n].series(m)
                except KeyError:
                    continue
                ax.plot(t / 60.0, v, label=n, marker="." if m == "radius" else None)
            ax.set_xlabel("time [min]")
            ax.set_title(m)
        np.atleast_1d(axes)[0].legend(fontsize=7)
        fig.suptitle(f"{case}: {kind} series")
        fig.savefig(folder / f"{kind}_histories.png", dpi=130)
        plt.close(fig)
        times = sorted(max((results[n].fronts for n in avail), key=len))    # a partial run may have none
        picks = [times[i] for i in sorted({0, len(times) // 2, len(times) - 1})] if times else []
        if picks:
            fig, axes = plt.subplots(1, len(picks), figsize=(4.2 * len(picks), 4), constrained_layout=True)
            for ax, t in zip(np.atleast_1d(axes), picks):
                for n in avail:
                    f = results[n].fronts.get(t)
                    if f is not None and len(f):
                        closed = np.vstack((f, f[:1]))
                        ax.plot(closed[:, 0], closed[:, 1], label=n, linewidth=1)
                ax.set_aspect("equal")
                ax.set_title(f"front at {t / 60:g} min")
            np.atleast_1d(axes)[0].legend(fontsize=7)
            fig.savefig(folder / f"{kind}_fronts.png", dpi=130)
            plt.close(fig)


if __name__ == "__main__":
    main()
