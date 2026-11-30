"""Mesh and time-step sensitivity study of one benchmark case.

    python runSensitivity.py --case HFB1a --generate-xml            # write the setup XML decks
    python runSensitivity.py --case HFB1a --launch local -n 8   # run them one after another
    python runSensitivity.py --case HFB1a --emit-jobs slurm     # or write one SLURM script per setup
    python runSensitivity.py --case HFB1a --convert             # GEOS output -> JSON for each finished setup
    python runSensitivity.py --case HFB1a --smoke --launch local -n 4 --convert   # short coarse smoke run

The setups are given on the command line (--meshLevels, --dtLevels, ...); a parameter not given keeps
the baseline value, so with no options only the baseline runs. <CASE>/sensitivityCheck.json holds
the report criteria and the smoke-run settings; SLURM options are given on the command line. Setups
start from the symmetric deck and go to
$ARMA_HF_WORKDIR/runs/<CASE>/<tag>/<setup>/ (tag "SensitivityStudy" by default; smoke run:
runs/<CASE>/Smoke/), their JSON to results/<CASE>/<tag>/. Compare them with compareSensitivity.py.
The far field (blocks of 4 elements, each doubling the element size, out to the boundary) is a
study parameter too (--farFieldDoublings).
--update-decks writes one value of --meshLevels, --dtLevels, --farFieldDoublings, --defaultAperture
and/or --meanPermCoeff into the committed decks, which become the new baseline.
A truncated test study (--tag SensitivityStudy_test --max-time 300) exercises the whole chain cheaply.
Every forceDt of the deck, including the small first steps, is multiplied by the time-step level.
"""
import argparse
import hashlib
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utilities import workspace    # noqa: E402
from utilities.deckInfo import Deck    # noqa: E402
from utilities.variants import (
    SEED_RULE,
    apply_levels,
    check_seed_rule,
    deck_far_field_doublings,
    mesh_size_levels,
    seed_scale_axes,
    set_base_parameters,
    variant_name,
    make_variant,
    mean_perm_coefficient,
    residual_aperture,    # noqa: E402
    rewrite_in_place)

SCRIPTS = Path(__file__).resolve().parent

SLURM_TEMPLATE = """#!/bin/bash
#SBATCH --job-name={job}
#SBATCH --nodes={nodes}
#SBATCH --ntasks={ntasks}
#SBATCH --time={time}{extra}
set -e
export ARMA_HF_WORKDIR={workdir}
{scripts}/runCase.sh {case} {xml} -n {ntasks} --run {run} --mpirun "{mpirun}" {geos}
python3 {scripts}/convertHDF5ToJSON.py --case {case} --run {run} --overwrite
"""

BASELINE_DECK = None    # committed deck of the case (the baseline), set in main(); names setups by element size
BASELINE = {"mesh": 1, "dt": 1}    # the baseline is the committed deck as is; levels are factors relative to it


def label(mesh, dt, prefix="", suffix=""):
    return variant_name(BASELINE_DECK, mesh, dt, prefix, suffix)


def variant_list(study, deck_aperture, deck_mean_perm, deck_far):
    """[(name, deck, mesh, dt, far_doublings, base_changes)] for the configured study.

    Mesh and time-step levels are factors on the element sizes and time steps of the baseline (the
    committed deck): 2 = twice as large, so coarser. The mesh in each entry is the element-count
    factor applied to the baseline blocks (1 / mesh level).
    mesh_dt_combinations "baseline": all mesh levels at the baseline time step and all time-step
    levels on the baseline mesh; "all": every mesh level with every time-step level.
    far_doublings is None (the deck's far field) or the number of far-field size doublings.
    base_changes is {} (committed base), {"aperture": w} or {"mean_perm": c}.
    """
    ref = BASELINE
    deck = study.get("deck", "symmetric")
    meshes, dts = [1.0 / s for s in mesh_size_levels(study)], study["dt_levels"]
    if study.get("mesh_dt_combinations", "baseline") == "all":
        pairs = [(m, d) for m in meshes for d in dts]
    else:
        pairs = [(m, ref["dt"]) for m in meshes] + [(ref["mesh"], d) for d in dts if d != ref["dt"]]
    # Only the given setups: the baseline (mesh 1, dt 1) is included when the levels contain it.
    pairs = list(dict.fromkeys(pairs))
    out = [(label(m, d), deck, m, d, None, {}) for m, d in pairs]
    for w in study.get("aperture_levels_m", []):
        if abs(w - deck_aperture) > 1e-12 * deck_aperture:
            out.append((label(ref["mesh"], ref["dt"], suffix=f"_w{w:g}"), deck, ref["mesh"], ref["dt"], None, {
                "aperture": w
            }))
    for c in study.get("mean_perm_levels", []):
        if abs(c - deck_mean_perm) > 1e-12:
            out.append((label(ref["mesh"], ref["dt"], suffix=f"_mpc{c:g}"), deck, ref["mesh"], ref["dt"], None, {
                "mean_perm": c
            }))
    if study.get("symmetry_check"):
        out.append((label(ref["mesh"], ref["dt"], "full_"), "full", ref["mesh"], ref["dt"], None, {}))
    for n in study.get("far_field_doublings", []):
        if n != deck_far:    # the deck's own far field is the baseline run itself
            out.append((label(ref["mesh"], ref["dt"], suffix=f"_far{n}"), deck, ref["mesh"], ref["dt"], n, {}))
    return out


# Study parameters: command-line option -> study key.
OVERRIDES = {
    "meshLevels": "mesh_size_levels",
    "dtLevels": "dt_levels",
    "defaultAperture": "aperture_levels_m",
    "meanPermCoeff": "mean_perm_levels",
    "meshDtCombinations": "mesh_dt_combinations",
    "symmetryCheck": "symmetry_check",
    "farFieldDoublings": "far_field_doublings",
}

# A parameter not given on the command line keeps its baseline value.
BASELINE_AXES = {
    "mesh_size_levels": [1.0],
    "dt_levels": [1.0],
    "aperture_levels_m": [],
    "mean_perm_levels": [],
    "mesh_dt_combinations": "baseline",
    "symmetry_check": False,
    "far_field_doublings": [],
}


def effective_study(settings, args):
    """The settings of sensitivityCheck.json plus the study parameters from the command line."""
    study = {key: value for key, value in settings.items() if key not in BASELINE_AXES and key != "mesh_levels"}
    study.update(BASELINE_AXES)
    for option, key in OVERRIDES.items():
        value = getattr(args, option)
        if value is not None:
            study[key] = value
    return study


def merge_studies(saved, new):
    """Saved study of a tag extended by newly generated setups (union of levels and checks)."""
    merged = {key: value for key, value in saved.items() if key != "mesh_levels"}
    for key in ("dt_levels", "aperture_levels_m", "mean_perm_levels", "far_field_doublings"):
        merged[key] = sorted(set(saved.get(key, [])) | set(new.get(key, [])))
    merged["mesh_size_levels"] = sorted(set(mesh_size_levels(saved)) | set(mesh_size_levels(new)))
    merged["symmetry_check"] = bool(saved.get("symmetry_check")) or bool(new.get("symmetry_check"))
    merged.pop("domain_check", None)
    if new.get("mesh_dt_combinations") == "all":
        merged["mesh_dt_combinations"] = "all"
    return merged


def input_hash(xml):
    """Fingerprint of a setup's input: its deck and every file it includes (e.g. the committed base)."""
    digest = hashlib.sha256(Path(xml).read_bytes())
    for node in re.finditer(r'<File\s+name="([^"]+)"', Path(xml).read_text()):
        included = Path(node.group(1)) if Path(node.group(1)).is_absolute() else Path(xml).parent / node.group(1)
        digest.update(included.read_bytes())
    return digest.hexdigest()


def update_decks(case, args):
    """Write single levels into the committed decks: mesh, time step and far field into the
    symmetric and full decks, residual aperture and meanPermCoefficient into the base deck."""

    def single(option):
        values = getattr(args, option)
        if values is not None and len(values) != 1:
            raise SystemExit(f"--update-decks takes one value of --{option}.")
        return values[0] if values else None

    size, dt, far = single("meshLevels"), single("dtLevels"), single("farFieldDoublings")
    aperture, mean_perm = single("defaultAperture"), single("meanPermCoeff")
    if all(v is None for v in (size, dt, far, aperture, mean_perm)):
        raise SystemExit("--update-decks needs a value of --meshLevels, --dtLevels, --farFieldDoublings, "
                         "--defaultAperture or --meanPermCoeff.")
    if any(v is not None for v in (size, dt, far)):
        for deck_name in ("symmetric", "full"):
            path = workspace.deck_path(case, deck_name)
            axes = seed_scale_axes(Deck(path))
            rewrite_in_place(path, lambda root: apply_levels(root, axes, 1.0 / (size or 1.0), dt or 1.0, far))
            deck = Deck(path)
            check_seed_rule(deck, SEED_RULE, axes)
            hx, hz = float(min(deck.x[1:] - deck.x[:-1])), float(min(deck.z[1:] - deck.z[:-1]))
            text = path.read_text()    # header comment: element size of the refined zone
            path.write_text(
                re.sub(r"refined in-plane zone of [\d.e+-]+ m x [\d.e+-]+ m elements",
                       f"refined in-plane zone of {hx:g} m x {hz:g} m elements",
                       text,
                       count=1))
            print(f"{path.name}: elements {hx:g} m x {hz:g} m, {deck.num_cells()} cells, "
                  f"far field {deck_far_field_doublings(path)} doublings, time steps x{dt or 1:g}")
    if aperture is not None or mean_perm is not None:
        path = workspace.deck_path(case, "base")
        changes = rewrite_in_place(path, lambda root: set_base_parameters(root, aperture, mean_perm, path))
        print(f"{path.name}: {', '.join(changes)}")
    print("Update the case README (Baseline numerical setup). A finer mesh or a smaller residual aperture may "
          "need smaller first time steps (WORKFLOW.md section 3).")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", required=True)
    parser.add_argument("--workdir")
    parser.add_argument("--generate-xml",
                        action="store_true",
                        help="write the setup XML decks (and run_info.json) into runs/<CASE>/<tag>/; no run")
    parser.add_argument("--launch", choices=["local"], help="run the setups locally, one after another")
    parser.add_argument("--emit-jobs", choices=["slurm"], help="write a job script per setup")
    parser.add_argument("--convert", action="store_true", help="convert finished setups to JSON")
    parser.add_argument("--smoke", action="store_true", help="act on the smoke run only (coarse, truncated)")
    study_options = parser.add_argument_group(
        "study parameters", "the setups to generate and run. A parameter not given keeps its baseline value (mesh and "
        "time-step factor 1, the deck's aperture, meanPermCoefficient and far field, no symmetry check), so with "
        "none of these options only the baseline runs; --meshLevels or --dtLevels without values drops the "
        "baseline run. --generate-xml merges the setups into results/<CASE>/<tag>/study.json, which "
        "compareSensitivity.py reads; --launch/--emit-jobs/--convert act on the setups given here.")
    study_options.add_argument("--meshLevels",
                               nargs="*",
                               type=float,
                               help="element-size factors (2 = twice the baseline element size)")
    study_options.add_argument("--dtLevels",
                               nargs="*",
                               type=float,
                               help="time-step factors (2 = twice the baseline time step)")
    study_options.add_argument("--defaultAperture",
                               nargs="*",
                               type=float,
                               help="residual hydraulic apertures to test [m] (defaultAperture)")
    study_options.add_argument("--meanPermCoeff", nargs="*", type=float, help="meanPermCoefficient values to test")
    study_options.add_argument("--meshDtCombinations",
                               choices=["baseline", "all"],
                               help="baseline: all input mesh levels at the baseline time step, and all time-step "
                               "levels on the baseline mesh; all: every mesh level with every time-step level")
    study_options.add_argument("--symmetryCheck",
                               action=argparse.BooleanOptionalAction,
                               default=None,
                               help="run the full-domain deck at the baseline level")
    study_options.add_argument("--farFieldDoublings",
                               nargs="*",
                               type=int,
                               help="numbers of far-field size doublings to test (the deck's own number is the "
                               "baseline)")
    parser.add_argument("-n", type=int, default=1, help="MPI ranks per run (local launch and SLURM jobs)")
    slurm = parser.add_argument_group("SLURM jobs (--emit-jobs slurm)")
    slurm.add_argument("--slurmNodes", type=int, default=1, help="nodes per job (default 1)")
    slurm.add_argument("--slurmTime", default="24:00:00", help="wall-time limit per job (default 24:00:00)")
    slurm.add_argument("--slurmPartition", default="", help="partition (default: the cluster's default)")
    slurm.add_argument("--slurmAccount", default="", help="account to charge (default: none)")
    slurm.add_argument("--slurmLauncher", default="srun", help="MPI launcher inside the job (default srun)")
    parser.add_argument("--geos", default="", help="GEOS executable (default: runCase.sh search)")
    parser.add_argument("--mpirun", default="mpirun")
    parser.add_argument("--forceRerunFinished",
                        action="store_true",
                        help="rerun setups that already completed without error instead of skipping them")
    parser.add_argument("--tag", default="SensitivityStudy", help="study folder name (default: SensitivityStudy)")
    parser.add_argument("--max-time", type=float, help="truncate every setup at this time (pipeline tests)")
    parser.add_argument("--vtkOutput",
                        action=argparse.BooleanOptionalAction,
                        default=False,
                        help="write VTK output (visualization only) in the generated setups (default: off)")
    parser.add_argument("--update-decks",
                        action="store_true",
                        help="write one value of --meshLevels, --dtLevels, --farFieldDoublings, "
                        "--defaultAperture and/or --meanPermCoeff into the committed decks (the new baseline), "
                        "and stop")
    args = parser.parse_args()

    case = workspace.check_case(args.case)
    work = workspace.workdir(args.workdir)
    study = workspace.sensitivity_check(case)
    global BASELINE_DECK
    BASELINE_DECK = Deck(workspace.deck_path(case, study.get("deck", "symmetric")))

    if args.update_decks:
        update_decks(case, args)
        return

    if args.smoke:
        q = study["smoke"]
        # Smoke "mesh" and "dt" are element-size and time-step factors like the study levels.
        variants = [("Smoke", study.get("deck", "symmetric"), 1.0 / q["mesh"], q["dt"], None, {})]
        runs = {"Smoke": "Smoke"}
    else:
        if not args.tag.startswith("SensitivityStudy"):
            raise SystemExit("--tag must start with 'SensitivityStudy'.")
        # The setups come from the command line; --generate-xml merges them into the saved study of
        # this tag, which compareSensitivity.py reads.
        study = effective_study(study, args)
        if args.generate_xml:
            saved_path = workspace.study_file(work, case, args.tag)
            saved = workspace.read_json(saved_path)
            workspace.write_json(saved_path, merge_studies(saved, study) if saved else study)
        ref_path = workspace.deck_path(case, study.get("deck", "symmetric"))
        ref_deck = Deck(ref_path)
        variants = variant_list(study, residual_aperture(ref_deck), mean_perm_coefficient(ref_deck),
                                deck_far_field_doublings(ref_path))
        runs = {name: f"{args.tag}/{name}" for name, *_ in variants}
    if not (args.generate_xml or args.launch or args.emit_jobs or args.convert):
        for name, deck, mesh, dt, far, base in variants:
            print(f"{name:24s} deck={deck:9s} size x{1 / mesh:g} dt x{dt:g} far={'deck' if far is None else far} "
                  f"w_res={base['aperture'] if 'aperture' in base else 'deck'} "
                  f"meanPerm={base['mean_perm'] if 'mean_perm' in base else 'deck'}")
        return

    if args.generate_xml:
        catalog = {}
        for name, deck, mesh, dt, far, base in variants:
            run_path = workspace.run_dir(work, case, runs[name])
            info = make_variant(workspace.deck_path(case, deck),
                                run_path / f"{case}.xml",
                                mesh=mesh,
                                dt=dt,
                                far_doublings=far,
                                aperture=base.get("aperture"),
                                mean_perm=base.get("mean_perm"),
                                max_time=study["smoke"]["max_time_s"] if args.smoke else args.max_time,
                                vtk=args.vtkOutput,
                                label=name)
            info["deck"] = deck
            info["input_hash"] = input_hash(run_path / f"{case}.xml")
            # A changed input (deck or any file it includes) invalidates an earlier run of this setup;
            # an unchanged one keeps it.
            old = workspace.read_json(run_path / "run_info.json", {})
            if old.get("exit_code") is not None and old.get("setup_info", {}).get("input_hash") == info["input_hash"]:
                print(f"{name}: input unchanged, earlier run kept")
            else:
                workspace.write_json(run_path / "run_info.json", {"setup": name, "setup_info": info})
            catalog[name] = info
            print(f"{name:24s} {info['cells']:>10d} cells, h_min {info['mesh_size_min_m']:g} m -> {run_path}")
        if not args.smoke:
            # Add to the catalog of earlier calls on this tag (a study can be generated in batches).
            catalog_path = workspace.run_dir(work, case, args.tag) / "catalog.json"
            workspace.write_json(catalog_path, {**workspace.read_json(catalog_path, {}), **catalog})

    for name, *_ in variants:
        run = runs[name]
        run_path = workspace.run_dir(work, case, run)
        xml = run_path / f"{case}.xml"
        if (args.launch or args.emit_jobs) and not xml.is_file():
            raise SystemExit(f"{xml} missing; run with --generate-xml first.")
        if args.emit_jobs:
            extra = "".join(f"\n#SBATCH --{k}={v}"
                            for k, v in (("partition", args.slurmPartition), ("account", args.slurmAccount)) if v)
            script = SLURM_TEMPLATE.format(job=f"{case}_{name}",
                                           nodes=args.slurmNodes,
                                           ntasks=args.n,
                                           time=args.slurmTime,
                                           extra=extra,
                                           workdir=work,
                                           scripts=SCRIPTS,
                                           case=case,
                                           xml=xml,
                                           run=run,
                                           mpirun=args.slurmLauncher,
                                           geos=f"--geos {args.geos}" if args.geos else "")
            (run_path / "job.sbatch").write_text(script)
            print(f"wrote {run_path / 'job.sbatch'}")
        if args.launch:
            run_info = workspace.read_json(run_path / "run_info.json", {})
            if run_info.get("exit_code") == 0 and not args.forceRerunFinished:
                print(f"{name}: already completed without error, skipping (use --forceRerunFinished to rerun)")
            else:
                cmd = [
                    str(SCRIPTS / "runCase.sh"), case,
                    str(xml), "-n",
                    str(args.n), "--run", run, "--mpirun", args.mpirun
                ]
                cmd += ["--workdir", str(work)] + (["--geos", args.geos] if args.geos else [])
                print("$", " ".join(cmd))
                status = subprocess.call(cmd, stdout=subprocess.DEVNULL)
                if status == 0:
                    print(f"{name}: run completed without error")
                else:
                    print(f"{name}: run failed (exit code {status}); see {run_path / 'geos.log'}")
        if args.convert:
            if not (run_path / "fracture_fields.hdf5").is_file():
                print(f"{name}: no output yet, skipping conversion")
                continue
            cmd = [sys.executable, str(SCRIPTS / "convertHDF5ToJSON.py"), "--case", case, "--run", run, "--overwrite"]
            subprocess.call(cmd + ["--workdir", str(work)])


if __name__ == "__main__":
    main()
