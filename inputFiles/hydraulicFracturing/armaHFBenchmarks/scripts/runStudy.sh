#!/usr/bin/env bash
# Run the smoke run or the mesh/time-step/regularization sensitivity study of one case.
#
# Edit the settings below, or override any of them from the shell, e.g.
#   CASE=HFB1b NP=8 ./runStudy.sh
#   SMOKE=1 ./runStudy.sh                     # smoke run of HFB1a: generate, run, convert
#   DRY_RUN=1 ./runStudy.sh                   # only print the commands
# Each stage calls runSensitivity.py / compareSensitivity.py; see WORKFLOW.md for details.
set -eo pipefail    # (no -u: macOS bash 3.2 treats empty arrays as unset)

# ----------------------------------------------------------------------------------------------
# Case and workspace
# ----------------------------------------------------------------------------------------------
CASE="${CASE:-HFB1a}"                   # HFB1a HFB1b HFB1c HFB2 HFB3 HFB4a HFB4b HFB5 HFB6
ARMA_HF_WORKDIR="${ARMA_HF_WORKDIR:-}"  # workspace for runs/ and results/ (set it here or in the environment;
                                        # empty: GEOS_ARMA-HF-Benchmark next to the GEOS checkout)

# ----------------------------------------------------------------------------------------------
# What to run
# ----------------------------------------------------------------------------------------------
SMOKE="${SMOKE:-0}"                         # 1: the smoke run only (coarse mesh, large steps, truncated);
                                            # 0: the sensitivity study set by the study parameters below
STUDY_TAG="${STUDY_TAG:-SensitivityStudy}"  # study folder under runs/<CASE>/ and results/<CASE>/
                                            # (must start with SensitivityStudy; ignored for the smoke run)
MAX_TIME="${MAX_TIME:-}"                    # truncate every setup at this time [s] (pipeline tests only)
VTK_OUTPUT="${VTK_OUTPUT:-0}"               # 1/0: write VTK output (visualization only) in the generated setups

# ----------------------------------------------------------------------------------------------
# Study parameters: the setups to generate and run. Empty = the baseline value, so with all of them
# empty only the baseline (the committed deck) runs; MESH_LEVELS=none or DT_LEVELS=none drops the
# baseline run. GENERATE merges the setups into the study of STUDY_TAG
# (results/<CASE>/<STUDY_TAG>/study.json, read by COMPARE), so a study can be built in batches; the
# other stages act on the setups given here.
# ----------------------------------------------------------------------------------------------
MESH_LEVELS="${MESH_LEVELS:-}"                    # element-size factors, e.g. "2 1 0.5" (2 = twice the baseline element size)
DT_LEVELS="${DT_LEVELS:-}"                        # time-step factors, e.g. "2 1 0.5" (2 = twice the baseline time step)
DEFAULT_APERTURE="${DEFAULT_APERTURE:-}"          # residual hydraulic apertures [m], e.g. "2e-5 1e-5"
MEAN_PERM_COEFF="${MEAN_PERM_COEFF:-}"            # meanPermCoefficient values, e.g. "0.6 0.8 0.9"
MESH_DT_COMBINATIONS="${MESH_DT_COMBINATIONS:-}"  # baseline: all input mesh levels at the baseline
                                                  #   time step, and all time-step levels on the baseline mesh
                                                  # all: every mesh level with every time-step level
SYMMETRY_CHECK="${SYMMETRY_CHECK:-}"              # 1: also run the full-domain deck at the baseline level
FAR_FIELD_DOUBLINGS="${FAR_FIELD_DOUBLINGS:-}"    # numbers of far-field size doublings, e.g. "4 5 6" (the
                                                  #   deck's own number is the baseline run)

# ----------------------------------------------------------------------------------------------
# Stages (1 = do it); they run in this order
# ----------------------------------------------------------------------------------------------
CLEAN_CASE="${CLEAN_CASE:-0}"      # delete runs/<CASE>/ and results/<CASE>/ in the workspace (asks to
                                   # confirm), and stop
PRINT_SETUPS="${PRINT_SETUPS:-0}"  # print the setups these settings produce in the terminal, and stop (writes no files)
UPDATE_DECKS="${UPDATE_DECKS:-0}"  # write one value each of MESH_LEVELS, DT_LEVELS, FAR_FIELD_DOUBLINGS,
                                   # DEFAULT_APERTURE and/or MEAN_PERM_COEFF into the committed decks
                                   # (they become the new baseline), and stop
GENERATE="${GENERATE:-1}"          # write the setup XML decks and run_info.json (an earlier run of a setup is reset
                                   # only if its input changed)
LAUNCH_RUNS="${LAUNCH_RUNS:-1}"    # run the setups here, one after another
EMIT_SLURM="${EMIT_SLURM:-0}"      # instead of LAUNCH_RUNS: write runs/<CASE>/<run>/job.sbatch for HPC
                                   # (set the SLURM options below for your cluster first)
CONVERT="${CONVERT:-1}"            # GEOS output -> organizer JSON for every finished setup
COMPARE="${COMPARE:-1}"            # sensitivity report (report.md, metrics.csv, plots/); not for SMOKE

# ----------------------------------------------------------------------------------------------
# Execution
# ----------------------------------------------------------------------------------------------
NP="${NP:-4}"                                      # MPI ranks per run (LAUNCH_RUNS)
FORCE_RERUN_FINISHED="${FORCE_RERUN_FINISHED:-0}"  # 1: rerun setups that already completed without error
GEOS_BIN="${GEOS_BIN:-}"                           # GEOS executable (empty: runCase.sh finds build-*/bin/geosx)
MPIRUN="${MPIRUN:-mpirun}"                         # MPI launcher for LAUNCH_RUNS
PLOTS="${PLOTS:-1}"                                # 0: skip the plots of the sensitivity report
PYTHON="${PYTHON:-python3}"
DRY_RUN="${DRY_RUN:-0}"                            # 1: print the commands without running them

# ----------------------------------------------------------------------------------------------
# HPC jobs (EMIT_SLURM); MPI ranks per job: NP
# ----------------------------------------------------------------------------------------------
SLURM_NODES="${SLURM_NODES:-1}"           # nodes per job
SLURM_TIME="${SLURM_TIME:-24:00:00}"      # wall-time limit per job
SLURM_PARTITION="${SLURM_PARTITION:-}"    # partition (empty: the cluster's default)
SLURM_ACCOUNT="${SLURM_ACCOUNT:-}"        # account to charge (empty: none)
SLURM_LAUNCHER="${SLURM_LAUNCHER:-srun}"  # MPI launcher inside the job

# ==============================================================================================
SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

run() {
  printf '$'; printf ' %q' "$@"; echo
  if [[ "$DRY_RUN" != 1 ]]; then "$@"; fi
}

common=(--case "$CASE")
[[ -n "$ARMA_HF_WORKDIR" ]] && common+=(--workdir "$ARMA_HF_WORKDIR")
select=()
[[ "$SMOKE" == 1 ]] && select+=(--smoke) || select+=(--tag "$STUDY_TAG")

# Study parameters ("none" passes the option without values: no setups for that parameter).
levels() {
  local option=$1 value=$2
  if [[ "$value" == none ]]; then select+=("$option")
  elif [[ -n "$value" ]]; then select+=("$option" $value); fi
}
if [[ "$SMOKE" != 1 ]]; then
  levels --meshLevels "$MESH_LEVELS"
  levels --dtLevels "$DT_LEVELS"
  levels --defaultAperture "$DEFAULT_APERTURE"
  levels --meanPermCoeff "$MEAN_PERM_COEFF"
  [[ -n "$MESH_DT_COMBINATIONS" ]] && select+=(--meshDtCombinations "$MESH_DT_COMBINATIONS")
  [[ "$SYMMETRY_CHECK" == 1 ]] && select+=(--symmetryCheck)
  [[ "$SYMMETRY_CHECK" == 0 ]] && select+=(--no-symmetryCheck)
  levels --farFieldDoublings "$FAR_FIELD_DOUBLINGS"
fi

if [[ "$CLEAN_CASE" == 1 ]]; then
  # Resolve the workspace and check the case name in Python (same rules as the other scripts).
  ws=$(WD="$ARMA_HF_WORKDIR" SC="$SCRIPTS" "$PYTHON" -c "import os, sys; sys.path.insert(0, os.environ['SC'])
from utilities import workspace
workspace.check_case('$CASE')
print(workspace.workdir(os.environ['WD'] or None))") || exit 1
  targets=()
  for d in "$ws/runs/$CASE" "$ws/results/$CASE"; do
    [[ -d "$d" ]] && targets+=("$d") && printf '  %s (%s)\n' "$d" "$(du -sh "$d" | cut -f1)"
  done
  if [[ ${#targets[@]} -eq 0 ]]; then echo "Nothing to delete for $CASE in $ws."; exit 0; fi
  if [[ "$DRY_RUN" == 1 ]]; then echo "DRY_RUN: would delete the folders above."; exit 0; fi
  read -r -t 120 -p "Delete these folders? [y/N] " answer || echo    # no answer in 2 min: keep
  if [[ "$answer" == [yY] ]]; then rm -rf -- "${targets[@]}" && echo "Deleted."; else echo "Kept."; fi
  exit 0
fi

if [[ "$PRINT_SETUPS" == 1 ]]; then
  run "$PYTHON" "$SCRIPTS/runSensitivity.py" "${common[@]}" "${select[@]}"
  exit 0
fi
if [[ "$UPDATE_DECKS" == 1 ]]; then
  run "$PYTHON" "$SCRIPTS/runSensitivity.py" "${common[@]}" "${select[@]}" --update-decks
  exit 0
fi

if [[ "$GENERATE" == 1 ]]; then
  extra=()
  [[ -n "$MAX_TIME" && "$SMOKE" != 1 ]] && extra+=(--max-time "$MAX_TIME")
  [[ "$VTK_OUTPUT" == 1 ]] && extra+=(--vtkOutput)
  run "$PYTHON" "$SCRIPTS/runSensitivity.py" "${common[@]}" "${select[@]}" --generate-xml "${extra[@]}"
fi

if [[ "$EMIT_SLURM" == 1 ]]; then
  extra=(-n "$NP" --slurmNodes "$SLURM_NODES" --slurmTime "$SLURM_TIME" --slurmLauncher "$SLURM_LAUNCHER")
  [[ -n "$SLURM_PARTITION" ]] && extra+=(--slurmPartition "$SLURM_PARTITION")
  [[ -n "$SLURM_ACCOUNT" ]] && extra+=(--slurmAccount "$SLURM_ACCOUNT")
  [[ -n "$GEOS_BIN" ]] && extra+=(--geos "$GEOS_BIN")
  run "$PYTHON" "$SCRIPTS/runSensitivity.py" "${common[@]}" "${select[@]}" --emit-jobs slurm "${extra[@]}"
  echo "Submit the jobs, e.g.: for f in <workdir>/runs/$CASE/$STUDY_TAG/*/job.sbatch; do sbatch \"\$f\"; done"
elif [[ "$LAUNCH_RUNS" == 1 ]]; then
  extra=(-n "$NP" --mpirun "$MPIRUN")
  [[ -n "$GEOS_BIN" ]] && extra+=(--geos "$GEOS_BIN")
  [[ "$FORCE_RERUN_FINISHED" == 1 ]] && extra+=(--forceRerunFinished)
  run "$PYTHON" "$SCRIPTS/runSensitivity.py" "${common[@]}" "${select[@]}" --launch local "${extra[@]}"
fi

if [[ "$CONVERT" == 1 ]]; then
  run "$PYTHON" "$SCRIPTS/runSensitivity.py" "${common[@]}" "${select[@]}" --convert
fi

if [[ "$COMPARE" == 1 && "$SMOKE" != 1 ]]; then
  extra=(--tag "$STUDY_TAG")
  [[ "$PLOTS" == 1 ]] || extra+=(--no-plots)
  run "$PYTHON" "$SCRIPTS/compareSensitivity.py" "${common[@]}" "${extra[@]}"
fi
