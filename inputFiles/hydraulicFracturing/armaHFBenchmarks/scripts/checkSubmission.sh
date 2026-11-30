#!/usr/bin/env bash
# Convert a run to the organizer JSON (optional), check it, and copy it to the submission folder.
#
# Edit the settings below, or override any of them from the shell, e.g.
#   CASE=HFB1b ./checkSubmission.sh                        # convert + check the production run
#   RUN=Smoke CONVERT=1 ./checkSubmission.sh               # check the smoke run of HFB1a
#   JSON=/path/to/HFB1a.json CONVERT=0 ./checkSubmission.sh
#   DRY_RUN=1 ./checkSubmission.sh                         # only print the commands
# Afterwards, run the organizer notebook notebooks/check_hf_submission.ipynb and inspect every figure.
set -eo pipefail    # (no -u: macOS bash 3.2 treats empty arrays as unset)

# ----------------------------------------------------------------------------------------------
# Case and workspace
# ----------------------------------------------------------------------------------------------
CASE="${CASE:-HFB1a}"                   # HFB1a HFB1b HFB1c HFB2 HFB3 HFB4a HFB4b HFB5 HFB6
ARMA_HF_WORKDIR="${ARMA_HF_WORKDIR:-}"  # workspace for runs/ and results/ (set it here or in the environment;
                                        # empty: GEOS_ARMA-HF-Benchmark next to the GEOS checkout)
ARMA_REPO="${ARMA_REPO:-}"              # organizer clone (empty: <workdir>/arma_hf_benchmarks)

# ----------------------------------------------------------------------------------------------
# Which result
# ----------------------------------------------------------------------------------------------
RUN="${RUN:-Production}"  # run folder under runs/<CASE>/: Production (the run to submit), Smoke,
                          # or SensitivityStudy/<setup>
JSON="${JSON:-}"          # JSON to check (empty: the default output of RUN, e.g.
                          # results/<CASE>/<CASE>.json for the production run)

# ----------------------------------------------------------------------------------------------
# Stages (1 = do it); they run in this order
# ----------------------------------------------------------------------------------------------
CONVERT="${CONVERT:-1}"                        # GEOS output of RUN -> JSON (overwrites an existing JSON)
METADATA="${METADATA:-}"                       # team metadata (empty: <workdir>/results/metadata_team.json)
COMMENTS="${COMMENTS:-}"                       # text appended to metadata.comments, e.g. the convergence statement
OPEN_TOL="${OPEN_TOL:-0.0}"                    # aperture [m] above which an element counts as open
CHECK="${CHECK:-1}"                            # format, metadata and sampling checks (organizer reader + registry)
COPY_TO_SUBMISSION="${COPY_TO_SUBMISSION:-0}"  # copy the JSON to <arma repo>/submission/json/<CASE>.json
                                               # (the run to submit only; the organizer notebook reads it there)

PYTHON="${PYTHON:-python3}"
DRY_RUN="${DRY_RUN:-0}"      # 1: print the commands without running them

# ==============================================================================================
SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

run() {
  printf '$'; printf ' %q' "$@"; echo
  if [[ "$DRY_RUN" != 1 ]]; then "$@"; fi
}

common=(--case "$CASE")
[[ -n "$ARMA_HF_WORKDIR" ]] && common+=(--workdir "$ARMA_HF_WORKDIR")
repo=()
[[ -n "$ARMA_REPO" ]] && repo+=(--arma-repo "$ARMA_REPO")
json=()
[[ -n "$JSON" ]] && json+=(--json "$JSON")

if [[ "$CONVERT" == 1 ]]; then
  extra=(--run "$RUN" --overwrite --open-tol "$OPEN_TOL")
  [[ -n "$JSON" ]] && extra+=(--out "$JSON")
  [[ -n "$METADATA" ]] && extra+=(--metadata "$METADATA")
  [[ -n "$COMMENTS" ]] && extra+=(--comments "$COMMENTS")
  [[ "$COPY_TO_SUBMISSION" == 1 ]] && extra+=(--copy-to-submission)
  run "$PYTHON" "$SCRIPTS/convertHDF5ToJSON.py" "${common[@]}" "${repo[@]}" "${extra[@]}"
elif [[ "$COPY_TO_SUBMISSION" == 1 ]]; then
  echo "COPY_TO_SUBMISSION=1 needs CONVERT=1 (the converter does the copy)." >&2
  exit 1
fi

if [[ "$CHECK" == 1 ]]; then
  if [[ -z "$JSON" && "$RUN" != Production ]]; then
    # Non-production runs are written to results/<CASE>/runs/<run>.json or results/<CASE>/<tag>/<setup>.json.
    JSON=$(WD="$ARMA_HF_WORKDIR" SC="$SCRIPTS" "$PYTHON" -c "import os, sys; sys.path.insert(0, os.environ['SC'])
from utilities import workspace
print(workspace.default_json(workspace.workdir(os.environ['WD'] or None), '$CASE', '$RUN'))")
    json=(--json "$JSON")
  fi
  run "$PYTHON" "$SCRIPTS/checkSubmission.py" "${common[@]}" "${repo[@]}" "${json[@]}"
fi
