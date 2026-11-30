#!/usr/bin/env bash
# Run one ARMA HF benchmark deck with GEOS into the workspace.
#
#   runCase.sh <CASE> <symmetric|full|path/to/deck.xml> [-n NP] [--run NAME] [--workdir DIR]
#              [--geos PATH] [--mpirun CMD] [--dry-run]
#
# Output: $ARMA_HF_WORKDIR/runs/<CASE>/<NAME>/ with <CASE>.xml (exact input, includes made
# absolute), geos.log, run_info.json (git version, ranks, hardware, wall time), and the GEOS
# outputs (fracture_fields.hdf5, vtkOutput*, restart files).
# NAME defaults to Production for a committed deck (symmetric or full) or, for a deck already inside
# the run tree, to its folder relative to runs/<CASE>/.
set -euo pipefail

usage() { sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

[[ $# -lt 2 ]] && usage 1
CASE=$1; DECK=$2; shift 2
NP=1; RUN=""; WORKDIR="${ARMA_HF_WORKDIR:-}"; GEOS_BIN="${GEOS_BIN:-}"; MPIRUN="${MPIRUN:-mpirun}"; DRY=0
while [[ $# -gt 0 ]]; do
  case $1 in
    -n) NP=$2; shift 2 ;;
    --run) RUN=$2; shift 2 ;;
    --workdir) WORKDIR=$2; shift 2 ;;
    --geos) GEOS_BIN=$2; shift 2 ;;
    --mpirun) MPIRUN=$2; shift 2 ;;
    --dry-run) DRY=1; shift ;;
    -h|--help) usage 0 ;;
    *) echo "Unknown option $1"; usage 1 ;;
  esac
done

SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BENCH=$(dirname "$SCRIPTS")
GEOS_ROOT=$(cd "$BENCH/../../.." && pwd)
WORKDIR=${WORKDIR:-$(dirname "$GEOS_ROOT")/GEOS_ARMA-HF-Benchmark}
mkdir -p "$WORKDIR"
WORKDIR=$(cd "$WORKDIR" && pwd)

if [[ ! -d "$BENCH/$CASE" ]]; then echo "Unknown case $CASE"; exit 1; fi

if [[ "$DECK" == "symmetric" || "$DECK" == "full" ]]; then
  SRC="$BENCH/$CASE/${CASE}_${DECK}.xml"
  RUN=${RUN:-Production}
else
  SRC=$(cd "$(dirname "$DECK")" && pwd)/$(basename "$DECK")
  if [[ -z "$RUN" ]]; then
    case "$SRC" in
      "$WORKDIR/runs/$CASE/"*) RUN=$(dirname "${SRC#"$WORKDIR/runs/$CASE/"}") ;;
      *) RUN=$(basename "$SRC" .xml) ;;
    esac
  fi
fi
[[ -f "$SRC" ]] || { echo "Deck not found: $SRC"; exit 1; }
RUNDIR="$WORKDIR/runs/$CASE/$RUN"
mkdir -p "$RUNDIR"

if [[ -z "$GEOS_BIN" ]]; then
  for candidate in "$GEOS_ROOT"/build-*release/bin/geosx "$GEOS_ROOT"/build*/bin/geosx; do
    if [[ -x "$candidate" ]]; then GEOS_BIN=$candidate; break; fi
  done
fi
[[ -x "$GEOS_BIN" ]] || { echo "GEOS executable not found; pass --geos or set GEOS_BIN."; exit 1; }

# Copy the deck (unless it already is the run input) with absolute <Included> paths.
python3 - "$SRC" "$RUNDIR/$CASE.xml" <<'EOF'
import re, sys
from pathlib import Path
src, dst = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
if src != dst:
    text = src.read_text()
    def absolute(match):
        name = match.group(2)
        path = Path(name) if Path(name).is_absolute() else (src.parent / name).resolve()
        return match.group(1) + str(path) + '"'
    text = re.sub(r'(<File\s+name=")([^"]+)"', absolute, text)
    dst.write_text(text)
EOF

# Partition in x and z only: the fracture plane at y = 0 is never cut.
read -r PX PZ < <(python3 -c "
import math; n=$NP; b=max(d for d in range(1, int(math.isqrt(n)) + 1) if n % d == 0); print(n // b, b)")

GIT_DESCRIBE=$(git -C "$GEOS_ROOT" describe --tags --always 2>/dev/null || echo "")
GIT_COMMIT=$(git -C "$GEOS_ROOT" rev-parse HEAD 2>/dev/null || echo "")
# Dirty: modified tracked files anywhere, or uncommitted/untracked files in the benchmark folder.
GIT_DIRTY=0
if [[ -n "$(git -C "$GEOS_ROOT" status --porcelain --untracked-files=no 2>/dev/null)" ||
      -n "$(git -C "$GEOS_ROOT" status --porcelain -- "$BENCH" 2>/dev/null)" ]]; then GIT_DIRTY=1; fi
if [[ "$(uname)" == "Darwin" ]]; then CPU=$(sysctl -n machdep.cpu.brand_string 2>/dev/null || uname -m)
else CPU=$(grep -m1 "model name" /proc/cpuinfo 2>/dev/null | cut -d: -f2 | sed 's/^ *//' || uname -m); fi

CMD=("$MPIRUN" -n "$NP" "$GEOS_BIN" -i "$CASE.xml" -x "$PX" -y 1 -z "$PZ" -o .)
echo "Case $CASE, run $RUN: ${CMD[*]}"
echo "  in $RUNDIR"
[[ $DRY -eq 1 ]] && exit 0

# Remove outputs of an earlier run of this deck (the XML and run_info.json are kept).
( cd "$RUNDIR" && rm -rf fracture_fields.hdf5 vtkOutput vtkOutput.pvd ./*_restart_* geos.log )

START=$(python3 -c "import time; print(time.time())")
set +e
( cd "$RUNDIR" && "${CMD[@]}" ) 2>&1 | tee "$RUNDIR/geos.log"
STATUS=${PIPESTATUS[0]}
set -e
END=$(python3 -c "import time; print(time.time())")

python3 - "$RUNDIR/run_info.json" <<EOF
import json, sys, platform
from pathlib import Path
path = Path(sys.argv[1])
run_info = json.loads(path.read_text()) if path.is_file() else {}
run_info.update({
    "case": "$CASE", "run": "$RUN", "source_deck": "$SRC", "np": $NP, "partitions": [$PX, 1, $PZ],
    "geos_binary": "$GEOS_BIN", "git_describe": "$GIT_DESCRIBE", "git_commit": "$GIT_COMMIT",
    "git_dirty": bool($GIT_DIRTY), "host": platform.node(), "cpu": """$CPU""".strip(),
    "os": platform.platform(), "start_time_unix": $START, "wall_time_s": $END - $START,
    "exit_code": $STATUS,
})
path.write_text(json.dumps(run_info, indent=2) + "\n")
EOF
WALL=$(python3 -c "print(round($END - $START, 1))")
if [[ "$STATUS" == 0 ]]; then echo "Run completed without error; wall time $WALL s"
else echo "Run failed (exit code $STATUS); wall time $WALL s; see $RUNDIR/geos.log"; fi
exit "$STATUS"
