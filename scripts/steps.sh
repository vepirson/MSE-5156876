#!/usr/bin/env bash
# One subcommand per step of a full reproduction (Linux or WSL). Long steps start detached (setsid nohup), every step
# runs under `ulimit -v` (virtual memory cap in kB, MEM_KB overrides the default of each step).
#   bash scripts/steps.sh gate              build + gate parts smoke and a (pair sets = brute force for c <= 10^5)
#   bash scripts/steps.sh run1e7 [T]        the 10^7 campaign on T threads (default 8), detached
#   bash scripts/steps.sh check1e7          the 10^7 run against the quadratic campaign in certificate/quadratic_1e7
#   bash scripts/steps.sh run1e8 [T]        the 10^8 campaign on T threads (default 8), detached, only after check1e7
#                                           printed RESULT: PASS
#   bash scripts/steps.sh status            log tails and renderer views
# Run directories and logs go to $RUNS (default <repo>/runs). Stop a campaign cleanly: touch <run dir>/STOP (read
# between units). A restart with the same arguments resumes.
set -u
REPO="$(cd "$(dirname "$0")/.." && pwd)"
RUNS="${RUNS:-$REPO/runs}"
mkdir -p "$RUNS/logs"
cd "$REPO" || exit 2
case "${1:-}" in
  gate)
    setsid nohup bash -c "ulimit -v ${MEM_KB:-16000000}; bash scripts/build.sh && python3 scripts/gate.py smoke --data $RUNS/gate && python3 scripts/gate.py a --data $RUNS/gate" > "$RUNS/logs/gate.out" 2>&1 < /dev/null &
    echo "gate started, log $RUNS/logs/gate.out"
    ;;
  run1e7)
    T="${2:-8}"
    setsid nohup bash -c "ulimit -v ${MEM_KB:-40000000}; python3 scripts/campaign.py --N 10000000 --u1 7 --u2 8 --threads $T --run-dir $RUNS/run_1e7" > "$RUNS/logs/run_1e7.out" 2>&1 < /dev/null &
    echo "10^7 started on $T threads, run dir $RUNS/run_1e7, log $RUNS/logs/run_1e7.out"
    ;;
  check1e7)
    ulimit -v "${MEM_KB:-4000000}"
    python3 scripts/check_campaign.py --run-dir "$RUNS/run_1e7" --ref-v3-journal certificate/quadratic_1e7/journal.jsonl --ref-hits-dir certificate/quadratic_1e7/hits | tee "$RUNS/logs/check_1e7.out"
    ;;
  run1e8)
    grep -q "RESULT: PASS" "$RUNS/logs/check_1e7.out" 2>/dev/null || { echo "refused: no PASS in $RUNS/logs/check_1e7.out"; exit 2; }
    T="${2:-8}"
    setsid nohup bash -c "ulimit -v ${MEM_KB:-58000000}; python3 scripts/campaign.py --N 100000000 --u1 8 --u2 32 --max-width 12500000 --threads $T --run-dir $RUNS/run_1e8" > "$RUNS/logs/run_1e8.out" 2>&1 < /dev/null &
    echo "10^8 started on $T threads, run dir $RUNS/run_1e8, log $RUNS/logs/run_1e8.out"
    ;;
  status)
    for f in "$RUNS"/logs/*.out; do [ -f "$f" ] && { echo "== $f"; tail -n 3 "$f"; }; done
    for d in "$RUNS/run_1e7" "$RUNS/run_1e8"; do
      [ -f "$d/plan.json" ] && python3 scripts/render.py --run-dir "$d" | tail -n 15
    done
    uptime
    ;;
  *)
    echo "usage: bash scripts/steps.sh gate|run1e7 [T]|check1e7|run1e8 [T]|status"; exit 2
    ;;
esac
