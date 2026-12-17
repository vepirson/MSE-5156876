"""Human view of a campaign of scripts/campaign.py. Reads plan.json, journal.jsonl and the tail of
engine_progress.log in the run directory and prints: units done per side, measured wall per unit, projected time left
(measured wall per unit of work weight of the same side, times the weight left), hits, planted controls, new primitive
solutions, failures, the last engine progress line. It never writes into the run directory unless --out names a
file there, and the runner never renders.

  python3 scripts/render.py --run-dir runs/run_1e7 [--watch SECONDS] [--out FILE]

Standard library only. Verification discipline: this is a view of the journal, the journal is the record.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path


def render(run_dir: Path) -> str:
    plan_p, jour_p = run_dir / "plan.json", run_dir / "journal.jsonl"
    if not plan_p.exists():
        return f"no plan.json in {run_dir} (the campaign has not started, or the folder was moved)"
    plan = json.loads(plan_p.read_text(encoding="utf-8"))
    recs = []
    if jour_p.exists():
        for ln in jour_p.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                try:
                    recs.append(json.loads(ln))
                except json.JSONDecodeError:
                    pass
    ok = {r["id"]: r for r in recs if r.get("event") == "unit_ok"}
    fails = [r for r in recs if r.get("event") == "unit_fail"]
    starts = [r for r in recs if r.get("event") == "start"]
    out = [f"campaign N={plan['N']} K0={plan['K0']} T={plan['T']} run dir {run_dir}",
           f"engine source sha256 {plan['engine_source_sha256'][:16]}..., starts {len(starts)}, "
           f"threads of the last start {starts[-1]['threads'] if starts else '-'}"]
    left_total = 0.0
    for side in ("2", "1"):
        us = [u for u in plan["units"] if u["sides"] == side]
        done = [ok[u["id"]] for u in us if u["id"] in ok]
        walls = [r["wall_s"] for r in done]
        wdone = sum(u.get("weight", 1) for u in us if u["id"] in ok)
        wleft = sum(u.get("weight", 1) for u in us if u["id"] not in ok)
        rate = sum(walls) / wdone if walls and wdone > 0 else float("nan")
        left = rate * wleft if walls else float("nan")
        if walls:
            left_total += left
        out.append(f"side {side}: {len(done)} of {len(us)} units ok, {100 * wdone / max(wdone + wleft, 1e-300):.1f}% of "
                   f"its work weight, wall so far {sum(walls) / 3600:.2f} h, projected left {left / 3600:.2f} h "
                   f"(measured wall per unit of weight x weight left, weight model in plan.json)")
    hits = sum(r.get("hits", 0) for r in ok.values())
    ctrl = sum(r.get("controls_expected", 0) for r in ok.values())
    prim = sorted({tuple(s) for r in ok.values() for s in r.get("new_primitive", [])})
    out.append(f"hits (sorted solutions, per unit, summed) {hits}, planted controls checked {ctrl}, "
               f"new primitive solutions reported by side 1 {prim if prim else 'none'}")
    out.append(f"projected time left, both sides {left_total / 3600:.2f} h")
    if fails:
        out.append(f"FAILURES: {len(fails)}, last: {fails[-1].get('id')}: {fails[-1].get('reason')}")
    if any(r.get("event") == "complete" for r in recs):
        out.append("CAMPAIGN COMPLETE: every unit ok")
    pl = run_dir / "engine_progress.log"
    if pl.exists():
        tail = pl.read_text(encoding="utf-8").splitlines()[-1:]
        if tail:
            out.append("last engine line: " + tail[0])
    return "\n".join(out)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--watch", type=float, default=0)
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    run_dir = Path(args.run_dir)
    while True:
        txt = render(run_dir)
        if args.out:
            Path(args.out).write_text(txt + "\n", encoding="utf-8")
        else:
            print(txt, flush=True)
        if args.watch <= 0:
            return 0
        time.sleep(args.watch)


if __name__ == "__main__":
    sys.exit(main())
