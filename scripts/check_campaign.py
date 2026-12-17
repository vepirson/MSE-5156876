"""Acceptance check of a sub-quadratic campaign (scripts/campaign.py) against a reference. This is the check whose
output for the 10^7 run is certificate/subq_1e7/check_1e7.out (the reference was the quadratic campaign).

Reads a run directory (plan.json, journal.jsonl, hits/hits_<unit>.txt) and checks:
  1. every unit of plan.json has exactly one unit_ok record (the last record per id counts), and a `complete` event
     exists;
  2. per unit, the DONE line names the unit (clo, chi, K0, sides, tlo, thi) and pairs_side1 + pairs_side2 = emitted;
  3. the sum of `emitted` over all units equals the expected pair total: either --expect-pairs, or the sum of
     `same_kernel` over the window_ok records of a quadratic campaign journal given by --ref-v3-journal;
  4. the set of HIT lines of the run equals the set of HIT lines of a reference hits dir (--ref-hits-dir, every
     *.txt in it), with counts of missing and extra lines.
Read-only. Exit 0 = PASS (all four), 1 = FAIL, 2 = bad input. Ends with a RESULT line.

  python3 scripts/check_campaign.py --run-dir runs/run_1e7 \\
      --ref-v3-journal certificate/quadratic_1e7/journal.jsonl --ref-hits-dir certificate/quadratic_1e7/hits

Verification discipline: exact integer arithmetic is ground truth.
"""
import argparse
import json
import re
import sys
from pathlib import Path


def parse_done(line):
    return dict(re.findall(r"(\w+)=(\S+)", line))


def read_hits(d: Path):
    s = set()
    n = 0
    for f in sorted(d.glob("*.txt")):
        with open(f, encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("HIT "):
                    n += 1
                    s.add(" ".join(ln.split()))
    return s, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--expect-pairs", type=int)
    ap.add_argument("--ref-v3-journal")
    ap.add_argument("--ref-hits-dir", required=True)
    a = ap.parse_args()
    run = Path(a.run_dir)
    fails = []
    try:
        plan = json.loads((run / "plan.json").read_text(encoding="utf-8"))
        recs = [json.loads(l) for l in (run / "journal.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    except Exception as ex:
        print(f"bad input: {ex}")
        return 2
    units = {u["id"]: u for u in plan["units"]}
    ok = {}
    for r in recs:
        if r.get("event") == "unit_ok":
            ok[r["id"]] = r
    complete = any(r.get("event") == "complete" for r in recs)
    missing = sorted(set(units) - set(ok))
    extra = sorted(set(ok) - set(units))
    print(f"plan units {len(units)}, unit_ok {len(ok)}, missing {len(missing)}, extra {len(extra)}, complete {complete}")
    if missing or extra or not complete:
        fails.append(f"coverage: missing {missing[:5]}, extra {extra[:5]}, complete {complete}")
    total = 0
    for uid, u in units.items():
        r = ok.get(uid)
        if r is None:
            continue
        d = parse_done(r["done_line"])
        # same rule as the runner: side-2 units name tlo = max(2, tlo) and thi = thi or T, side-1 units name only
        # clo, chi, K0 and sides
        keys = ["clo", "chi", "sides"]
        wantv = {"clo": str(u["clo"]), "chi": str(u["chi"]), "sides": str(u["sides"])}
        if str(u["sides"]) == "2":
            keys += ["tlo", "thi"]
            wantv["tlo"] = str(max(2, u["tlo"]))
            wantv["thi"] = str(u["thi"] if u["thi"] else plan["T"])
        for k in keys:
            if wantv[k] != d.get(k):
                fails.append(f"unit {uid}: DONE {k}={d.get(k)} vs plan {wantv[k]}")
        if str(plan["K0"]) != d.get("K0"):
            fails.append(f"unit {uid}: DONE K0={d.get('K0')} vs plan {plan['K0']}")
        e = int(d["emitted"])
        if int(d["pairs_side1"]) + int(d["pairs_side2"]) != e:
            fails.append(f"unit {uid}: pairs_side1 + pairs_side2 != emitted")
        total += e
    if a.ref_v3_journal:
        exp = 0
        nwin = 0
        for l in Path(a.ref_v3_journal).read_text(encoding="utf-8").splitlines():
            if not l.strip():
                continue
            r = json.loads(l)
            if r.get("event") == "window_ok":
                m = re.search(r"same_kernel (\d+)", r["done_line"])
                exp += int(m.group(1))
                nwin += 1
        print(f"reference pair total from {nwin} v3 windows: {exp}")
    elif a.expect_pairs is not None:
        exp = a.expect_pairs
    else:
        print("bad input: give --expect-pairs or --ref-v3-journal")
        return 2
    print(f"sum of emitted over units: {total}, expected {exp}, equal {total == exp}")
    if total != exp:
        fails.append(f"pair total {total} != {exp}")
    hs, hn = read_hits(run / "hits")
    rs, rn = read_hits(Path(a.ref_hits_dir))
    print(f"run HIT lines {hn} ({len(hs)} distinct), reference HIT lines {rn} ({len(rs)} distinct), "
          f"missing {len(rs - hs)}, extra {len(hs - rs)}")
    if hs != rs:
        fails.append(f"HIT sets differ: missing {sorted(rs - hs)[:3]}, extra {sorted(hs - rs)[:3]}")
    print()
    if fails:
        for f in fails[:20]:
            print("FAIL:", f)
        print(f"RESULT: FAIL, {len(fails)} problem(s), see the lines above. The run does NOT reproduce the reference.")
        return 1
    print(f"RESULT: PASS. All {len(units)} units ok and complete, the pair total {total} equals the reference, and "
          f"the {len(hs)} HIT lines equal the reference set exactly.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
