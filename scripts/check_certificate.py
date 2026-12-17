"""Check the campaign records in certificate/ (or any run directory of scripts/campaign.py) in exact integers.

  python3 scripts/check_certificate.py --run certificate/subq_1e7 --ref certificate/quadratic_1e7 \\
      --solutions results/solutions_1e7.txt

--run DIR (a sub-quadratic campaign: plan.json, journal.jsonl, hits/, a hits file may be gzipped as .txt.gz):
  R1 the plan is the one scripts/campaign.py makes for its N, K0, u1, u2, max_width: side-1 windows tile [1, N]
     without gap or overlap, side-2 t ranges tile [2, T] with T = isqrt(N^2 / K0);
  R2 every unit has a unit_ok record, the journal has a `complete` event, every record names the engine source of
     the plan (sha256);
  R3 every DONE line names its unit (clo, chi, K0, sides, tlo, thi) and pairs_side1 + pairs_side2 = emitted;
  R4 every unit's hits file names the same source sha256, ends with the journal's DONE line and holds as many HIT
     lines as the journal says;
  R5 every HIT line is a solution (both power sums in exact integers, positive terms, d != e) with c in its unit.
--ref DIR (optional, a quadratic campaign: plan.json with window boundaries, journal.jsonl, hits/hits_wNNNNN.txt):
  Q1 the boundaries rise from 0 to N, every window has one window_ok record whose DONE line names it, `complete`;
  Q2 every HIT line is a solution with c in its window;
  X  the pair total (sum of same_kernel) equals the run's sum of emitted, and the two HIT sets are equal.
Then, on all solutions found: the set of primitive solutions P, and the check that the solutions found are EXACTLY
the multiples k S (S in P, k c(S) <= N), so nothing is missing between the multiples of a primitive solution.
--solutions FILE (optional): P must equal the primitive solutions with c <= N listed in FILE.
--sums FILE (optional): sha256 of every file listed in FILE (format of sha256sum, paths relative to FILE's folder's
  parent).
Read-only, standard library only. Exit 0 and a final "RESULT: PASS" when everything holds.
Verification discipline: exact integer arithmetic is ground truth, the engines are filters.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import sys
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from campaign import make_units  # noqa: E402

FAILS: list[str] = []


def need(cond: bool, msg: str) -> bool:
    if not cond:
        FAILS.append(msg)
        print("FAIL:", msg)
    return cond


def is_solution(s) -> bool:
    a, b, c, d, e = s
    return (min(s) > 0 and d != e and a * a + b * b + c * c == d * d + e * e
            and a**4 + b**4 + c**4 == d**4 + e**4)


def norm(t):
    return tuple(sorted(t[:3])) + tuple(sorted(t[3:]))


def primitive(s):
    g = 0
    for t in s:
        g = gcd(g, t)
    return tuple(t // g for t in s)


def kv(line: str) -> dict:
    return dict(re.findall(r"(\w+)=(\S+)", line))


def read_journal(p: Path):
    return [json.loads(ln) for ln in p.read_text(encoding="utf-8").splitlines() if ln.strip()]


def hits_of(p: Path):
    """Lines and HIT tuples of a hits file, read from <name>.txt or, when absent, from <name>.txt.gz."""
    gz = p.with_name(p.name + ".gz")
    if not p.exists() and gz.exists():
        lines = gzip.decompress(gz.read_bytes()).decode("utf-8").splitlines()
        return lines, [tuple(int(x) for x in ln.split()[1:]) for ln in lines if ln.startswith("HIT ")]
    lines = p.read_text(encoding="utf-8").splitlines()
    return lines, [tuple(int(x) for x in ln.split()[1:]) for ln in lines if ln.startswith("HIT ")]


def check_run(run: Path):
    plan = json.loads((run / "plan.json").read_text(encoding="utf-8"))
    N, K0 = plan["N"], plan["K0"]
    T, units = make_units(N, K0, plan["u1"], plan["u2"], plan.get("max_width", 0))
    need(T == plan["T"] and units == plan["units"], "R1 plan.json is not the plan of campaign.py for its parameters")
    s1 = sorted((u["clo"], u["chi"]) for u in units if u["sides"] == "1")
    s2 = sorted((u["tlo"], u["thi"]) for u in units if u["sides"] == "2")
    need(s1[0][0] == 1 and s1[-1][1] == N and all(a[1] + 1 == b[0] for a, b in zip(s1, s1[1:])),
         "R1 side-1 windows do not tile [1, N]")
    need(T == isqrt(N * N // K0) and (T < 2 or (s2[0][0] == 2 and s2[-1][1] == T
                                                  and all(a[1] + 1 == b[0] for a, b in zip(s2, s2[1:])))),
         "R1 side-2 t ranges do not tile [2, T]")
    print(f"R1 plan: N={N} K0={K0} T={T}, {len(s1)} side-1 windows tile [1, {N}], {len(s2)} side-2 t ranges tile "
          f"[2, {T}]")
    recs = read_journal(run / "journal.jsonl")
    ok = {r["id"]: r for r in recs if r.get("event") == "unit_ok"}
    sha = plan["engine_source_sha256"]
    need(set(ok) == {u["id"] for u in units}, "R2 units without a unit_ok record, or records of unknown units")
    need(any(r.get("event") == "complete" for r in recs), "R2 no complete event")
    need(all(r.get("engine_source_sha256", sha) == sha for r in recs), "R2 a record names another engine source")
    print(f"R2 journal: {len(ok)} of {len(units)} units ok, complete, one engine source sha256 {sha[:16]}..., "
          f"{sum(r.get('event') == 'start' for r in recs)} start(s), "
          f"{sum(r.get('event') == 'unit_fail' for r in recs)} unit_fail record(s)")
    total = 0
    sols = set()
    for u in units:
        r = ok.get(u["id"])
        if r is None:
            continue
        d = kv(r["done_line"])
        want = {"clo": u["clo"], "chi": u["chi"], "K0": K0, "sides": u["sides"]}
        if u["sides"] == "2":
            want.update({"tlo": max(2, u["tlo"]), "thi": u["thi"] or T})
        need(all(d.get(k) == str(v) for k, v in want.items()), f"R3 DONE line of {u['id']} names another unit")
        e = int(d["emitted"])
        need(int(d["pairs_side1"]) + int(d["pairs_side2"]) == e, f"R3 {u['id']}: pairs_side1 + pairs_side2 != emitted")
        total += e
        lines, hs = hits_of(run / "hits" / f"hits_{u['id']}.txt")
        need(any(ln.startswith("# source ") and ln.endswith(sha) for ln in lines[:3]), f"R4 {u['id']}: source sha256")
        need(lines[-1] == "# " + r["done_line"], f"R4 {u['id']}: the hits file does not end with the DONE line")
        need(len(hs) == r["hits"], f"R4 {u['id']}: {len(hs)} HIT lines, journal says {r['hits']}")
        for s in hs:
            if not need(len(s) == 5 and is_solution(s) and u["clo"] <= norm(s)[2] <= u["chi"],
                        f"R5 {u['id']}: not a solution in the unit: {s}"):
                break
            sols.add(norm(s))
    print(f"R3 DONE lines name their units, sum of emitted pairs over all units = {total}")
    print(f"R4, R5 hits files consistent with the journal, {len(sols)} distinct solutions, all exact")
    return N, total, sols


def check_ref(ref: Path, N: int):
    plan = json.loads((ref / "plan.json").read_text(encoding="utf-8"))
    b = plan["boundaries"]
    need(plan["N"] == N and b[0] == 0 and b[-1] == N and all(x < y for x, y in zip(b, b[1:])),
         "Q1 reference boundaries do not rise from 0 to N")
    recs = read_journal(ref / "journal.jsonl")
    win = {}
    for r in recs:
        if r.get("event") == "window_ok":
            need(r["idx"] not in win, f"Q1 window {r['idx']} recorded twice")
            win[r["idx"]] = r
    need(set(win) == set(range(1, len(b))), "Q1 windows without a window_ok record")
    need(any(r.get("event") == "complete" for r in recs), "Q1 reference: no complete event")
    total = 0
    sols = set()
    for i in range(1, len(b)):
        r = win.get(i)
        if r is None:
            continue
        lo, hi = b[i - 1], b[i]
        need(r["lo"] == lo and r["hi"] == hi and f"N={hi} Nmin={lo} " in r["done_line"],
             f"Q1 window {i}: record or DONE line names another window")
        total += int(re.search(r"same_kernel (\d+)", r["done_line"]).group(1))
        lines, hs = hits_of(ref / "hits" / f"hits_w{i:05d}.txt")
        need(lines[-1] == "# " + r["done_line"], f"Q1 window {i}: hits file does not end with the DONE line")
        need(len(hs) == r["hits"], f"Q1 window {i}: {len(hs)} HIT lines, journal says {r['hits']}")
        for s in hs:
            if not need(len(s) == 5 and is_solution(s) and lo < norm(s)[2] <= hi, f"Q2 window {i}: bad HIT {s}"):
                break
            sols.add(norm(s))
    print(f"Q1 reference: {len(b) - 1} windows tile (0, {N}], each recorded once, complete, "
          f"sum of same_kernel pairs = {total}")
    print(f"Q2 reference: {len(sols)} distinct solutions, all exact")
    return total, sols


def read_solutions(p: Path):
    out = set()
    for ln in p.read_text(encoding="utf-8").splitlines():
        f = ln.split("#")[0].replace(",", " ").replace(";", " ").replace("(", " ").replace(")", " ").split()
        if len(f) >= 5 and all(x.isdigit() for x in f[:5]):
            out.add(norm(tuple(int(x) for x in f[:5])))
    return out


def check_sums(sums: Path):
    base = sums.parent.parent
    n = 0
    for ln in sums.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        h, name = ln.split(None, 1)
        name = name.lstrip("*").strip()
        p = base / name
        need(p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest() == h, f"sha256 of {name}")
        n += 1
    print(f"sha256: {n} files checked against {sums}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--ref")
    ap.add_argument("--solutions")
    ap.add_argument("--sums")
    a = ap.parse_args()
    if a.sums:
        check_sums(Path(a.sums))
    N, total, sols = check_run(Path(a.run))
    if a.ref:
        rtotal, rsols = check_ref(Path(a.ref), N)
        need(rtotal == total, f"X pair totals differ: run {total}, reference {rtotal}")
        need(rsols == sols, f"X solution sets differ: {len(sols - rsols)} only in the run, {len(rsols - sols)} only "
                            f"in the reference")
        print(f"X the two engines agree: {total} same-kernel pairs, {len(sols)} solutions")
    prim = sorted({primitive(s) for s in sols}, key=lambda s: (s[2], s))
    multiples = {tuple(k * x for x in p) for p in prim for k in range(1, N // p[2] + 1)}
    need(multiples == sols, f"the solutions are not exactly the multiples of the primitive ones "
                            f"({len(multiples - sols)} multiples missing, {len(sols - multiples)} others)")
    print(f"primitive solutions with largest term c <= {N}: {len(prim)}, and the {len(sols)} solutions found are "
          f"exactly their multiples k S with k c(S) <= {N}:")
    for p in prim:
        found = sum(1 for s in sols if primitive(s) == p)
        print(f"  {p[:3]} ; {p[3:]}   multiples found (counted): {found}, expected floor(N / c) = {N // p[2]}")
    if a.solutions:
        listed = {s for s in read_solutions(Path(a.solutions)) if s[2] <= N}
        need(listed == set(prim), f"primitive solutions differ from {a.solutions}")
        print(f"the primitive solutions equal the {len(listed)} listed in {a.solutions} with c <= {N}")
    print()
    if FAILS:
        print(f"RESULT: FAIL, {len(FAILS)} problem(s), see the FAIL lines above.")
        return 1
    print(f"RESULT: PASS. Every c <= {N} is covered, every HIT is exact, the solutions are exactly the multiples of "
          f"{len(prim)} primitive solutions" + (", and both engines agree on the total pair count and on every "
                                                "solution." if a.ref else "."))
    return 0


if __name__ == "__main__":
    sys.exit(main())
