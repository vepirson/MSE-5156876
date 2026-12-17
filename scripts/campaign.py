"""Resumable campaign of the sub-quadratic engine src/subq_engine.cpp for a^2+b^2+c^2 = d^2+e^2,
a^4+b^4+c^4 = d^4+e^4, d != e: every solution in positive integers whose largest term c lies in [1, N].

Units (one engine process per unit, all threads inside it, units in this order):
  side-2 units  t in [t_{i-1}+1, t_i] of [2, T], T = isqrt(N^2 / K0), boundaries t_i = floor(T sqrt(i / U2)) (equal
                work when the cost of one t grows like t), each over the whole range [1, N] (sides = 2);
  side-1 units  dyadic c windows (N/2, N], (N/4, N/2], ..., [1, N / 2^(U1-1)], optionally split into pieces of
                width at most --max-width (memory), sides = 1. Work weights (for the ETA) are in plan.json:
                side 1 chi^1.5 - clo^1.5, side 2 thi^2 - (tlo-1)^2.
The pair set of [1, N] is the union: side 2 emits exactly the pairs with k' >= K0 for every c <= N, side 1 the others
of its window, so the split is exact (gated by scripts/gate.py part a, split run). A unit counts only when ALL of this
holds:
  - the engine exits 0 and prints a DONE line naming exactly this unit (clo, chi, K0, sides, tlo, thi),
  - every HIT line is a true solution (both power sums re-checked in exact Python integers) with c inside the unit,
  - side-1 units only: every planted control is present in the union of this window's HITs and the side-2 HITs
    with c in the window (every side-2 unit is ok before the first side-1 unit runs): each multiple k S with c in
    the window, S in the known primitive list (the four below, every primitive solution of a side-2 HIT, every new
    one from earlier side-1 windows), and a new primitive whose c lies below the window is a FAIL.
Then the unit's hits file is written (tmp then rename) and ONE line is appended to journal.jsonl. Any failure stops
the campaign (no retry). A restart skips the units journalled ok and redoes an interrupted unit WHOLE.
Note: a primitive solution first seen in a side-2 unit joins the known list and is NOT listed as new_primitive in
the journal. The list of primitive solutions of a run is read from its hits (scripts/check_certificate.py).

The runner writes machine state only: plan.json, journal.jsonl, hits/hits_<unit>.txt, engine_progress.log (the
engine's progress lines, the heartbeat), logs/. Every human view comes from scripts/render.py. Stop cleanly between
units by creating a file named STOP in the run directory (the current unit finishes first).

  python3 scripts/campaign.py --N 10000000 --u1 7 --u2 8 --threads 32 --run-dir runs/run_1e7
      [--K0 X]              0 (default) = round(N^1.1)
      [--max-width W]       split side-1 windows wider than W (memory: about 60 bytes per c per thread, measured)
      [--max-units K]       stop after K units of this start (tests and staged runs)
      [--test-drop-hit]     TEST ONLY (run dir name must contain 'test'): drop one control HIT, the guard must fire

Standard library only. Verification discipline: exact integer arithmetic is ground truth, the C++ engine is a
filter (every HIT re-verified here), an empty window is a statement about that window only.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import socket
import subprocess
import sys
import time
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from logging_utils import get_logger  # noqa: E402

ENGINE_SRC = HERE.parent / "src" / "subq_engine.cpp"
KNOWN = [
    (120, 143, 266, 218, 241),
    (143, 408, 1015, 437, 1013),
    (16660, 21456, 78793, 27593, 78644),
    (865007, 2441880, 5940794, 2620682, 5927569),
]


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def norm(t):
    return tuple(sorted(t[:3])) + tuple(sorted(t[3:]))


def is_solution(s) -> bool:
    a, b, c, d, e = s
    return (min(s) > 0 and d != e and a * a + b * b + c * c == d * d + e * e
            and a**4 + b**4 + c**4 == d**4 + e**4)


def primitive(s):
    g = 0
    for t in s:
        g = gcd(g, t)
    return tuple(t // g for t in s)


def make_units(N: int, K0: int, u1: int, u2: int, max_width: int = 0):
    T = isqrt(N * N // K0)
    units = []
    if T >= 2:
        tb = sorted({max(1, isqrt(T * T * i // u2)) for i in range(u2 + 1)} | {1, T})
        for a, b in zip(tb, tb[1:]):
            units.append({"id": f"s2_t{a + 1}_{b}", "sides": "2", "clo": 1, "chi": N, "tlo": a + 1, "thi": b})
    # side 1: dyadic c windows. A side-1 window costs the row loops of its top chi times about
    # (sqrt 2 - sqrt(clo/chi)) / sqrt 2 whatever its width, so narrow windows are as dear as the whole range, and
    # dyadic windows cost at most about 1/(1 - 2^-1.5) = 1.55 times one full run of the row loops.
    cb = sorted({N >> i for i in range(u1)} | {0})
    if max_width > 0:  # memory cap: split a dyadic window into equal pieces of width <= max_width
        fine = set(cb)
        for a, b in zip(cb, cb[1:]):
            k = -(-(b - a) // max_width)
            fine |= {a + (b - a) * i // k for i in range(k + 1)}
        cb = sorted(fine)
    for a, b in zip(cb, cb[1:]):
        units.append({"id": f"s1_c{a + 1}_{b}", "sides": "1", "clo": a + 1, "chi": b, "tlo": 0, "thi": 0,
                      "weight": b ** 1.5 - a ** 1.5})
    for u in units:
        if u["sides"] == "2":
            u["weight"] = u["thi"] ** 2 - (u["tlo"] - 1) ** 2
    return T, units


def append_journal(run_dir: Path, rec: dict) -> None:
    run_dir.mkdir(parents=True, exist_ok=True)
    rec["utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(run_dir / "journal.jsonl", "a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec) + "\n")
        fh.flush()
        os.fsync(fh.fileno())


def read_journal(run_dir: Path):
    p = run_dir / "journal.jsonl"
    if not p.exists():
        return []
    lines = [ln for ln in p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    out = []
    for i, ln in enumerate(lines):
        try:
            out.append(json.loads(ln))
        except json.JSONDecodeError:
            if i != len(lines) - 1:
                raise
    return out


def read_hits_file(p: Path):
    return {tuple(int(x) for x in ln.split()[1:]) for ln in p.read_text(encoding="utf-8").splitlines()
            if ln.startswith("HIT ")}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--K0", type=int, default=0)
    ap.add_argument("--u1", type=int, required=True, help="number of dyadic side-1 c windows")
    ap.add_argument("--u2", type=int, required=True, help="number of side-2 t chunks")
    ap.add_argument("--max-width", type=int, default=0, help="split side-1 windows wider than this")
    ap.add_argument("--threads", type=int, required=True)
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--max-units", type=int, default=0)
    ap.add_argument("--test-drop-hit", action="store_true")
    args = ap.parse_args()

    run_dir = Path(args.run_dir).resolve()
    (run_dir / "logs").mkdir(parents=True, exist_ok=True)
    log = get_logger("campaign", run_dir / "logs")
    K0 = args.K0 if args.K0 > 0 else round(args.N ** 1.1)
    if args.N < 1 or args.N >= 2**31 or args.u1 < 1 or args.u2 < 1 or args.threads < 1 or K0 < 1:
        log.info("RESULT: bad arguments (need 1 <= N < 2^31, u1, u2, threads >= 1). Nothing ran.")
        return 1
    if args.test_drop_hit and "test" not in run_dir.name:
        log.info("RESULT: --test-drop-hit is refused outside a run directory whose name contains 'test'. Nothing ran.")
        return 1
    (run_dir / "hits").mkdir(parents=True, exist_ok=True)
    (run_dir / "bin").mkdir(parents=True, exist_ok=True)

    src_sha = sha256_file(ENGINE_SRC)
    T, units = make_units(args.N, K0, args.u1, args.u2, args.max_width)
    plan = {"N": args.N, "K0": K0, "T": T, "u1": args.u1, "u2": args.u2, "max_width": args.max_width, "units": units,
            "engine_source": ENGINE_SRC.name, "engine_source_sha256": src_sha}
    plan_path = run_dir / "plan.json"
    if plan_path.exists():
        old = json.loads(plan_path.read_text(encoding="utf-8"))
        if old != plan:
            log.info("RESULT: plan.json in %s does not match this call (N, K0, units or engine source changed). "
                     "Nothing ran. Use a new run directory.", run_dir)
            return 1
    else:
        plan_path.write_text(json.dumps(plan), encoding="utf-8")

    exe = run_dir / "bin" / "subq_engine"
    arch = os.environ.get("ARCH", "native")
    cp = subprocess.run(["g++", "-O3", f"-march={arch}", "-pthread", "-o", str(exe), str(ENGINE_SRC)],
                        capture_output=True, text=True, stdin=subprocess.DEVNULL)
    if cp.returncode != 0:
        log.info("COMPILE FAILED:\n%s", cp.stderr)
        log.info("RESULT: compile failed, nothing ran.")
        return 1
    exe_sha = sha256_file(exe)

    journal = read_journal(run_dir)
    ok = {r["id"]: r for r in journal if r.get("event") == "unit_ok"}
    append_journal(run_dir, {"event": "start", "host": socket.gethostname(), "threads": args.threads,
                             "engine_source_sha256": src_sha, "engine_binary_sha256": exe_sha,
                             "units": len(units), "already_ok": len(ok)})
    log.info("campaign N=%d K0=%d T=%d, %d units (%d side 2, %d side 1), %d already ok, threads %d, run dir %s, "
             "engine source sha256 %s", args.N, K0, T, len(units), sum(u["sides"] == "2" for u in units),
             sum(u["sides"] == "1" for u in units), len(ok), args.threads, run_dir, src_sha)

    done_now = 0
    status = "complete"
    for u in units:
        uid = u["id"]
        if uid in ok:
            continue
        if (run_dir / "STOP").exists():
            append_journal(run_dir, {"event": "stop", "before_unit": uid})
            status = "stopped by the STOP file"
            break
        if args.max_units and done_now >= args.max_units:
            status = f"paused after {done_now} units (--max-units)"
            break
        if u["sides"] == "1" and not all(v["id"] in ok for v in units if v["sides"] == "2"):
            log.info("RESULT: side-1 unit %s reached before every side-2 unit is ok. Nothing more ran.", uid)
            return 1
        t0 = time.time()
        raw, done_line, other = [], "", []
        cmd = [str(exe), str(u["clo"]), str(u["chi"]), str(K0), str(args.threads), "count", str(run_dir / "unused"),
               "0", u["sides"], str(u["tlo"]), str(u["thi"]), "none"]
        (run_dir / "hits").mkdir(parents=True, exist_ok=True)
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, stdin=subprocess.DEVNULL, text=True,
                              bufsize=1) as proc, open(run_dir / "engine_progress.log", "a", encoding="utf-8") as pf:
            for line in proc.stdout:
                line = line.rstrip("\n")
                if line.startswith("HIT "):
                    raw.append(line)
                elif line.startswith("DONE"):
                    done_line = line
                else:
                    if line.startswith("STATS"):
                        other.append(line)
                    pf.write(f"{uid} {time.strftime('%H:%M:%S', time.gmtime())} {line}\n")
                    pf.flush()
            err = proc.stderr.read()
            rc = proc.wait()
        wall = time.time() - t0

        def fail(reason: str) -> int:
            append_journal(run_dir, {"event": "unit_fail", "id": uid, "reason": reason, "wall_s": round(wall, 1),
                                     "raw_hits": len(raw), "stderr": err[-500:]})
            log.info("RESULT: campaign STOPPED at unit %s: %s. Units ok so far: %d of %d. Nothing was retried.", uid,
                     reason, len(ok), len(units))
            return 1

        if rc != 0 or not done_line:
            return fail(f"engine exit {rc}, DONE line {'present' if done_line else 'absent'}, stderr {err.strip()[-300:]}")
        want = (f" clo={u['clo']} chi={u['chi']} K0={K0} T={T} sides={u['sides']} "
                f"tlo={max(2, u['tlo'])} thi={u['thi'] if u['thi'] else T} ")
        if u["sides"] == "1":
            want = f" clo={u['clo']} chi={u['chi']} K0={K0} "
        if want not in done_line + " " or f" sides={u['sides']} " not in done_line:
            return fail(f"the DONE line names another unit: {done_line} (wanted {want.strip()})")
        hits = set()
        for ln in raw:
            parts = ln.split()
            if len(parts) != 6:
                return fail(f"malformed HIT line: {ln}")
            s = norm(tuple(int(t) for t in parts[1:]))
            if not is_solution(s) or not (u["clo"] <= s[2] <= u["chi"]):
                return fail(f"HIT line is not a solution inside the unit: {ln}")
            hits.add(s)
        rec = {"event": "unit_ok", "id": uid, "sides": u["sides"], "clo": u["clo"], "chi": u["chi"], "tlo": u["tlo"],
               "thi": u["thi"], "wall_s": round(wall, 1), "hits": len(hits), "raw_hit_lines": len(raw),
               "engine_source_sha256": src_sha, "engine_binary_sha256": exe_sha, "threads": args.threads,
               "done_line": done_line, "stats_line": other[0] if other else ""}
        if u["sides"] == "1":
            lo, hi = u["clo"], u["chi"]
            side2 = set()
            known = {norm(k) for k in KNOWN}
            for v in units:
                if v["sides"] == "2":
                    h2 = read_hits_file(run_dir / "hits" / f"hits_{v['id']}.txt")
                    side2 |= {s for s in h2 if lo <= s[2] <= hi}
                    known |= {primitive(s) for s in h2}
            for r in ok.values():
                for s in r.get("new_primitive", []):
                    known.add(tuple(s))
            union = hits | side2
            new_prim = sorted({primitive(s) for s in union} - known)
            below = [s for s in new_prim if s[2] < lo]
            if below:
                return fail(f"a hit is a multiple of the primitive solution {below[0]}, which lies below this window "
                            f"and was reported by no earlier unit: an earlier unit missed it")
            known |= set(new_prim)
            expected = {tuple(k * t for t in s) for s in known for k in range((lo + s[2] - 1) // s[2], hi // s[2] + 1)
                        if k >= 1}
            checked = set(union)
            if args.test_drop_hit and expected & checked:
                checked.discard(sorted(expected & checked)[0])
            missing = sorted(expected - checked)
            if missing:
                return fail(f"planted control missing: {missing[0]} (and {len(missing) - 1} more)")
            rec.update({"controls_expected": len(expected), "side2_hits_in_window": len(side2),
                        "new_primitive": [list(s) for s in new_prim]})
        tmp = run_dir / "hits" / f"hits_{uid}.txt.tmp"
        with open(tmp, "w", encoding="utf-8") as hf:
            hf.write(f"# engine subqbuild argv {' '.join(cmd[1:])}\n")
            hf.write(f"# source {ENGINE_SRC.name} sha256 {src_sha}\n")
            for s in sorted(hits, key=lambda t: (t[2], t)):
                hf.write("HIT " + " ".join(str(t) for t in s) + "\n")
            hf.write("# " + done_line + "\n")
            hf.flush()
            os.fsync(hf.fileno())
        os.replace(tmp, run_dir / "hits" / f"hits_{uid}.txt")
        append_journal(run_dir, rec)
        ok[uid] = rec
        done_now += 1
        log.info("unit %s ok in %.1f s: %d hits%s", uid, wall, len(hits),
                 f", {rec['controls_expected']} planted controls present, new primitive {rec['new_primitive'] or 'none'}"
                 if u["sides"] == "1" else "")

    if len(ok) == len(units):
        append_journal(run_dir, {"event": "complete", "units": len(units)})
    prim_new = sorted({tuple(s) for r in ok.values() for s in r.get("new_primitive", [])})
    log.info("RESULT: campaign N=%d K0=%d: %d of %d units ok (%s). Primitive solutions reported new by side-1 units: "
             "%d%s. Each ok side-1 unit passed the exact check of every hit and its planted controls on the union "
             "with side 2. [1, N] is searched completely only when all units are ok. The full list of primitive "
             "solutions: python3 scripts/check_certificate.py --run %s.",
             args.N, K0, len(ok), len(units), "COMPLETE, [1, N] is covered" if len(ok) == len(units) else status,
             len(prim_new), (": " + "; ".join(str(s) for s in prim_new)) if prim_new else "", run_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
