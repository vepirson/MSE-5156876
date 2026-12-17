"""Gate of the sub-quadratic engine bin/subq_engine against the brute force bin/brute_pairs and the quadratic engine
bin/quadratic_engine (build all three first with scripts/build.sh).

Parts (one per call):
  smoke  c <= 3000: the pair set of every c equals the brute force (count and order-free hash per c), at
         K0 = 50, 3000, 100000, each at 1 and 4 threads, plus the window [1001, 3000]
  a      the same for every c <= 10^5 at K0 = N^0.9, N, N^1.2, each at 1 and 4 threads, plus the campaign split (side 2
         alone over [1, N] and side 1 alone on two c windows, summed per c) at K0 = N^1.1
  b      the HIT lines of the part-a runs (c <= 10^5) equal those of the quadratic engine (needs the outputs of part a
         in the same --data directory: run part a first)
  c      windows of 1000 c: [1023800, 1024799], [10006000, 10006999], [5940000, 5940999] (option --window i runs
         one): HIT lines equal the quadratic engine's, pairs equal the brute force on the 10^6 window and on the first
         --bf-count c of the others (the brute force costs about 1 s per c near 10^7)
  d      red arms, each must FAIL: red_tight (side-1 flush), red_e (side-2 e range off by one), red_drop (a dropped
         side-1 unit), red_pack21 (21-bit packing near 10^7), red_f1 (unguarded 128-bit P4 products in an overflow
         region, chi = 10^6, K0 = 10^4, t in [6280, 6300]: a CHECK must fire), and the green arm of that region
         (finishes, every P4 / P5 / h value is rechecked in exact Python integers)
  f1     the overflow region of part d alone (about 4 minutes)
  c7     HIT lines on [10006000, 10006199] (the part-d run) equal the quadratic engine's, controls present
  e      planted controls: in every gated run, every multiple k S of a known primitive solution S inside the window
         is a HIT, and every HIT is a true solution (exact Python integers)
Engine outputs and logs go to --data (default runs/gate). Exit code 0 when the part ran (the verdict is the RESULT
line, PASS or FAIL), 1 when a binary is missing (run scripts/build.sh first).

  python3 scripts/gate.py smoke|a|b|c|c7|d|f1|e [--data DIR] [--window i] [--bf-count N]

Verification discipline: exact enumeration, the pair SET must equal the brute-force set, every HIT is re-verified in
exact Python integers, a red arm must fail for its stated reason.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from logging_utils import get_logger  # noqa: E402

ROOT = HERE.parent
BUILD = ROOT / "bin"
ENG, BRUTE, V3 = BUILD / "subq_engine", BUILD / "brute_pairs", BUILD / "quadratic_engine"
DATA = ROOT / "runs" / "gate"
KNOWN = [(120, 143, 266, 218, 241), (143, 408, 1015, 437, 1013), (16660, 21456, 78793, 27593, 78644),
         (865007, 2441880, 5940794, 2620682, 5927569)]
log = None


def run(cmd, out_file: Path):
    """Run a binary, stdout to out_file, return (rc, stdout text, stderr text, wall seconds)."""
    DATA.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with open(out_file, "w", encoding="utf-8") as fh:
        cp = subprocess.run([str(c) for c in cmd], stdout=fh, stderr=subprocess.PIPE, text=True,
                            stdin=subprocess.DEVNULL)
    return cp.returncode, out_file.read_text(encoding="utf-8"), cp.stderr, time.time() - t0


def engine(clo, chi, K0, threads, mode, tag, sides="12", tlo=0, thi=0, arm="none", listmax=0):
    prefix = DATA / tag
    rc, out, err, wall = run([ENG, clo, chi, K0, threads, mode, prefix, listmax, sides, tlo, thi, arm],
                             DATA / f"{tag}_stdout.txt")
    done = [ln for ln in out.splitlines() if ln.startswith("DONE")]
    hits = {ln.strip() for ln in out.splitlines() if ln.startswith("HIT ")}
    stats = [ln for ln in out.splitlines() if ln.startswith("STATS")]
    log.info("engine %s: rc %d, %.1f s, %s", tag, rc, wall, done[0] if done else "NO DONE LINE " + err.strip()[:300])
    return {"rc": rc, "done": done[0] if done else "", "hits": hits, "stats": stats[0] if stats else "",
            "summary": prefix.with_name(prefix.name + "_summary.txt"), "err": err, "wall": wall}


def read_summary(p: Path):
    d = {}
    for ln in p.read_text(encoding="utf-8").splitlines():
        c, n, h = ln.split()
        d[int(c)] = (int(n), int(h))
    return d


def brute(clo, chi, tag):
    prefix = DATA / tag
    summ = prefix.with_name(prefix.name + "_summary.txt")
    if summ.exists() and (DATA / f"{tag}_stdout.txt").exists() and "DONE" in (DATA / f"{tag}_stdout.txt").read_text():
        log.info("brute force %s reused (complete earlier run in this data directory)", tag)
        return read_summary(summ)
    rc, out, err, wall = run([BRUTE, clo, chi, prefix, 0], DATA / f"{tag}_stdout.txt")
    log.info("brute force %s: rc %d, %.1f s", tag, rc, wall)
    if rc != 0:
        raise SystemExit(f"brute force failed: {err}")
    return read_summary(summ)


def compare(eng_summ: dict, bf: dict, label: str) -> bool:
    bad = [c for c in bf if eng_summ.get(c) != bf[c]]
    extra = [c for c in eng_summ if c not in bf]
    npairs = sum(v[0] for v in bf.values())
    if bad or extra:
        c0 = (bad + extra)[0]
        log.info("  %s: FAIL, %d c differ (first c = %d: engine %s, brute %s), %d extra", label, len(bad), c0,
                 eng_summ.get(c0), bf.get(c0), len(extra))
        return False
    log.info("  %s: PASS, %d c, %d pairs, count and hash equal at every c", label, len(bf), npairs)
    return True


def v3_hits(lo, hi, tag, threads=4):
    """HIT lines of the quadratic engine for lo < c <= hi (its own window convention)."""
    rc, out, err, wall = run([V3, hi, threads, lo], DATA / f"{tag}_stdout.txt")
    done = [ln for ln in out.splitlines() if ln.startswith("DONE")]
    log.info("quadratic engine %s: rc %d, %.1f s, %s", tag, rc, wall, done[0] if done else "NO DONE LINE")
    if rc != 0 or not done:
        raise SystemExit("quadratic engine failed")
    return {ln.strip() for ln in out.splitlines() if ln.startswith("HIT ")}


def is_solution(s):
    a, b, c, d, e = s
    return (min(s) > 0 and d != e and a * a + b * b + c * c == d * d + e * e and a**4 + b**4 + c**4 == d**4 + e**4)


def check_hits_and_controls(hits: set, clo: int, chi: int, label: str) -> bool:
    sols = set()
    for ln in hits:
        s = tuple(int(x) for x in ln.split()[1:])
        if len(s) != 5 or not is_solution(s) or not (clo <= s[2] <= chi):
            log.info("  %s: FAIL, HIT line is not a solution in the window: %s", label, ln)
            return False
        sols.add(tuple(sorted(s[:3])) + tuple(sorted(s[3:])))
    expected = {tuple(k * t for t in S) for S in KNOWN for k in range((clo + S[2] - 1) // S[2], chi // S[2] + 1) if k >= 1}
    missing = expected - sols
    if missing:
        log.info("  %s: FAIL, planted control missing: %s (%d missing)", label, sorted(missing)[0], len(missing))
        return False
    log.info("  %s: PASS, %d HIT lines, %d distinct sorted solutions, all exact, %d planted controls present",
             label, len(hits), len(sols), len(expected))
    return True


def part_smoke():
    bf = brute(1, 3000, "bf_1_3000")
    ok = True
    for K0 in [50, 3000, 100000]:
        for th in [1, 4]:
            r = engine(1, 3000, K0, th, "gate", f"smoke_K{K0}_t{th}")
            ok &= r["rc"] == 0 and bool(r["done"]) and compare(read_summary(r["summary"]), bf, f"smoke K0={K0} t={th}")
    r = engine(1001, 3000, 3000, 4, "gate", "smoke_win_1001_3000")
    ok &= r["rc"] == 0 and compare(read_summary(r["summary"]), {c: v for c, v in bf.items() if c >= 1001}, "smoke window")
    log.info("RESULT: smoke (c <= 3000) %s.", "PASS" if ok else "FAIL")


N_A = 100000


def part_a():
    bf = brute(1, N_A, "bf_1_100000")
    ok = True
    runs = []
    for K0 in [round(N_A ** 0.9), N_A, round(N_A ** 1.2)]:
        for th in [1, 4]:
            r = engine(1, N_A, K0, th, "gate", f"a_K{K0}_t{th}")
            good = r["rc"] == 0 and r["done"] and compare(read_summary(r["summary"]), bf, f"K0={K0} threads={th}")
            ok &= bool(good)
            runs.append((K0, th, r["wall"], r["done"], r["stats"]))
    # campaign split at K0 = N^1.1: side 2 over [1, N], side 1 in two c windows, summed per c
    K0 = round(N_A ** 1.1)
    r2 = engine(1, N_A, K0, 4, "gate", f"a_split_K{K0}_side2", sides="2")
    r1a = engine(1, 50000, K0, 4, "gate", f"a_split_K{K0}_side1_lo", sides="1")
    r1b = engine(50001, N_A, K0, 4, "gate", f"a_split_K{K0}_side1_hi", sides="1")
    if all(r["rc"] == 0 and r["done"] for r in (r2, r1a, r1b)):
        tot = {}
        for r in (r2, r1a, r1b):
            for c, (n, h) in read_summary(r["summary"]).items():
                n0, h0 = tot.get(c, (0, 0))
                tot[c] = (n0 + n, (h0 + h) % 2**64)
        ok &= compare(tot, bf, f"split K0={K0}: side 2 on [1,N] + side 1 on two windows, summed")
    else:
        ok = False
        log.info("  split runs failed")
    (DATA / "part_a_runs.json").write_text(json.dumps(runs, indent=1))
    log.info("RESULT: part a (pair set per c for every c <= %d, 3 thresholds x 1 and 4 threads, plus the campaign split) "
             "%s.", N_A, "PASS" if ok else "FAIL")


def part_b():
    if not any(f for f in DATA.glob("a_*_stdout.txt") if "split" not in f.name):
        log.info("RESULT: part b needs the outputs of part a in %s, run part a first. FAIL.", DATA)
        return
    v3 = v3_hits(0, N_A, "b_v3_0_100000")
    ok = True
    for f in sorted(DATA.glob("a_*_stdout.txt")):
        if "split" in f.name:
            continue
        hits = {ln.strip() for ln in f.read_text().splitlines() if ln.startswith("HIT ")}
        same = hits == v3
        ok &= same
        log.info("  %s: %d HIT lines, quadratic engine %d: %s", f.name, len(hits), len(v3), "EQUAL" if same else
                 f"DIFFER (engine only {sorted(hits - v3)[:2]}, quadratic only {sorted(v3 - hits)[:2]})")
    split = set()
    for f in sorted(DATA.glob("a_split_*_stdout.txt")):
        split |= {ln.strip() for ln in f.read_text().splitlines() if ln.startswith("HIT ")}
    ok &= split == v3
    log.info("  split runs (union): %d HIT lines: %s", len(split), "EQUAL" if split == v3 else "DIFFER")
    ok &= check_hits_and_controls(v3, 1, N_A, "quadratic engine HITs c <= 10^5 vs planted controls")
    log.info("RESULT: part b (HIT lines for c <= 10^5 equal the quadratic engine's) %s.", "PASS" if ok else "FAIL")


WINDOWS_C = [(1023800, 1024799), (10006000, 10006999), (5940000, 5940999)]


def part_c(bf_count: int, window: int = -1):
    ok = True
    for clo, chi in (WINDOWS_C if window < 0 else [WINDOWS_C[window]]):
        K0 = round(chi ** 1.15)
        r = engine(clo, chi, K0, 4, "gate", f"c_{clo}_{chi}_K{K0}")
        ok &= r["rc"] == 0 and bool(r["done"])
        log.info("  stats: %s", r["stats"])
        v3 = v3_hits(clo - 1, chi, f"c_v3_{clo}_{chi}")
        same = r["hits"] == v3
        ok &= same
        log.info("  window [%d, %d]: engine %d HIT lines, quadratic engine %d: %s", clo, chi, len(r["hits"]), len(v3),
                 "EQUAL" if same else "DIFFER")
        ok &= check_hits_and_controls(r["hits"], clo, chi, f"window [{clo}, {chi}] controls")
        bhi = chi if chi < 2_000_000 else min(chi, clo + bf_count - 1)
        bf = brute(clo, bhi, f"bf_{clo}_{bhi}")
        es = {c: v for c, v in read_summary(r["summary"]).items() if c <= bhi}
        ok &= compare(es, bf, f"window [{clo}, {chi}] pairs vs brute force on [{clo}, {bhi}]")
    log.info("RESULT: part c (windows of 1000 c near 10^6, 10^7 and at the fourth solution: HITs equal the quadratic "
             "engine's, pairs equal the brute force where run, controls present) %s.", "PASS" if ok else "FAIL")


def recheck_dump(path: Path, chi: int, K0: int) -> tuple[int, int]:
    """Exact Python recheck of every P4 / P5 / h value in a dump_bounds file. Returns (lines, failures)."""
    n = bad = 0
    for ln in path.read_text().splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split()
        n += 1
        t, s, a, b = map(int, f[1:5])
        j, Q = t * t - s * s, 4 * t
        P = isqrt(j * Q * Q) + 1
        D0Q = t * P - j * Q
        Rn = chi - isqrt(chi * chi - s * s * K0)
        Rd = chi - (isqrt(chi * chi - t * t * K0) + 1)
        useL = Rd > 0 and Rn * t * t < s * s * Rd
        B5 = s * s * Rd * Rd - t * t * Rn * Rn
        if f[0] == "P":
            ehi0, ehi4, ehi = map(int, f[5:8])
            want0 = (2 * a * b * chi - 1) // (s * s)
            want4 = min(want0, (2 * chi * t * t * D0Q * D0Q - 1) // (a * b * s * s * j * Q * Q)) if want0 >= 1 else want0
            want = want4
            if useL and want4 >= 1:
                want = min(want4, (2 * chi * D0Q * D0Q * Rd * Rd) // (a * b * Q * Q * B5))
            if (ehi0, ehi4, ehi) != (want0, want4, want) or int(f[8]) != int(useL):
                bad += 1
                if bad <= 3:
                    log.info("  dump mismatch: %s (want %d %d %d)", ln, want0, want4, want)
        else:
            e, before, after = map(int, f[5:8])
            b2 = s * s // b
            R = (2 * chi * e * t * t - 1) // (a * b2 * j)
            wb = isqrt(R)
            wa = wb
            if wb >= 1:
                npk = isqrt((2 * e * chi * b * Rd * Rd) // (a * B5))
                wa = min(wb, npk)
            if (before, after) != (wb, wa):
                bad += 1
                if bad <= 3:
                    log.info("  dump mismatch: %s (want %d %d)", ln, wb, wa)
    return n, bad


def overflow_region(tlo: int, thi: int, tag: str) -> bool:
    """chi = 10^6, K0 = 10^4 (T = 10^4), side 2 only, t in [tlo, thi]: the unguarded 128-bit P4 products overflow
    here. The red arm must be caught by a CHECK (exit 3), the green arm must finish, its dumped bounds recheck."""
    rr = engine(999001, 1000000, 10000, 1, "count", f"{tag}_red", sides="2", tlo=tlo, thi=thi, arm="red_f1")
    fired = rr["rc"] == 3 and "overflow" in rr["err"]
    log.info("  arm red_f1: rc %d, stderr %s -> %s", rr["rc"], rr["err"].strip()[:200],
             "CAUGHT as required" if fired else "NOT CAUGHT (WRONG)")
    rg = engine(999001, 1000000, 10000, 1, "count", f"{tag}_green", sides="2", tlo=tlo, thi=thi, arm="dump_bounds")
    green = rg["rc"] == 0 and bool(rg["done"])
    n, bad = recheck_dump(DATA / f"{tag}_green_bounds.txt", 1000000, 10000)
    log.info("  green arm of the overflow region: rc %d, %s ; exact recheck of %d P4 / P5 / h values: %d failures",
             rg["rc"], rg["done"], n, bad)
    return fired and green and bad == 0 and n > 0


def part_d():
    ok = True
    # red arms that must FAIL the pair-set gate (c <= 20000, K0 = 20000 ; red_pack21 near 10^7)
    bf = brute(1, 20000, "bf_1_20000")
    for armname in ["none", "red_tight", "red_e", "red_drop"]:
        r = engine(1, 20000, 20000, 4, "gate", f"d_{armname}", arm=armname)
        passed = r["rc"] == 0 and bool(r["done"]) and compare(read_summary(r["summary"]), bf, f"arm {armname}")
        want = armname == "none"
        ok &= passed == want
        log.info("  arm %s: gate %s, expected %s -> %s", armname, "PASS" if passed else "FAIL",
                 "PASS" if want else "FAIL", "as required" if passed == want else "WRONG")
    clo, chi = 10006000, 10006199
    bfw = brute(clo, chi, f"bf_{clo}_{chi}")
    for armname in ["none", "red_pack21"]:
        r = engine(clo, chi, round(chi ** 1.15), 4, "gate", f"d_{armname}_{clo}", arm=armname)
        passed = r["rc"] == 0 and bool(r["done"]) and compare(read_summary(r["summary"]), bfw, f"arm {armname} near 10^7")
        want = armname == "none"
        ok &= passed == want
        log.info("  arm %s near 10^7: gate %s, expected %s -> %s", armname, "PASS" if passed else "FAIL",
                 "PASS" if want else "FAIL", "as required" if passed == want else "WRONG")
    ok &= overflow_region(6280, 6300, "d_f1")
    log.info("RESULT: part d (red arms red_tight, red_e, red_drop, red_pack21 fail the gate, red_f1 is caught by a "
             "CHECK, the green arm of the overflow region finishes and its bounds recheck exactly) %s.",
             "PASS" if ok else "FAIL")


def part_f1():
    ok = overflow_region(6280, 6300, "f1")
    log.info("RESULT: part f1 (red_f1 caught by a CHECK, the green arm of the same region finishes, its bounds "
             "recheck exactly in Python) %s.", "PASS" if ok else "FAIL")


def part_c7():
    f = DATA / "d_none_10006000_stdout.txt"
    if not f.exists():
        log.info("RESULT: part c7 needs the part-d run d_none_10006000 in %s, run part d first. FAIL.", DATA)
        return
    txt = f.read_text()
    hits = {ln.strip() for ln in txt.splitlines() if ln.startswith("HIT ")}
    done = [ln for ln in txt.splitlines() if ln.startswith("DONE")]
    v3 = v3_hits(10006000 - 1, 10006199, "c7_v3_10006000_10006199")
    ok = bool(done) and hits == v3
    log.info("  window [10006000, 10006199]: engine %d HIT lines, quadratic engine %d: %s ; %s", len(hits), len(v3),
             "EQUAL" if hits == v3 else "DIFFER", done[0] if done else "no DONE line")
    ok &= check_hits_and_controls(hits, 10006000, 10006199, "window near 10^7 controls")
    log.info("RESULT: part c7 (HITs near 10^7 equal the quadratic engine's, controls present) %s.",
             "PASS" if ok else "FAIL")


def part_e():
    ok = True
    n = 0
    for f in sorted(DATA.glob("*_stdout.txt")):
        if f.name.startswith(("a_", "c_1", "c_5", "smoke_")) and "v3" not in f.name and "split" not in f.name:
            txt = f.read_text()
            done = [ln for ln in txt.splitlines() if ln.startswith("DONE")]
            if not done:
                continue
            kv = dict(x.split("=", 1) for x in done[0].split()[2:] if "=" in x)
            hits = {ln.strip() for ln in txt.splitlines() if ln.startswith("HIT ")}
            ok &= check_hits_and_controls(hits, int(kv["clo"]), int(kv["chi"]), f.name)
            n += 1
    ok &= n > 0
    log.info("RESULT: part e (planted controls and exact HIT check on %d gated engine runs) %s.", n,
             "PASS" if ok else "FAIL")


def main():
    global log, DATA
    ap = argparse.ArgumentParser()
    ap.add_argument("part", choices=["smoke", "a", "b", "c", "c7", "d", "f1", "e"])
    ap.add_argument("--data", default=str(DATA), help="directory for engine outputs and logs (default runs/gate)")
    ap.add_argument("--window", type=int, default=-1, help="part c: only this window index (0, 1, 2)")
    ap.add_argument("--bf-count", type=int, default=200)
    args = ap.parse_args()
    DATA = Path(args.data).resolve()
    DATA.mkdir(parents=True, exist_ok=True)
    log = get_logger(f"gate_{args.part}", DATA / "logs")
    for b in (ENG, BRUTE, V3):
        if not b.exists():
            log.info("RESULT: %s is missing, run scripts/build.sh first. FAIL.", b)
            return 1
    log.info("gate part %s, data %s", args.part, DATA)
    {"smoke": part_smoke, "a": part_a, "b": part_b, "c": lambda: part_c(args.bf_count, args.window), "c7": part_c7,
     "d": part_d, "f1": part_f1, "e": part_e}[args.part]()
    return 0


if __name__ == "__main__":
    sys.exit(main())
