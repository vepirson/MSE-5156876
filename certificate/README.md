# Certificates

The records of the two campaigns to $N=10^{7}$ and of the campaign to $N=10^{8}$, as written by the machine that ran
them (paths and the host name in the records are that machine's). Every file is listed with its SHA-256 in
[`SHA256SUMS`](SHA256SUMS).

| Folder | Campaign | Files |
|---|---|---|
| `quadratic_1e7/` | quadratic engine, 200 windows of $c$, 24 threads, 2026-12-12 to 2026-12-13, 9.6 h | `plan.json`, `journal.jsonl`, `hits/hits_w00001.txt` .. `hits_w00200.txt` |
| `subq_1e7/` | sub-quadratic engine, 15 units, 32 threads, 2026-12-14, 57 min | `plan.json`, `journal.jsonl`, `hits/hits_<unit>.txt`, `check_1e7.out` |
| `subq_1e8/` | sub-quadratic engine, 44 units, 24 threads, 2026-12-14 to 2026-12-17, 44.5 h | `plan.json`, `journal.jsonl`, `hits/hits_<unit>.txt` (one as `.txt.gz`), `check_1e8.out` |

What each file proves:

- `plan.json`: the cover of $[1,N]$. For the quadratic run the window boundaries
  $\lfloor\sqrt{N^2 i/200}\rfloor$, for the sub-quadratic run $N$, $K_0=\mathrm{round}(N^{1.1})=50118723$, $T=1412$,
  the side-2 ranges of $t$ and the side-1 windows of $c$, and the SHA-256 of the engine source.
- `journal.jsonl`: one record per finished window or unit, with its DONE line (the engine's own counts: pairs, hits,
  elapsed time), the SHA-256 of the source and of the binary, the thread count and a UTC time. A unit is recorded only
  after the runner re-checked every HIT in exact integers and, for side-1 units, found every multiple of every known
  primitive solution in the window (planted controls).
- `hits/`: every solution found, one `HIT a b c d e` line each, sorted, with the engine arguments and source hash in
  the header and the DONE line at the end.
- `subq_1e7/check_1e7.out`: the acceptance check run on the machine right after the campaign
  (`scripts/check_campaign.py`): the 15 units are complete, the sum of the emitted pairs is 20578299204, equal to the
  sum of the quadratic engine's same-kernel pairs over its 200 windows, and the 47572 HIT lines equal the quadratic
  engine's set.

The records name the engines by their file names at run time: `subqbuild_engine.cpp` is `src/subq_engine.cpp` and
`csize_exhaustive_search_v3.cpp` is `src/quadratic_engine.cpp`. The shipped sources differ from the ones that ran
only in comments, with the same number of lines (so the line numbers in the engines' CHECK messages are unchanged):
the comment-free token streams are identical, and the binaries built from both with the same flags and stripped with
`strip` differ only in the 20-byte GNU build-id note (computed by the linker before `strip` runs).
Linked with `-Wl,--build-id=none` and stripped, they are byte-identical. The SHA-256 of the sources that ran are `21a32801...` (sub-quadratic) and `1dd3d6b6...`
(quadratic), as in the records.

## Re-check

```
python3 scripts/check_certificate.py --run certificate/subq_1e7 --ref certificate/quadratic_1e7 \
    --solutions results/solutions_1e7.txt --sums certificate/SHA256SUMS
```

checks, in exact integers and in about 3 seconds: both covers, every record and DONE line against its unit, every hits
file against the journal, every HIT line as a solution, the equal pair totals (20578299204) and equal solution sets
(47572) of the two engines, and that the solutions are exactly the multiples $kS$, $kc(S)\le10^{7}$, of the four
primitive solutions in `results/solutions_1e7.txt` (37593, 9852, 126 and 1 multiples). Expected last line:
`RESULT: PASS`. To re-run a part of the search itself, run one unit or window again with the arguments in its
record (for example `bin/quadratic_engine 707106 4 0` for the first window) and compare its DONE counts and hits.

## 10^8

The sub-quadratic campaign to $N=10^{8}$ ran on 24 threads by a private launch script of the machine, with the engine
source of the $10^{7}$ run (`21a32801...`) and the parameters of `scripts/steps.sh run1e8`: 44 units, 32 of side 2
and 12 of side 1, $K_0=630957344$, $T=3981$, side-1 windows at most 12500000 wide. First `start` record
2026-12-14T19:28:34Z, `complete` 2026-12-17T03:15:53Z, the unit wall times sum to 44.5 h. The machine reset once on
2026-12-15. The runner was restarted with the same source and binary (second `start` record, 39 units already ok) and
ran the interrupted unit `s1_c37500001_50000000` again from its start. The journal has no failed unit.

The largest hits file, `hits/hits_s2_t2_703.txt` (22134210 bytes, 458557 HIT lines), is stored as
`hits_s2_t2_703.txt.gz` (written with `gzip -9 -n`). The original file has SHA-256
`e2af5e14f2a148190fb12e6989ee3c694fee37a14edbf5c31f93b9e78d303b4d`, and `gzip -dc` gives it back byte for byte.
`check_certificate.py` reads the `.txt.gz` when the `.txt` is absent. All other files are as the machine wrote them.

There is no second engine at this size. Re-check:

```
python3 scripts/check_certificate.py --run certificate/subq_1e8 --solutions results/solutions_1e8.txt
```

checks, in exact integers and in about 8 seconds: the cover of $[1,10^{8}]$ (side-1 windows tile $[1,10^{8}]$, side-2
ranges of $t$ tile $[2,3981]$), every record and DONE line against its unit, every hits file against the journal,
every HIT line as a solution with $c$ in its unit, and that the 475752 solutions are exactly the multiples $kS$,
$kc(S)\le10^{8}$, of the six primitive solutions in `results/solutions_1e8.txt` (375939, 98522, 1269, 16, 4 and 2
multiples). The sum of the emitted pairs is 434199374569. Its output is `subq_1e8/check_1e8.out`, last line
`RESULT: PASS. Every c <= 100000000 is covered, every HIT is exact, the solutions are exactly the multiples of 6
primitive solutions.`
