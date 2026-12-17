# a^k+b^k+c^k = d^k+e^k for k = 2 and 4, exhaustive search

All primitive solutions in positive integers of

$$a^2+b^2+c^2=d^2+e^2,$$

$$a^4+b^4+c^4=d^4+e^4,$$

with $d\ne e$ and largest term at most $N$ (MSE question [5156876](https://math.stackexchange.com/q/5156876)).

Search design, engines and proofs by Claude Opus 5.5.

**Up to $10^{8}$ there are exactly six primitive solutions, five on the two families and one on neither.** Up to
$10^{7}$ there are exactly four, and two independent engines find the same number of candidate pairs (20578299204 in
total) and the same 47572 solutions (multiples included). The search to $10^{8}$ (434199374569 candidate pairs, 475752
solutions with multiples) has one engine.

| $a, b, c$ | $d, e$ | family | point |
|---|---|---|---|
| 120, 143, 266 | 218, 241 | I | $P$ |
| 143, 408, 1015 | 437, 1013 | II | $Q$ |
| 16660, 21456, 78793 | 27593, 78644 | II | $2Q$ |
| 865007, 2441880, 5940794 | 2620682, 5927569 | I | $2P$ |
| 3543481, 8870719, 20879880 | 9702389, 20810549 | II | $3Q$ |
| 11240255, 16599123, 42058128 | 20684113, 41748387 | neither | - |

Family I is the hyperplane $a-b=d-e$ (elliptic curve $y^2=x^3-21x-20$, conductor 288, Choudhry 2016), family II
the intersection of two quadrics free of $c$ (elliptic curve $y^2=x(x-44)(x+81)$, conductor 1320, rank 1). Both carry
infinitely many solutions. The sixth solution lies on neither: for no order and signs of its terms does it satisfy
$a-b=d-e$ or the two quadrics of family II (exact check in `verify_solutions.py`). The next members of the two
families, $4Q$ and $3P$, lie above $10^{10}$, see [`results/solutions_1e8.txt`](results/solutions_1e8.txt).

## Build and run

Needs g++ with C++17 and OpenMP (GCC 11 or newer), Python 3.9 or newer (standard library only), bash, Linux or WSL.
Tested with GCC 11.4 and Python 3.10.

```
bash scripts/build.sh                      # bin/subq_engine, bin/brute_pairs, bin/quadratic_engine
python3 scripts/verify_solutions.py        # the solution list to 10^7, exact, under 1 s
python3 scripts/verify_solutions.py results/solutions_1e8.txt              # the list to 10^8
python3 scripts/verify_solutions.py --gate # the family labels, red arms included
python3 scripts/check_certificate.py --run certificate/subq_1e7 --ref certificate/quadratic_1e7 \
    --solutions results/solutions_1e7.txt --sums certificate/SHA256SUMS     # the 10^7 records, 3 s
python3 scripts/check_certificate.py --run certificate/subq_1e8 \
    --solutions results/solutions_1e8.txt                                   # the 10^8 records, 8 s
python3 scripts/campaign.py --N 1000000 --u1 5 --u2 4 --threads 4 --run-dir runs/run_1e6    # a search to 10^6
python3 scripts/render.py --run-dir runs/run_1e6                            # progress, ETA, solutions
```

`campaign.py` compiles the engine into the run directory, runs side 2 in chunks of $t$ and side 1 in dyadic windows
of $c$, re-checks every hit in exact integers and the planted controls (every multiple of every known primitive
solution must reappear), and writes `plan.json`, `journal.jsonl` and `hits/`. It resumes after an interruption, stops
between units when a file `STOP` appears in the run directory, and refuses a run directory whose plan differs. The
full $10^{7}$ and $10^{8}$ steps are in `scripts/steps.sh` (`run1e7`, `check1e7`, `run1e8`).

The quadratic engine runs one window per call: `bin/quadratic_engine N threads Nmin` lists every solution with
$N_{min}<c\le N$ (its $10^{7}$ campaign used the 200 windows in `certificate/quadratic_1e7/plan.json`).

## Gates and measured times

| command | checks | expected | time |
|---|---|---|---|
| `python3 scripts/gate.py smoke` | pair set per $c$ = brute force, $c\le3000$, 3 thresholds x 1 and 4 threads, a window | `RESULT: smoke (c <= 3000) PASS.` | 17 s |
| `python3 scripts/gate.py a` | the same for every $c\le10^{5}$ (34826080 pairs), 3 thresholds x 1 and 4 threads, the campaign split | `RESULT: part a ... PASS.` | 16 min |
| `python3 scripts/gate.py b` | after a (it reads the outputs of part a in the same `--data` folder, alone it ends in FAIL): HIT lines for $c\le10^{5}$ = the quadratic engine's | `... PASS.` | 26 s |
| `python3 scripts/gate.py e` | every gated HIT exact, every planted control present | `... PASS.` | 1 s |
| `python3 scripts/gate.py c --window 0` | 1000 $c$ near $10^{6}$: hits = quadratic engine, pairs = brute force | `... PASS.` | 6 min |
| `python3 scripts/gate.py c --window 2` | 1000 $c$ around the fourth solution, pairs = brute force on the first 200 | `... PASS.` | 25 min |
| `python3 scripts/gate.py d` | red arms: red_tight, red_e, red_drop ($c\le20000$) and red_pack21 (200 $c$ near $10^{7}$) fail the pair gate, the unguarded overflow red_f1 is caught by a CHECK, the green arms pass, and the green arm of the overflow region rechecks 400000 bounds exactly | `RESULT: part d ... PASS.` | 92 min |
| `python3 scripts/gate.py c7` | after d: hits of 200 $c$ near $10^{7}$ = quadratic engine | `... PASS.` | 1 min |

Times of smoke, a, b, e and d: each part run once in its shipped form, from a clean copy, on an Intel i7-1260P under
WSL (Ubuntu 22.04, GCC 11.4, Python 3.10), at most 4 threads, `ulimit -v 3000000`, 2026-12-14 (d: 21:42 to 23:14
UTC) and 2026-12-15 (smoke, a, b, e). Parts c and c7: the same machine and engine, 2026-12-14, before packaging. Window 1
of part c (1000 $c$ near $10^{7}$) was not run: its first 200 values of $c$ are the window of part d, which compares
their pair sets with the brute force, and part c7 compares their hits with the quadratic engine. Outputs go to
`runs/gate/` (about 30 MB for parts smoke, a, b, e, and 21 MB for part d).

Campaigns: quadratic engine to $10^{7}$ in 9.6 h on 24 threads, sub-quadratic engine to $10^{7}$ in 57 min on 32
threads (Intel i9-13900, 2026-12-12 and 2026-12-14), sub-quadratic engine to $10^{8}$ in 44.5 h on 24 threads (the
same machine, 2026-12-14 to 2026-12-17, section 10^8). Sub-quadratic to $10^{6}$ (the command above): 361 s on 4
threads of the i7-1260P, 3 primitive solutions (2026-12-14).

## How to verify

1. **Certificate.** `check_certificate.py` (command above) checks both $10^{7}$ campaigns in exact integers: the
   cover of $[1,10^{7}]$, every record and DONE line, every hit, equal pair totals and solution sets of the two
   engines, and that the solutions are exactly the multiples of the four primitive ones. For $10^{8}$ (one engine) it
   checks the cover, the records, every hit, and the multiples of the six primitive ones. See
   [`certificate/README.md`](certificate/README.md).
2. **Solutions.** `verify_solutions.py` checks both equations, primitivity, the family of each solution, and
   recomputes the family II solutions from the points $nQ=R_0+nG$ ($G=(-6,150)$ and the fixed base point
   $R_0=(-99/4,2475/8)$ of the curve, which is not the identity of the group law).
3. **Engines.** `gate.py` compares the sub-quadratic engine with a brute force that shares no code with it, and the
   hits with the quadratic engine. Red arms show that the gate fails when the engine is broken.
4. **Re-run.** `steps.sh run1e7` then `steps.sh check1e7` repeats the $10^{7}$ search and compares it with the
   quadratic campaign in `certificate/`.

## Method

With $c$ the largest of $a,b,c$, $a\le b$, $u=a+b$, $v=b-a$ one has
$(e^2-d^2)^2=(c^2-u^2)(c^2-v^2)$, so a solution needs $c>u>v\ge0$, $u\equiv v\pmod 2$ and $c^2-u^2$, $c^2-v^2$ with
the same squarefree kernel. Every such pair is tested for $d^2,e^2$ squares. The largest term is always $c$.

- **Quadratic engine** (`src/quadratic_engine.cpp`): for each $c$, all $u<c$ are grouped by a 64-bit fingerprint of
  the kernel (equal kernels always give equal fingerprints), each candidate pair is re-tested exactly. About $N^2/2$
  steps.
- **Sub-quadratic engine** (`src/subq_engine.cpp`): pairs with a small kernel $K<K_0$ come from the unique
  factorisation $c-u=\delta k_1m^2$, $c+u=\delta k_2n^2$, pairs with a large kernel lie on conics
  $t^2(c^2-u^2)=s^2(c^2-v^2)$ with $t\le N/\sqrt{K_0}$, whose integer points are listed exactly through a closed
  formula for their content. The completeness proof is in [`proof/`](proof/): a summary in
  [`COMPLETENESS.md`](proof/COMPLETENESS.md), the full proof in [`ENUMERATION.md`](proof/ENUMERATION.md) and the
  pruning rules of the engine in [`RULES.md`](proof/RULES.md), checked by an independent AI referee (a separate
  Claude session). The cost is not proved: the reference implementation of the method without the pruning rules was
  measured at about $N^{1.55}$ operations ($K_0=N$, $N$ from $10^{3}$ to $10^{5}$), and the bound $N^{4/3+o(1)}$ holds
  only under two unproved assumptions (see `proof/COMPLETENESS.md`).

Both engines are filters: the runner re-checks every hit in Python integers.

## 10^8

Run on 24 threads of the i9-13900 by a private launch script of the machine, with the engine source of the $10^{7}$
run and the parameters of `steps.sh run1e8` (`--u1 8 --u2 32 --max-width 12500000`: 44 units, $K_0=630957344$,
$T=3981$), from 2026-12-14 19:28 UTC to 2026-12-17 03:16 UTC, 44.5 h of unit time. The machine reset once
(2026-12-15), the runner was restarted with the same binary and ran the interrupted unit again from its start (two
`start` records, no failed unit). Records in [`certificate/subq_1e8/`](certificate/subq_1e8/), the check is the
second `check_certificate.py` command of "Build and run". The 475752 solutions are exactly the multiples of the six
primitive ones (375939, 98522, 1269, 16, 4 and 2 multiples). The quadratic engine was not run to $10^{8}$.

## Files

- `src/`: the sub-quadratic engine, the brute force of the gate, the quadratic engine.
- `scripts/`: build, gate, campaign runner, renderer, acceptance check, certificate check, solution check, steps.
- `certificate/`: the two $10^{7}$ campaigns and the $10^{8}$ campaign (plans, journals, all hits, the check outputs)
  and `SHA256SUMS`.
- `results/`: the primitive solutions to $10^{7}$ and to $10^{8}$ with their families.
- `proof/`: why the sub-quadratic enumeration is complete (`COMPLETENESS.md`), its full proof (`ENUMERATION.md`)
  and the proofs of the engine's pruning rules (`RULES.md`).

Output tags: the engines print names from their development. `CONFIG subqbuild ...` and `DONE subqbuild ...` are the
lines of `src/subq_engine.cpp` (and `scripts/campaign.py` heads its hits files `# engine subqbuild`), `START v3 ...` and `DONE v3 ...` those of `src/quadratic_engine.cpp`, and the hits
files of the quadratic campaign name that engine `csize3` (its file name at run time was
`csize_exhaustive_search_v3.cpp`, see [`certificate/README.md`](certificate/README.md)). The checkers parse these tags.

## References

- MSE 5156876, [Does a parametric family exist for the a^k+b^k+c^k=d^k+e^k, k=2,4 Diophantine
  equation?](https://math.stackexchange.com/q/5156876)
- J. Balakrishnan, F. Najman, A. Shnidman and A. Sutherland, Rational torsion on simple genus two Jacobians (2026),
  [arXiv:2608.28543](https://arxiv.org/abs/2608.28543) (the surface, the first three solutions, family I).
- A. Choudhry, Equal sums of like powers with minimum number of terms, Integers 16 (2016) A77,
  [arXiv:1602.08698](https://arxiv.org/abs/1602.08698) (the curve of family I).
- LMFDB: [288.b3](https://www.lmfdb.org/EllipticCurve/Q/288.b3/) = Cremona 288b1 (family I),
  [1320.m2](https://www.lmfdb.org/EllipticCurve/Q/1320.m2/) = Cremona 1320n2 (family II, the substitution
  $x=X-12$ takes $y^2=x(x-44)(x+81)$ to the model $y^2=X^3+X^2-4020X+46368$ given there).

## License and citation

MIT, see [LICENSE](LICENSE). Cite with [CITATION.cff](CITATION.cff): Matej Veselovac, Exhaustive search for
a^k+b^k+c^k = d^k+e^k, k = 2 and 4, version 1.1.0, 2026-12-17.
