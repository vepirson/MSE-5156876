"""Exact check of results/solutions_1e7.txt, results/solutions_1e8.txt (or another file of the same format).

For every line "a b c d e family point":
  1. both equations a^2+b^2+c^2 = d^2+e^2 and a^4+b^4+c^4 = d^4+e^4 hold, the terms are positive, d != e, the tuple
     is primitive;
  2. family I lines lie on the hyperplane a - b = d - e in some signed arrangement (a, b two of the first three
     terms, c the third, signs free), family II lines lie on q1 = q2 = 0 in some signed arrangement, and no line lies
     on both, where
       q1 = -3a^2+3ab-3b^2+4ad-4ae-4bd+4be-d^2+5de-e^2,  q2 = 4a^2+4ab+4b^2-3ad+3ae+3bd-3be+d^2-6de+e^2;
     lines with family "-" (point "-") lie on neither: not on the hyperplane and not on q1 = q2 = 0 in any signed
     arrangement;
  3. family II lines with point nQ equal the solution given by nQ = R0 + nG on y^2 = x(x - 44)(x + 81), G = (-6, 150),
     R0 = (-99/4, 2475/8), through t = x/44, w = y/44 and
       a = 7744t^4-18876t^3-34236t^2+34749t+26244,   b = -1936t^4+28644t^3-29916t^2-52731t-6561,
       c = 60(44t^2+162t-81)w,
       d = -1936t^4-55836t^3-21276t^2+37179t+26244,  e = -7744t^4+20196t^3+21276t^2-102789t+6561,
     scaled to a primitive integer tuple and sorted (the three translates nQ + T by 2-torsion give the same tuple).
     R0 is a fixed rational point of the curve, the base point of the family's coset R0 + ZG. It is NOT the identity
     of the group law (the identity is the point at infinity, None in the code), and the name only labels the base.
The labels P, 2P, 3P of family I are those of the question's table and are not recomputed here.

  python3 scripts/verify_solutions.py [results/solutions_1e7.txt]
  python3 scripts/verify_solutions.py --gate      # self-test of the family labels, red arms included

The gate checks the rows themselves, not a file: S5 = (11240255, 16599123, 42058128; 20684113, 41748387) with
family "-" must pass, S5 with family I or II must fail (it lies on neither), S1 = (120, 143, 266; 218, 241) with
family "-" must fail (it lies on family I). Exit 0 and "RESULT: gate PASS" when all four outcomes are as stated.

Standard library only. Verification discipline: exact integers and fractions only.
"""
from __future__ import annotations

import sys
from fractions import Fraction as Fr
from functools import reduce
from itertools import permutations, product
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def q1(a, b, d, e):
    return -3*a*a + 3*a*b - 3*b*b + 4*a*d - 4*a*e - 4*b*d + 4*b*e - d*d + 5*d*e - e*e


def q2(a, b, d, e):
    return 4*a*a + 4*a*b + 4*b*b - 3*a*d + 3*a*e + 3*b*d - 3*b*e + d*d - 6*d*e + e*e


def arrangements(t):
    xs, ys = t[:3], t[3:]
    for i in range(3):
        rest = [xs[j] for j in range(3) if j != i]
        for a, b in permutations(rest):
            for d, e in permutations(ys):
                for sg in product((1, -1), repeat=4):
                    yield sg[0] * a, sg[1] * b, sg[2] * d, sg[3] * e


def on_family_one(t):
    return any(a - b == d - e for a, b, d, e in arrangements(t))


def on_family_two(t):
    return any(q1(a, b, d, e) == 0 and q2(a, b, d, e) == 0 for a, b, d, e in arrangements(t))


A2, A4 = 37, -3564  # y^2 = x(x - 44)(x + 81) = x^3 + 37x^2 - 3564x


def add(P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2 and y1 == -y2:
        return None
    lam = (3*x1*x1 + 2*A2*x1 + A4) / (2*y1) if P == Q else (y2 - y1) / (x2 - x1)
    x3 = lam*lam - A2 - x1 - x2
    return (x3, -(y1 + lam*(x3 - x1)))


def family_two_point(n):
    G, R0 = (Fr(-6), Fr(150)), (Fr(-99, 4), Fr(2475, 8))
    R = None
    Q = G if n >= 0 else (G[0], -G[1])
    for _ in range(abs(n)):
        R = add(R, Q)
    return add(R0, R)


def tuple_from_point(P):
    x, y = P
    t, w = x / 44, y / 44
    a = 7744*t**4 - 18876*t**3 - 34236*t**2 + 34749*t + 26244
    b = -1936*t**4 + 28644*t**3 - 29916*t**2 - 52731*t - 6561
    c = 60*(44*t**2 + 162*t - 81)*w
    d = -1936*t**4 - 55836*t**3 - 21276*t**2 + 37179*t + 26244
    e = -7744*t**4 + 20196*t**3 + 21276*t**2 - 102789*t + 6561
    v = [Fr(z) for z in (a, b, c, d, e)]
    den = reduce(lambda p, q: p * q // gcd(p, q), [z.denominator for z in v], 1)
    iv = [abs(int(z * den)) for z in v]
    g = reduce(gcd, iv)
    iv = [z // g for z in iv]
    return tuple(sorted(iv[:3]) + sorted(iv[3:]))


TORSION = [None, (Fr(0), Fr(0)), (Fr(44), Fr(0)), (Fr(-81), Fr(0))]


def check_row(t, fam, pt):
    """Check one row, return (good, line of text)."""
    a, b, c, d, e = t
    eq = (a*a + b*b + c*c == d*d + e*e and a**4 + b**4 + c**4 == d**4 + e**4 and min(t) > 0 and d != e
          and reduce(gcd, t) == 1 and t == tuple(sorted(t[:3]) + sorted(t[3:])))
    one, two = on_family_one(t), on_family_two(t)
    if fam == "I":
        fam_ok, what = one and not two, "on family I only"
    elif fam == "II":
        fam_ok, what = two and not one, "on family II only"
    elif fam == "-":
        fam_ok, what = not one and not two, "on neither family"
    else:
        fam_ok, what = False, f"family label {fam!r} known"
    pt_ok = True
    if fam == "II":
        k = int(pt[:-1]) if pt[:-1] else 1
        base = family_two_point(k)
        pt_ok = {tuple_from_point(add(base, T)) for T in TORSION} == {t}
    elif fam == "-":
        pt_ok = pt == "-"
    good = eq and fam_ok and pt_ok
    line = (f"{t}: equations, positive, d != e, primitive, sorted {eq}; {what} {fam_ok} (on I {one}, on II {two})"
            + (f"; equals {pt} = R0 + {pt[:-1] or 1}G (all three 2-torsion translates) {pt_ok}" if fam == "II" else "")
            + (f"; point label '-' {pt_ok}" if fam == "-" else "")
            + f" -> {'OK' if good else 'FAIL'}")
    return good, line


def gate() -> int:
    s5 = (11240255, 16599123, 42058128, 20684113, 41748387)
    s1 = (120, 143, 266, 218, 241)
    cases = [("S5 labelled -", s5, "-", "-", True, "it lies on neither family"),
             ("S5 labelled I", s5, "I", "-", False, "red arm: S5 is not on family I"),
             ("S5 labelled II", s5, "II", "Q", False, "red arm: S5 is not on family II"),
             ("S1 labelled -", s1, "-", "-", False, "red arm: S1 lies on family I")]
    ok = True
    for name, t, fam, pt, want, why in cases:
        good, line = check_row(t, fam, pt)
        as_stated = good == want
        ok &= as_stated
        print(f"{name}: expected {'OK' if want else 'FAIL'} ({why}), got {line}"
              f" => {'as expected' if as_stated else 'NOT AS EXPECTED'}")
    print(f"RESULT: gate {'PASS' if ok else 'FAIL'}, {len(cases)} cases.")
    return 0 if ok else 1


def main() -> int:
    if len(sys.argv) > 1 and sys.argv[1] == "--gate":
        return gate()
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "results" / "solutions_1e7.txt"
    ok = True
    n = 0
    for ln in path.read_text(encoding="utf-8").splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.split()
        t = tuple(int(x) for x in f[:5])
        good, line = check_row(t, f[5], f[6])
        ok &= good
        n += 1
        print(line)
    ok &= n > 0
    print(f"RESULT: {'PASS' if ok else 'FAIL'}, {n} solutions checked in exact arithmetic.")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
