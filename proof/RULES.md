# The pruning rules of the engine

`src/subq_engine.cpp` runs the enumeration of [`ENUMERATION.md`](ENUMERATION.md) (notation, lemmas and the
conditions P1 to P4, C1, C2', C3 are those of that file) with the rules below always on. Each rule does one of three
things: it skips loop iterations that produce nothing, it adds a condition that every *emitted* point satisfies, or
it gives a pair to one side only. So none of them can lose a pair, and every emission still passes the exact tests of
the enumeration. Rules p, o, d, u, c, w, k, h and P5 are the ones named in the engine header. Their proofs were checked
by an independent AI referee (a separate Claude session), who re-derived them and tested them on adversarial inputs
with no failure. The other items (the window trim, the range of $e$, the row constraint $m'\ge1$, the cheap
rejections) are one-line consequences, proved where they are stated. Here $\chi=c_{hi}$ is the top of the window, as
in the engine source.

## 1. Side 1

**Rule p (parity at the source).** Side 1 keeps only even $S_1=d(k_1m^2+k_2n^2)$. If $d$ is even, $S_1$ is even. If
$d$ is odd, $S_1\equiv k_1m+k_2n\pmod 2$ and $\gcd(k_1,k_2)=1$, so: $k_1,k_2$ odd needs $m\equiv n$, $k_1$ even needs
$n$ even, $k_2$ even needs $m$ even. The loops step by 2 inside that class.

**Rule o (row start and orientation).** A tuple needs $m\ge1$ and $k_1m^2\le k_2n^2$, so $n\ge n_0=\mathrm{ceilsqrt}(
\lceil k_1/k_2\rceil)$, and the least value of $k_1m^2+k_2n^2$ is $k_1+k_2n_0^2$, so
$d\le\lfloor2\chi/(k_1+k_2n_0^2)\rfloor$. When $2k_1\le k_2$ the rows run over $n\ge n_0$ and inside a row over $m$.
When $2k_1>k_2$ the rows run over $m$ (outer) and $n$ from $n_{min}(m)=\mathrm{ceilsqrt}(\lceil k_1m^2/k_2\rceil)$ to
$\mathrm{isqrt}(\lfloor(X-k_1m^2)/k_2\rfloor)$, $X=\lfloor2\chi/d\rfloor$. Both orders list the same finite set. The
$m$ loop stops at the first $m$ with $k_1m^2+k_2n_{min}(m)^2>X$, which is correct because that expression does not
decrease with $m$. The window bound $d(k_1m^2+k_2n^2)\ge2c_{lo}$ raises the start of the inner loop exactly.

**Rule d (the $d$ list).** $d$ runs over the squarefree numbers up to the bound of rule o (a bitset), and a $d$ with a
prime factor of $K$ is skipped. This is the same set as in the enumeration, cut by the bound of rule o.

**Window trim.** In the order $2k_1\le k_2$ a row $n$ with $dk_2n^2<c_{lo}$ is skipped: $k_1m^2\le k_2n^2$ gives
$c=(dk_1m^2+dk_2n^2)/2\le dk_2n^2<c_{lo}$.

## 2. Rule u: every pair goes to one side

Side 1 writes each bucket entry with its root $x=dmn$, so that $c^2-u^2=(c-u)(c+u)=K x^2$. For two entries $x_1$ (of
the larger $u$) and $x_2$ (of the smaller $v$), $x_1<x_2$ because $c^2-u^2<c^2-v^2$. With $w=\gcd(x_1,x_2)$ the ratio
of the pair is $s/t=(x_1/w)/(x_2/w)$ in lowest terms and $k'=(c^2-u^2)/s^2=Kw^2$.

**Rule u.** Side 1 does not emit a pair with $t\le T$ and $Kw^2\ge K_0$. Side 2 emits only points with $k'\ge K_0$
(the $k'$ test of the $\lambda$ loop of side 2).

*Proof that rule u splits the pairs exactly by $k'$.* If $k'\ge K_0$ then $t\le T$ by Lemma 4.2, so the side-1 test
"$t\le T$ and $Kw^2\ge K_0$" is the same as "$k'\ge K_0$". A pair with $k'<K_0$ has $K\le k'<K_0$, so the $K$ pass of
side 1 holds it (Corollary 3.2) and keeps it. A pair with $k'\ge K_0$ has $t\le T$ (Lemma 4.2), and the completeness
part of Theorem 6.1 uses $K\ge K_0$ only to get $t\le T$ and $k'\ge K_0$. So side 2 emits it. QED

## 3. Side 2

**Range of $e$.** For fixed $(a,b)$ the engine visits the divisors $e$ of $j$ with $e_{lo}\le e\le e_{hi}$, where
$e_{lo}-1=\max(\lfloor s^2ja/(2bt^2\chi)\rfloor,\lfloor jt^2b/(2as^2\chi)\rfloor)$ is the negation of P1 and P2 and
$e_{hi}$ is the least of $\lfloor(2ab\chi-1)/s^2\rfloor$ (the negation of P3), the bound of P4 of rule c and the bound
of P5 below.

**Rule c (a sharper C1).** Put $Q_d=4t$, $P=\mathrm{isqrt}(jQ_d^2)+1$ and $D_{0Q}=tP-jQ_d$ (`Qd`, `P`, `D0Q` in the
source). Then $P/Q_d>\sqrt j$, and $D_{0Q}\ge1$ because $tP/Q_d>t\sqrt j>j$. From $Q\le0$,
$t(n-m)\le\sqrt{j}\cdot n<(P/Q_d)n$, so every point satisfies

- (C1c) $tQ_d\cdot bm'>(tQ_d-P)\cdot an'$.

The engine uses C1c in place of C1. Repeating Lemma 5.3(v) and Lemma 5.4 with $\sigma+1$ replaced by $P/Q_d$: C1c and
C2' together give $n'>beQ_d/D_{0Q}$ (the apex), the vertices are
$V_0=\big((tQ_d-P)ae/(tD_{0Q}),beQ_d/D_{0Q}\big)$, $V_1=\big((tQ_d-P)an'_{max}/(tQ_db),n'_{max}\big)$ and $V_2$ as
before, a class stops early when $n'_{max}D_{0Q}<beQ_d$, and P4 becomes

- (P4 of rule c) a class is skipped unless $e\cdot abs^2jQ_d^2<2\chi t^2D_{0Q}^2$,

because $c_0>s^2jn^2/(2abet^2)$ (proof of Lemma 5.3(v)) and $n=an'>abeQ_d/D_{0Q}$ give
$c_0>s^2jabeQ_d^2/(2t^2D_{0Q}^2)$, while $c_0\le\chi$. Also $tQ_d-P\ge1$, since $jQ_d^2<(4t^2-2)^2$.

**Rule w (row direction).** Lemma 5.4 holds for every basis of $L_e$. The engine reduces $v_1,v_2$ by integer
unimodular steps (a Gauss reduction, then a reduction adapted to the shape of the polygon, where floating point only
chooses the steps), checks that the determinant is still $\pm e$, computes the row range for both orders of the basis
and keeps the shorter one. Rows and intervals stay exact.

**Rule k (the cone $L^*$).** Let $\mu=m/n$ and $\rho=q/c$, which do not depend on $\lambda$. From $2cE=gF$ (Lemma 5.1),
$\rho=2nE/F=2(s^2-t^2\mu)/(s^2-t^2\mu^2)\in(0,1]$, and $c^2-v^2=q(2c-q)=c^2\rho(2-\rho)$. An emitted point has
$k'=(c^2-v^2)/t^2\ge K_0$ and $c\le\chi$, so $\rho(2-\rho)\ge\tau^2=t^2K_0/\chi^2\le1$. As $x(2-x)$ increases on
$[0,1]$, this is $\rho\ge\rho_0=1-\sqrt{1-\tau^2}$, that is $\rho_0t^2\mu^2-2t^2\mu+(2-\rho_0)s^2\ge0$ (the
denominator $s^2-t^2\mu^2=F/n^2$ is positive). The roots are $\mu_\pm=(1\pm\sqrt{1-\tau^2s^2/t^2})/\rho_0$, and
$\mu_+\ge1/\rho_0\ge1>\mu$, so $\mu\le\mu_-$, where
$$\mu_-=\frac{\chi-\sqrt{\chi^2-s^2K_0}}{\chi-\sqrt{\chi^2-t^2K_0}}\le\frac{R_n}{R_d}$$
with
$$R_n=\chi-\mathrm{isqrt}(\chi^2-s^2K_0),$$
$$R_d=\chi-\mathrm{isqrt}(\chi^2-t^2K_0)-1,$$
when $R_d>0$ (rounding the numerator up and the denominator down). So every emitted point satisfies

- ($L^*$) $bR_d\cdot m'\le aR_n\cdot n'$.

The engine uses $L^*$ when $R_d>0$ and $R_nt^2<s^2R_d$, and then:

- *conic test:* if $(tQ_d-P)R_d>tQ_dR_n$ the conic is skipped, since C1c and $L^*$ together give
  $(tQ_d-P)R_d<tQ_dR_n$ for any point with $n'\ge1$.
- *polygon:* the line $L^*$ meets C2' at $W=\big(R_nae,R_dbe\big)/(s^2R_d-t^2R_n)$. Its slope $aR_n/(bR_d)$ is below the
  slope $b_2/a_2=as^2/(bt^2)$ of C2' (as $R_n/R_d<s^2/t^2$) and, on a conic that passed the conic test, not below
  the slope $(tQ_d-P)a/(tQ_db)$ of C1c. So for $n'$ between the apex and $W$ the upper
  bound of $m'$ is C2' and beyond $W$ it is $L^*$. When $W$ lies below C3 the engine adds the row constraint $L^*$ and
  uses the vertices $V_0$, $V_1$, $W$ and $V_2^*=\big(R_nan'_{max}/(R_db),n'_{max}\big)$. The polygon is the convex
  hull of these four points, so the row range taken from them covers it.
- *$\lambda$ start:* with $k'_1$ the value of $k'$ at $\lambda=1$ (a positive integer, as $t^2X=s^2Y$ with $\gcd(s,t)=1$ for that point),
  $k'=\lambda^2k'_1$, so $k'\ge K_0$ needs $\lambda\ge\mathrm{ceilsqrt}(\lceil K_0/k'_1\rceil)$.

**Rule h (a sharper C3).** Under $L^*$ put $B_5=s^2R_d^2-t^2R_n^2>0$. An emitted point has $c_0\le\chi$ and
$h''\le2e$ (Lemma 5.2 with Lemma 5.3(iv)), so $F''\le2e\chi$. With $0\le m'\le aR_nn'/(bR_d)$ and $aa_2=t^2$,
$F''=ab_2n'^2-a_2bm'^2\ge an'^2B_5/(bR_d^2)$. Hence

- (h) $n'^2\cdot aB_5\le2e\chi\cdot bR_d^2$,

and the engine lowers $n'_{max}$ to the largest $n'$ that satisfies it.

**Rule P5.** Inserting the apex bound $n'>beQ_d/D_{0Q}$ of rule c into (h) gives

- (P5) a class is skipped unless $e\cdot abQ_d^2B_5\le2\chi D_{0Q}^2R_d^2$.

**Row constraint $m'\ge1$.** Lemma 5.3(ii) gives $m'\ge1$, and the engine adds it as a fourth row constraint.

**Cheap rejections.** Before the exact tests a candidate is dropped when $m,n$ are both even or both divisible by 3
(then $\gcd(m,n)>1$), when $F''>2e\chi$ (a point that passes the class tests has $h''\le2e$, so $c_0>\chi$), or when
$c_0>\chi$ (its $\lambda$ loop is empty).

## 4. Exact arithmetic

The bounds of P4 of rule c, P5 and h can exceed 128 bits. The engine compares them in exact multi-limb integers
(`struct Big`). Every other 128-bit product of the per-conic setup, the per-class setup and the per-row bounds goes
through an overflow-checked multiplication or addition that stops the run (exit 3) on overflow. The per-candidate
products are not checked, and the run-time configuration checks ($\chi<2^{31}$, $T<2^{20}$, $2T^2\chi<2^{62}$) bound
them below $2^{95}$ (the engine header gives the bounds). Floating point only picks basis steps and first estimates of
quotients and square roots, and each estimate is corrected by exact integer comparisons. Every side-2 point is checked
on its conic, and every emitted pair is checked to have a square product $(c^2-u^2)(c^2-v^2)$.

## 5. What the engine lists

**Theorem R.** With all rules on, for every window $[c_{lo},\chi]$, every $K_0\ge1$ and every $c$ in the window, side 1
emits exactly the pairs of $c$ with $k'<K_0$ and side 2 (over $t\in[2,T]$) exactly those with $k'\ge K_0$, each once.

*Proof.* Theorem 6.1 and rule u give the split. Rules p, o, d and the window trim skip only tuples that append
nothing. Rules c, w, k, h, P5, the range of $e$, the row constraint and the cheap rejections discard only points that
are not emitted, and every emission passes the exact tests of the enumeration. QED

The split depends on $K_0$ only. So when side 2 runs once over $[1,N]$ in ranges of $t$ that tile $[2,T]$, and side 1
runs on windows of $c$ that tile $[1,N]$, all with the same $K_0$, every pair of every $c\le N$ is emitted exactly once.
This is why the number of emitted pairs of a campaign equals the number of same-kernel pairs counted by the quadratic
engine.
