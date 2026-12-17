# The enumeration theorem and its proof

This file proves that the two-sided enumeration lists every same-kernel pair, nothing missing and nothing false.
The engine `src/subq_engine.cpp` runs this enumeration with the pruning rules of [`RULES.md`](RULES.md), which only
skip work the enumeration below would discard. The mathematics of sections 1 to 6 (and of `RULES.md`) was checked
line by line by an independent AI referee (a separate Claude session), who re-derived every lemma by hand and tested
every lemma conclusion on every pair of every $c\le500$ and on pairs near $10^{5}$, $3\cdot10^{5}$ and $10^{6}$, with no
failure. This file restates that proof with the same lemmas, in the notation of the engine source. All arithmetic is
exact integer arithmetic.

**Notation.** Section 1 uses $a,b,c,d,e$ for the terms of a solution. From section 2 on, the letters follow the engine
source: $c,u,v$ describe a pair, $d$ is the squarefree factor of side 1, and $a,b,e$ are the divisors that name a
lattice class on side 2. For a positive integer $X$, $\mathrm{sqf}(X)$ is its squarefree kernel ($X=\mathrm{sqf}(X)y^2$
with $\mathrm{sqf}(X)$ squarefree). $\mathrm{isqrt}(x)=\lfloor\sqrt x\rfloor$ for $x\ge0$, and $\mathrm{ceilsqrt}(z)$ is
the least $y\ge0$ with $y^2\ge z$.

## 1. Reduction to same-kernel pairs

**Lemma 1.1.** Let $a,b,c,d,e$ be positive integers with $a^2+b^2+c^2=d^2+e^2$, $a^4+b^4+c^4=d^4+e^4$ and $d<e$, and
let $c$ be the largest of $a,b,c$ and $a\le b$. Put $u=a+b$, $v=b-a$, $X=c^2-u^2$, $Y=c^2-v^2$. Then $0\le v<u<c$,
$u\equiv v\pmod 2$, $XY$ is a square, and $c$ is the largest of all five terms. Conversely, from such $(c,u,v)$ the
terms are $a=(u-v)/2$, $b=(u+v)/2$, $d^2=(S-r)/2$, $e^2=(S+r)/2$ with $S=c^2+(u^2+v^2)/2$ and $r=\sqrt{XY}$.

*Proof.* $(e^2-d^2)^2=2(d^4+e^4)-(d^2+e^2)^2=2(a^4+b^4+c^4)-(a^2+b^2+c^2)^2$, and expanding both sides shows this
equals $(c^2-(a+b)^2)(c^2-(a-b)^2)=XY$. So $XY=(e^2-d^2)^2>0$. As $c\ge b>v$, $Y>0$, hence $X>0$ and $c>u$.
$v<u$ because $a\ge1$, and $u-v=2a$ is even. With $S=a^2+b^2+c^2=d^2+e^2$ and $r=e^2-d^2=\sqrt{XY}$ we get
$e^2=(S+r)/2$, $d^2=(S-r)/2$. Since $X<Y$, $r<(X+Y)/2$ (arithmetic and geometric mean), so
$e^2<(S+(X+Y)/2)/2=c^2$, and $d<e<c$. The converse is the same computation read backwards. QED

By Lemma 1.1 and Lemma 1.2 below, every solution with largest term at most $N$ comes from a *pair of* $c$ for some
$c\le N$: a pair $(u,v)$ with $0\le v<u<c$, $u\equiv v\pmod 2$ and $\mathrm{sqf}(c^2-u^2)=\mathrm{sqf}(c^2-v^2)$.
$P(c)$ is the set of pairs of $c$, and the *kernel* of a pair is $K=\mathrm{sqf}(c^2-u^2)$. Both engines list pairs
and test whether $(S\pm r)/2$ are squares.

**Lemma 1.2 (kernel criterion).** For positive integers $X,Y$: $\mathrm{sqf}(X)=\mathrm{sqf}(Y)$ iff $XY$ is a square
iff $X/Y$ is the square of a rational number.

*Proof.* Write $X=kx^2$, $Y=ly^2$ with $k,l$ squarefree, and $g=\gcd(k,l)$. Then $kl=g^2(k/g)(l/g)$ with $(k/g)(l/g)$
squarefree, so $XY$ is a square iff $k=l$. And $X/Y=(k/l)(x/y)^2$ is a rational square iff $kl=(k/l)l^2$ is a
square. QED

## 2. The enumeration

Input: a window $1\le c_{lo}\le c_{hi}$ of $c$ and a threshold $K_0\ge1$. Put $T=\mathrm{isqrt}(\lfloor
c_{hi}^2/K_0\rfloor)$.

**Side 1 (kernels $K<K_0$).** For every squarefree $K<K_0$, every divisor $k_1$ of $K$ ($k_2=K/k_1$), every squarefree
$d$ with $\gcd(d,K)=1$ and $d(k_1+k_2)\le2c_{hi}$, every $n\ge1$ and $m\ge1$ with $k_1m^2\le k_2n^2$ and
$d(k_1m^2+k_2n^2)\le2c_{hi}$: if $S_1=d(k_1m^2+k_2n^2)$ is even and $c=S_1/2$ lies in the window, append
$u=c-dk_1m^2$ to the bucket of $c$. After all $(k_1,d,m,n)$ of one $K$, emit $(c,x,y)$ for every two entries $x>y$ of
one bucket with $x\equiv y\pmod 2$, then clear the buckets.

**Side 2 (conics).** For every $2\le t\le T$ and $1\le s<t$ with $\gcd(s,t)=1$ put $j=t^2-s^2$,
$\sigma=\mathrm{isqrt}(j)$, $D_0=t(\sigma+1)-j$. For every divisor $a$ of $t^2$ ($a_2=t^2/a$), $b$ of $s^2$
($b_2=s^2/b$) and $e$ of $j$, skip the class $(a,b,e)$ if one of

- (P1) $s^2ja\ge2bet^2c_{hi}$, (P2) $jt^2b\ge2aes^2c_{hi}$, (P3) $s^2e\ge2abc_{hi}$, (P4)
  $abes^2j\ge2c_{hi}t^2D_0^2$

holds, else run CLASS$(a,b,e)$:

- $n'_{max}=\mathrm{isqrt}(\lfloor(2c_{hi}et^2-1)/(ab_2j)\rfloor)$. Stop if $n'_{max}D_0<be$.
- The lattice $L_e=\{(m',n')\in\mathbb Z^2: bm'\equiv an'\pmod e\}$ and the triangle $D$ given by
  (C1) $tbm'\ge(t-\sigma-1)an'$, (C2') $a_2m'\le b_2n'-e$, (C3) $n'\le n'_{max}$.
- For every $(m',n')\in L_e\cap D$ put $m=bm'$, $n=an'$ and require $m'\ge1$, $\gcd(m,n)=1$, $\gcd(a_2,n')=1$,
  $\gcd(b_2,m')=1$, $\gcd(j,n-m)=e$ and $Q''=ab_2n'^2-2aa_2m'n'+a_2bm'^2\le0$. Put $E''=b_2n'-a_2m'$,
  $F''=ab_2n'^2-a_2bm'^2$, $h''=\gcd(F'',2E'')$, $c_0=F''/h''$, $G=2E''/h''$.
- For every $\lambda\ge1$ with $c_{lo}\le\lambda c_0\le c_{hi}$: $c=\lambda c_0$, $p=\lambda Gm$, $q=\lambda Gn$,
  $u=c-p$, $v=c-q$. Emit $(c,u,v)$ if $u\equiv v\pmod 2$ and $k'=p(2c-p)/s^2\ge K_0$.

**Exact listing of $L_e\cap D$.** A basis of $L_e$ is $v_1=(\kappa,1)$, $v_2=(e,0)$ with $\kappa=ab^{-1}\bmod e$
(and $\kappa=0$ if $e=1$), and any unimodular change of basis may be applied. The vertices of $D$ are
$V_0=\big((t-\sigma-1)ae/(tD_0),be/D_0\big)$ (C1 meets C2'), $V_1=\big((t-\sigma-1)an'_{max}/(tb),n'_{max}\big)$
(C1 meets C3) and $V_2=\big((b_2n'_{max}-e)/a_2,n'_{max}\big)$ (C2' meets C3). For a basis $(v_d,v_i)$ write a
lattice point as $iv_d+kv_i$. The row index is $k(P)=\mathrm{cross}(v_d,P)/\mathrm{cross}(v_d,v_i)$ with
$\mathrm{cross}(x,y)=x_my_n-x_ny_m$. Each $k$ from $\min_r\lfloor k(V_r)\rfloor$ to $\max_r\lceil k(V_r)\rceil$ is a
row, and in a row each constraint reads $\alpha i\le\beta$ with integers $\alpha,\beta$, which gives an exact integer
interval of $i$.

## 3. Side 1: the canonical factorisation

**Lemma 3.1.** Let $K$ be squarefree. The map $(d,k_1,m,n)\mapsto(A,B)=(dk_1m^2,dk_2n^2)$, with $k_1k_2=K$, $d$
squarefree, $\gcd(d,K)=1$, $m,n\ge1$, is a bijection onto the pairs of positive integers $(A,B)$ with
$\mathrm{sqf}(AB)=K$.

*Proof.* (a) $AB=K(dmn)^2$, so $\mathrm{sqf}(AB)=K$. (b) Injective: $dk_1$ is squarefree ($d$ and $k_1$ are squarefree
and coprime), so $\mathrm{sqf}(A)=dk_1$ and $m$ is determined. Likewise $\mathrm{sqf}(B)=dk_2$. As $\gcd(k_1,k_2)=1$,
$\gcd(\mathrm{sqf}(A),\mathrm{sqf}(B))=d$, so $d,k_1,k_2,m,n$ are functions of $(A,B)$. (c) Surjective: given $(A,B)$
put $\alpha=\mathrm{sqf}(A)$, $\beta=\mathrm{sqf}(B)$, $A=\alpha m^2$, $B=\beta n^2$, $d=\gcd(\alpha,\beta)$,
$k_1=\alpha/d$, $k_2=\beta/d$. Then $d$ is squarefree, $k_1,k_2,d$ are pairwise coprime, $AB=d^2k_1k_2(mn)^2$ with
$k_1k_2$ squarefree, so $k_1k_2=K$ and $\gcd(d,K)=1$. QED

**Corollary 3.2.** Fix a squarefree $K<K_0$. The $K$ pass of side 1 appends $u$ to the bucket of $c$ exactly for the
$(c,u)$ with $c_{lo}\le c\le c_{hi}$, $0\le u<c$ and $\mathrm{sqf}(c^2-u^2)=K$, each once.

*Proof.* Such $(c,u)$ gives $A=c-u\ge1$, $B=c+u\ge1$ with $\mathrm{sqf}(AB)=K$, and Lemma 3.1 gives one
$(d,k_1,m,n)$. It is inside the loops: $d(k_1+k_2)\le A+B=2c\le2c_{hi}$, $k_1m^2\le k_2n^2$ because $A\le B$,
$d(k_1m^2+k_2n^2)=2c\le2c_{hi}$, $S_1=2c$ is even and $c$ is in the window. Conversely an appended $(c,u)$ has
$c^2-u^2=AB$ of kernel $K$ by Lemma 3.1(a), $u\ge0$ from $k_1m^2\le k_2n^2$ and $u<c$ from $m\ge1$. Uniqueness of the
tuple gives "each once". QED

## 4. The ratio of a pair and its conic

**Lemma 4.1.** Let $(u,v)$ be a pair of $c$, $X=c^2-u^2$, $Y=c^2-v^2$. Then $X/Y=(s/t)^2$ with $1\le s<t$,
$\gcd(s,t)=1$, and $k'=X/s^2=Y/t^2$ is a positive integer, so $t^2(c^2-u^2)=s^2(c^2-v^2)$.

*Proof.* $0<X<Y$. By Lemma 1.2 $X/Y$ is the square of a positive rational $s/t$ in lowest terms, with $s<t$.
$t^2X=s^2Y$ and $\gcd(s^2,t^2)=1$ give $s^2\mid X$, and $k'=X/s^2$ gives $Y=t^2k'$. QED

**Lemma 4.2.** In Lemma 4.1, $k'=Kw^2$ for an integer $w\ge1$, where $K=\mathrm{sqf}(X)$, so $k'\ge K$. If
$k'\ge K_0$ and $c\le c_{hi}$, then $t\le T$. In particular this holds when $K\ge K_0$.

*Proof.* $\mathrm{sqf}(k')=\mathrm{sqf}(k's^2)=K$. Then $t^2K_0\le t^2k'=Y\le c^2\le c_{hi}^2$, so
$t^2\le\lfloor c_{hi}^2/K_0\rfloor$ and $t\le T$. QED

## 5. Side 2: every integer point of a conic

Fix coprime $1\le s<t$ and $j=t^2-s^2\ge3$.

**Lemma 5.1 (coordinates).** Let $0\le v<u<c$ be integers with $t^2(c^2-u^2)=s^2(c^2-v^2)$. Put $p=c-u$, $q=c-v$,
$g=\gcd(p,q)$, $m=p/g$, $n=q/g$, $E=s^2n-t^2m$, $F=s^2n^2-t^2m^2$, $Q=s^2n^2-2t^2mn+t^2m^2$, $h=\gcd(F,2E)$. Then
(i) $1\le m<n$ and $\gcd(m,n)=1$, (ii) $E>0$ and $F>0$, (iii) $Q\le0$, with $Q=0$ iff $v=0$, (iv) $G=2E/h$ divides
$g$, and with $\lambda=g/G$: $c=\lambda F/h$, $p=\lambda Gm$, $q=\lambda Gn$. Conversely, for coprime $1\le m<n$ with
$E>0$, $Q\le0$ and any integer $\lambda\ge1$, these formulas give integers with $0\le v<u<c$ on the conic, and the
forward map returns $(m,n,\lambda)$.

*Proof.* (i) $1\le p<q$. (ii) With $c^2-u^2=p(2c-p)$ and $c^2-v^2=q(2c-q)$ the conic reads
(*) $2c(t^2p-s^2q)=t^2p^2-s^2q^2$. If $t^2p=s^2q$, then $(*)$ gives $t^2p^2=s^2q^2$, and dividing by $t^2p=s^2q$
gives $p=q$, a contradiction. If $t^2p>s^2q$, put $w=q-p$ with $1\le w<q$. Then $t^2(q-w)>s^2q$ gives $jq>t^2w$ and so
$jq^2>t^2wq$. From $(*)$ and $c\ge q$: $t^2p^2-s^2q^2\ge2q(t^2p-s^2q)$, that is $t^2w^2\ge jq^2$. Together
$t^2w^2>t^2wq$, so $w>q$, a contradiction. Hence $t^2p<s^2q$, so $E>0$, and dividing $(*)$ by $-g^2$ gives
(**) $2cE=gF$, so $F>0$. (iii) $q\le c$ iff $2nE\le F$ (by $(**)$ and $q=gn$) iff $Q\le0$, with equality iff $q=c$.
(iv) By $(**)$ $2E\mid gF$, and $G=2E/h$ is coprime to $F/h$, so $G\mid g$. Then $c=gF/(2E)=\lambda F/h$, $p=gm$,
$q=gn$. Converse: the formulas give integers with $2cE=gF$ for $g=\lambda G$, which is $(*)$ for $p=gm$, $q=gn$.
$p\ge1$ gives $u<c$, $p<q$ gives $v<u$, $Q\le0$ gives $v\ge0$ by (iii), and $\gcd(p,q)=\lambda G=g$. QED

So the points of a conic in the range are in bijection with the triples $(m,n,\lambda)$, and side 2 never produces the
same point twice.

**Lemma 5.2 (the content).** For coprime $1\le m<n$ with $E>0$:
$\gcd(E,F)=\gcd(t^2,n)\cdot\gcd(s^2,m)\cdot\gcd(j,n-m)$, the three factors are pairwise coprime, and
$h=\gcd(F,2E)\in\{\gcd(E,F),2\gcd(E,F)\}$.

*Proof.* Expanding: $F-nE=t^2m(n-m)$ and $F-mE=s^2n(n-m)$. Put $h'=\gcd(E,F)$, $A_1=\gcd(t^2,n)$,
$A_2=\gcd(s^2,m)$, $A_3=\gcd(j,n-m)$, $\Pi=A_1A_2A_3$. Primes of $A_1$ divide $t$, primes of $A_2$ divide $s$, and a
prime dividing $j$ and $t$ (or $s$) divides $s$ (or $t$), so the factors are pairwise coprime. $A_1$ and $A_2$ divide
$s^2n$ and $t^2m$, so they divide $E$, and $A_3$ divides $E=-jn+t^2(n-m)$. Then $F=nE+t^2m(n-m)$ is divisible by $A_1$
and $A_3$, and $F=mE+s^2n(n-m)$ by $A_2$. So $\Pi\mid h'$. For $h'\mid \Pi$ take a prime $r$ and
$\alpha=v_r(h')$, and use $h'\mid t^2m(n-m)$ and $h'\mid s^2n(n-m)$. If $r\mid t$: when $r\nmid n$, $v_r(E)=0$. When
$r\mid n$, $r\nmid m$ and $r\nmid n-m$, so $\alpha\le v_r(n)$ and $\alpha\le v_r(t^2)$, that is $\alpha\le v_r(A_1)$.
If $r\mid s$: symmetric, $\alpha\le v_r(A_2)$. If $r\nmid st$: $\alpha\le v_r(m)+v_r(n-m)$ and
$\alpha\le v_r(n)+v_r(n-m)$ with $\min(v_r(m),v_r(n))=0$, so $\alpha\le v_r(n-m)$. Let
$\beta=\min(v_r(E),v_r(n-m))\ge\alpha$. If $\beta\ge1$ then $r\nmid n$, and $jn=t^2(n-m)-E$ gives $r^\beta\mid j$, so
$\alpha\le\beta\le v_r(A_3)$. Hence $h'=\Pi$, and $h'\mid h\mid2h'$. QED

**Lemma 5.3 (the class of a point).** Let $(m,n,\lambda)$ come from a point of Lemma 5.1 with $c\le c_{hi}$. Put
$a=\gcd(t^2,n)$, $b=\gcd(s^2,m)$, $e=\gcd(j,n-m)$, $a_2=t^2/a$, $b_2=s^2/b$, $n'=n/a$, $m'=m/b$. Then:
(i) $D_0\ge1$, $\gcd(b,e)=1$ and $(m',n')\in L_e$.
(ii) $\gcd(a_2,n')=1$, $\gcd(b_2,m')=1$, $\gcd(j,n-m)=e$, $m'\ge1$, $\gcd(m,n)=1$.
(iii) $(m',n')$ satisfies C1, C2' and C3.
(iv) $E=abE''$, $F=abF''$, $Q=abQ''$, $h=ab\cdot h''$, so $c_0=F''/h''=F/h$ and $G=2E''/h''=2E/h$.
(v) None of P1 to P4 holds, and $n'_{max}D_0\ge be$.

*Proof.* (i) $\sigma+1>\sqrt j$ and $t>\sqrt j$ give $t(\sigma+1)>j$, so the integer $D_0$ is at least 1. $b\mid s^2$, $e\mid j$ and $\gcd(s,j)=1$. And
$e\mid n-m=an'-bm'$. (ii) $a=\gcd(aa_2,an')=a\gcd(a_2,n')$, likewise for $b$, the rest by definition. (iii) C1: the
identity $t^2(n-m)^2=Q+jn^2$ and $Q\le0$ give $t(n-m)\le\sqrt{j}\cdot n<(\sigma+1)n$, so $tm>(t-\sigma-1)n$, which is C1
(strictly). C2': $E=ab(b_2n'-a_2m')=abE''$, and $abe=\gcd(E,F)$ divides $E$ (Lemma 5.2) with $\gcd(e,ab)=1$, so
$e\mid E''>0$ and $E''\ge e$. C3: from $E>0$, $t^2m<s^2n$, so $t^2m^2<s^4n^2/t^2$ and $F>s^2jn^2/t^2$. From
$c=\lambda F/h\le c_{hi}$ and $h\le2abe$: $F\le2c_{hi}abe$, so $ab_2jn'^2<2c_{hi}et^2$, that is $n'\le n'_{max}$.
(iv) Expansion, and $\gcd(abF'',2abE'')=ab\gcd(F'',2E'')$. (v) $c_0=F/h\le c_{hi}$ and
$c_0>s^2jn^2/(2abet^2)$. Four lower bounds for $n$: $n\ge a$, $n>t^2m/s^2\ge t^2b/s^2$, $n^2\ge t^2e^2/j$ (from
$t^2(n-m)^2\le jn^2$ and $n-m\ge e$), and $n'\ge be/D_0$ (C1 and C2' together give
$e\le n'(b_2-aa_2(t-\sigma-1)/(tb))=n'D_0/b$). Inserting each gives $c_0>s^2ja/(2bet^2)$,
$c_0>jt^2b/(2aes^2)$, $c_0>s^2e/(2ab)$, $c_0>s^2jabe/(2t^2D_0^2)$, and P1 (P2, P3, P4) would force $c_0>c_{hi}$. QED

**Lemma 5.4 (the triangle).** If $n'_{max}D_0\ge be$, the set $D$ of C1, C2', C3 is the triangle $V_0V_1V_2$, and the
rows of section 2 visit every point of $L_e\cap D$.

*Proof.* For fixed $n'$, C1 and C2' say $(t-\sigma-1)an'/(tb)\le m'\le(b_2n'-e)/a_2$, non-empty iff $n'\ge be/D_0$
(the computation of Lemma 5.3(v)), with the single point $V_0$ at equality. Both bounds are affine in $n'$, so C1 and
C2' bound a wedge with apex $V_0$ opening towards larger $n'$, and C3 cuts it into the triangle $V_0V_1V_2$. Any basis
writes every lattice point uniquely as $iv_d+kv_i$. $k(P)$ is linear, so on the convex triangle it lies between its
values at the vertices, and every lattice point of $D$ has $k$ in the row range. For fixed $k$, the point lies in $D$
iff the three integer inequalities $\alpha_ri\le\beta_r$ hold, solved exactly. The triangle is bounded, so a row with
a solution has a lower and an upper bound. QED

**Lemma 5.5 (soundness of side 2).** Every triple emitted by side 2 is a pair of $c$ in the window.

*Proof.* The accepted $(m,n)$ are coprime, $m\ge1$, $m<n$ (C2' gives $t^2m<s^2n$), $E>0$ and $Q=abQ''\le0$. By the
converse of Lemma 5.1 the point is on the conic with $0\le v<u<c$, and the conic gives
$(c^2-u^2)/(c^2-v^2)=(s/t)^2$, so the kernels agree by Lemma 1.2. Parity and window are tested before emission. QED

## 6. The theorem

**Theorem 6.1.** For every window $1\le c_{lo}\le c_{hi}$, every $K_0\ge1$ and every $c$ in the window, the set of
$(u,v)$ emitted for $c$ by the two sides together equals $P(c)$. Neither side emits a pair twice.

*Proof.* Soundness: side 1 by Corollary 3.2 (two entries of one bucket have the same kernel, and parity is tested),
side 2 by Lemma 5.5. Completeness: let $(u,v)\in P(c)$ with kernel $K$. If $K<K_0$, the $K$ pass runs, both $u$ and $v$
enter the bucket of $c$ (Corollary 3.2), and $(c,u,v)$ is emitted. If $K\ge K_0$, Lemmas 4.1 and 4.2 give coprime
$s<t\le T$, so the conic is visited. Lemma 5.1 gives $(m,n,\lambda)$, Lemma 5.3 its class $(a,b,e)$, which the divisor
loops reach and P1 to P4 do not skip, CLASS does not stop early, $(m',n')\in L_e\cap D$ is visited (Lemma 5.4), all
tests pass, $c_0=F/h$, $\lambda$ is in the $\lambda$ loop, which recomputes $p=c-u$ and $q=c-v$, and
$k'\ge K\ge K_0$, so $(c,u,v)$ is emitted. No duplicates: side 1 by Corollary 3.2, side 2 by the bijection of Lemma 5.1.
QED

Edge cases, each inside the proof: $s$ or $t$ even (no case split, the factor 2 sits in $h$), $v=0$ ($Q=0$, and the
entry $u=0$ with $K=1$, $k_1=k_2=1$, $m=n$ on side 1), $\gcd(c,u,v)>1$ ($\lambda>1$ or $G>1$ on side 2, $d>1$ or
non-coprime $m,n$ on side 1), $K_0=1$ (side 1 empty), $K_0>c_{hi}^2$ (side 2 empty).

A pair with $K<K_0\le k'$ is emitted by both sides here. Rule u of [`RULES.md`](RULES.md) removes that overlap, so
the engine emits every pair exactly once.
