# Why the search is complete

Status: the reduction (section 1) is elementary and is checked on every run (the engines test the conditions below
in exact integers). The enumeration theorem (section 2) and the pruning rules the engine adds are proved in full in
[`ENUMERATION.md`](ENUMERATION.md) and [`RULES.md`](RULES.md). That mathematics was checked line by line by an
independent AI referee (a separate Claude session). The implementation is gated against a brute force that shares no
code with it (equal pair sets for every $c \le 10^{5}$ and on windows near $10^{6}$ and $10^{7}$), and the $10^{7}$ run
reproduces the quadratic engine's pair count and solution set exactly.

## 1. Reduction to same-kernel pairs

Let $a,b,c,d,e$ be positive integers with $a^2+b^2+c^2=d^2+e^2$, $a^4+b^4+c^4=d^4+e^4$, $d<e$, and let $c$ be the
largest of $a,b,c$ with $a\le b$. Put $u=a+b$, $v=b-a$, so $0\le v<u$ and $u\equiv v \pmod 2$. Then

$$(e^2-d^2)^2 = 2(a^4+b^4+c^4)-(a^2+b^2+c^2)^2 = (c^2-u^2)(c^2-v^2).$$

The left side is positive and $c^2-v^2>0$, so $c>u$. Write $X=c^2-u^2<Y=c^2-v^2$ and $r=\sqrt{XY}$. Then
$e^2=(S+r)/2$ and $d^2=(S-r)/2$ with $S=a^2+b^2+c^2$, and $r<(X+Y)/2$ gives $e<c$: the largest term is $c$.
So every solution with largest term at most $N$ comes from a triple $(c,u,v)$ with $c\le N$, $0\le v<u<c$,
$u\equiv v\pmod 2$ and $XY$ a square, that is $X$ and $Y$ have the same squarefree kernel $K$ (a *pair* of $c$).
Both engines list all pairs and test whether $(S\pm r)/2$ are squares.

## 2. Listing all pairs in sub-quadratic time

Fix a threshold $K_0$ and put $T=\lfloor\sqrt{N^2/K_0}\rfloor$.

**Side 1, kernels $K<K_0$.** For squarefree $K$, the map $(\delta,k_1,m,n)\mapsto(A,B)=(\delta k_1m^2,\delta k_2n^2)$
with $k_1k_2=K$, $\delta$ squarefree and coprime to $K$, $m,n\ge1$, is a bijection onto the pairs of positive integers
with $AB=K\cdot\square$. Applied to $A=c-u$, $B=c+u$ it lists, for each $K$, every $u$ with kernel $K$ exactly once.
Two such $u$ of the same parity form a pair.

**Side 2, kernels $K\ge K_0$.** For a pair, $X/Y=(s/t)^2$ with coprime $1\le s<t$, and $X=s^2k'$, $Y=t^2k'$ with
$k'\ge K$. From $t^2K\le Y\le c^2\le N^2$ we get $t\le T$. On the conic $t^2(c^2-u^2)=s^2(c^2-v^2)$ put $p=c-u$,
$q=c-v$, $g=\gcd(p,q)$, $m=p/g$, $n=q/g$, $E=s^2n-t^2m$, $F=s^2n^2-t^2m^2$, $h=\gcd(F,2E)$. The integer points with
$0\le v<u<c$ correspond one to one to the triples $(m,n,\lambda)$ with coprime $1\le m<n$, $E>0$,
$s^2n^2-2t^2mn+t^2m^2\le0$ and $\lambda\ge1$, through $c=\lambda F/h$, $p=\lambda(2E/h)m$, $q=\lambda(2E/h)n$.
The content is exact:

$$\gcd(E,F)=\gcd(t^2,n)\cdot\gcd(s^2,m)\cdot\gcd(t^2-s^2,n-m),$$

with pairwise coprime factors and $h\in\{\gcd(E,F),2\gcd(E,F)\}$. So the points split into finitely many lattice
classes $(\gcd(t^2,n),\gcd(s^2,m),\gcd(t^2-s^2,n-m))$, and in each class the admissible $(m,n)$ are the lattice
points of an explicit triangle, listed exactly row by row in integer arithmetic. A point is a pair when, in addition,
$u\equiv v\pmod 2$, which side 2 tests on every point before it emits it.

**Theorem.** For every window $[c_{lo},c_{hi}]$ and every $K_0\ge1$, the pairs emitted by the two sides together are
exactly the pairs of every $c$ in the window, nothing missing and nothing false.

The engine gives each pair to exactly one side: side 2 keeps the points with $k'\ge K_0$ (all pairs of kernel
$K\ge K_0$ are among them, since $k'\ge K$), side 1 drops the pairs with $k'\ge K_0$. The rule depends on $K_0$ only,
so the emitted count equals the number of pairs, also when side 2 runs once over $[1,N]$ and side 1 on separate
windows of $c$, as in the campaign.

The engine adds bounds that skip empty classes and rows (each proved in [`RULES.md`](RULES.md)), evaluates the bounds
that can exceed 128 bits in exact multi-limb integers, checks the other 128-bit products of the per-conic, per-class
and per-row setup for overflow at run time, and keeps the per-candidate products below $2^{95}$ by the configuration
checks it makes at start.

## 3. Cost (not part of the proof)

The cost is not proved. A formal bound $N^{4/3+o(1)}$ (at $K_0=N^{2/3}$) holds only under two unproved assumptions on
side 2: that the average number of lattice classes per conic grows like a fixed power of $\log N$, and a bound on the
number of rows per class. Measured: the reference implementation of the enumeration without the pruning rules, at
$K_0=N$, grows like $N^{1.55}$ between $10^{3}$ and $10^{5}$, against $N^2$ for the quadratic engine. The engine's own
running times are those of its campaigns (README).
