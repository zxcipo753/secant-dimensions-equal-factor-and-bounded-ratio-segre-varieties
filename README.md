# Secant Dimensions of Equal-Factor and Bounded-Ratio Complex Segre Varieties

**Peiwei Wu** and **Qian Peng** · December 31, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

## Results

The entries of a format are vector dimensions. For the complex Segre product
$Z=\prod_{i=1}^t\mathbb P^{a_i-1}$, put $N=\prod_i a_i$ and
$e=1+\sum_i(a_i-1)$. The expected projective dimension at order $s$ is
$\min(N,se)-1$. Throughout, $t\ge3$, $a_i\ge2$ and $s\ge1$.

Theorem A answers [Question 6.4 of Abo, Ottaviani and Peterson](https://arxiv.org/pdf/math/0607191#page=28).
For equal factors the only defects occur for $(3,3,3)$ at order four and
$(2,2,2,2)$ at order three. Each defect is one.
In companion work on multipartite separable states
([Peng and Wu, Zenodo 25790025 / v1.1.0](https://doi.org/10.5281/zenodo.25790025)),
complexification of doubled formats already covers every format of at least four
factors with even multiplicities (including even $t\ge4$ equal powers and
$(2,2,b,b)$); the proofs here are independent and supply the uniform completion
for odd $t\ge5$, $a\ge3$, alongside the general unequal-factor ranges below.
For $(3,b,b+1)$ and $(3,b,b+2)$, earlier public Lean 4 contributions by
mattdorman (PR #13485 and PR #110046) establish the filling orders (and, with
AOP Proposition 3.11(i), the even-$b$ lower orders); Sections 9–10 give direct
analytic proofs settling both parities uniformly, including the odd-$b$ lower
orders.

The unequal ranges in Theorem A hold at every order.

- Every $(a,a,a+1)$ with $a\ge2$ is nondefective.
- For $(3,b,d)$ with $3\le b\le d\le b+2$, each exceptional order has defect one.
  The only exceptions are $(3,4,4)$ at order five and $(3,2j+1,2j+1)$ at order $3j+1$
  for $j\ge1$.
- With $a=\min_i a_i$, every format with $\max_i a_i\le2a$ and $a\ge25$
  is nondefective. For any integer $L\ge2$, the same holds if
  $\max_i a_i\le La$ and $a\ge1000(L+2)^2$.
- Suppose all dimensions are at least three and $a\le b\le d$ are the three
  largest. Nondefectivity holds if $a\ge200$ and $d-b\le a-64$, or if $a\ge72$
  and $d\le2a$. In either range with $a\ge200$ one may also append any $r\ge2$
  binary factors.
- Section 1 gives the dimension formula through the unbalanced boundary and
  records the balanced exceptions, including $(2,2,b,b)$ at order $2b-1$
  for $b\ge2$.

**Question 6.6 remains open.** For $(3,2g,3g)$ with $g\ge10$, both orders
bracketing $18g^2/(5g+1)$ lie in the balanced range. At either order $s$,
the reduction in Section 10 leaves $s-3g$ extra points. The number of
conditions coupling different coordinate pairs per original point grows
linearly with $g$. Section 11 explains why the single-star argument does
not determine their joint rank. The actual defect is undetermined by this test.

## Reproducing the finite calculations

From the directory containing `verify.py`, run the following with Python 3.9
or later and assertions enabled. The program uses only the standard library.
All weights and coordinate seeds are in the file.

```sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
```

A successful run exits with code 0 and prints `PASS for the stated finite checks only`.

| Calculation | Scope |
| --- | --- |
| Ordinary tangent matrices | 30 rank checks, repeated with scalar elimination |
| Integer inequalities for $25\le a<96$ and $a\le b\le d\le2a$ | 149,170 triples and 293,573 critical orders, including 7,720 orders using a separate allocation |
| Equal and adjacent triples below 25 | 10 additional orders by integer inequalities |
| Cyclic certificates | 48 formats, 95 critical orders and 974 character spaces |
| Consistency tests | Examples in the analytic ranges, failed sufficient tests and binary adjacency counts |

The triple $(29,29,29)$ is counted only in the cyclic row. A critical quotient
that is an integer contributes one order. The cyclic tests use one common
list of ordinary points across the character spaces. Nonzero minors modulo
31 prove complex lower bounds. Exceptional upper bounds, the geometric
arguments, unbounded ranges and the conic degeneration are justified in
the manuscript.

## Source files and release builds

The manuscript source is `main.tex`, with its bibliography included. The
verification program can be run independently of any document build.
`CITATION.cff` describes the software and `.zenodo.json` describes the preprint.
The repository identifier is
`zxcipo753/secant-dimensions-equal-factor-and-bounded-ratio-segre-varieties`.

The SHA-256 values below cover the four source and metadata files in this
snapshot. They can be checked with `shasum -a 256 main.tex verify.py CITATION.cff .zenodo.json`.

```text
268ff3f1303614c10c540a936ace6d0fdf24158a881d1aeefb23344606f29bed  main.tex
4cf46b68911feaad720439613d025bc8fd3939fb8d764157e62ab3439a8b3e7c  verify.py
8e7b739b9772431a94d35f143106196a0996ca35d7dca9ac0cc4cf084ff71947  CITATION.cff
dfa4081685665494628321738db927d4c016240c1c5905d8032127e155a6c724  .zenodo.json
```

The source tree contains no compiled PDF. A release PDF is built separately
from `main.tex`. Its checksum and the checksum of any release archive must be
computed on those exact files. Compiler versions, fonts and embedded dates
can change the bytes of a rebuilt PDF.

Licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
