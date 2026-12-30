# C++ program and verification of a(15) using Burnside's lemma and dynamic programming

The idea for this project came from **Pietro Tiaraju Giavarina dos Santos**. The algorithm was developed with help from **GPT 6.3 Pro**.

This repository gives an exact C++17 count of finite linear spaces on up to 15 points, with the fixed counts for every permutation cycle type and Python checks.

**Candidate for [OEIS A001200](https://oeis.org/A001200) at 15 points**  
`a(15) = 11511998688609388`

The reference values used here end at 14 for A001200 and 10 for [A056642](https://oeis.org/A056642). All those values agree. A full independent enumeration at 15 points is still pending.

[Source](A001200.cpp) · [Explicação em português (PDF)](A001200.pdf) · [Full reproduction notes](reproduction.txt) · [Cycle counts](cycles.csv) · [Verification log](checks.txt)

## Results

| Points | Unlabeled spaces | Labeled spaces | Cycle types |
|---:|---:|---:|---:|
| 11 | 232929 | 8666190123746 | 56 |
| 12 | 28872973 | 13695169681145383 | 77 |
| 13 | 8764098353 | 54512038382322475838 | 101 |
| 14 | 6410233820202 | 558752920157820508704013 | 135 |
| 15 | 11511998688609388 | 15053602793717472361690155170 | 176 |

The two plain-text tables [b-A001200.txt](b-A001200.txt) and [b-A056642.txt](b-A056642.txt) include the proposed extensions.

## How the count works

In a finite linear space, each pair of points belongs to exactly one line. A line is a clique in the complete graph on the points. A two-point line is an edge. Thus a labeled space is an edge partition of the complete graph into cliques of order at least two.

### Counting labeled completions

Let $F(G)$ count clique partitions of the edges of a labeled graph $G$. If $G$ has no edges then $F(G)=1$. Choose a vertex $v$ of minimum degree. Let $\mathcal P_v(G)$ consist of all partitions of its neighborhood into blocks that induce cliques. Singletons are allowed.

$$
F(G)=\sum_{\pi\in\mathcal P_v(G)}
F\left((G-v)-\bigcup_{B\in\pi} E(K_B)\right).
$$

The lines through $v$ give one such partition when $v$ is removed. Conversely, given a partition and a completion of the remaining graph, adjoin $v$ to each block to recover the lines through it. These two operations are inverse. The solver caches the counts of the residual graphs by canonical adjacency matrices, preserving the multiplicities of the choices that lead to each graph.

At the root, two partitions of the same block sizes leave isomorphic graphs. For $m_j$ blocks of size $j$, the number of partitions in that group is

$$
\frac{(n-1)!}{\prod_{j\geq 1}(j!)^{m_j}m_j!}.
$$

For 15 points this replaces the 190,899,322 partitions of the other 14 points by 135 weighted cases.

### Removing labels

Let $\mathrm{Fix}(\lambda)$ be the number of labeled spaces invariant under one permutation of cycle type $\lambda$. Write $m_j$ for the number of cycles of length $j$. Burnside's lemma gives

$$
a(n)=\frac{1}{n!}\sum_{\lambda\vdash n}
\frac{n!}{z_\lambda}\,\mathrm{Fix}(\lambda),
\qquad z_\lambda=\prod_{j\geq 1} j^{m_j}m_j!.
$$

The identity contributes $F(K_n)$. For a nonidentity permutation, the lines must occur in complete orbits. A line orbit that uses any pair twice cannot occur.

A line containing two fixed points must be preserved setwise, since its image contains the same pair. Its moving points therefore form a union of whole cycles. Two distinct such lines cannot share a nontrivial cycle, which contains at least two points.

The program first chooses the mixed lines containing at least two fixed points. The rest separates into two independent counts. The remaining fixed-point edges use $F$ again. On the moving points, the solver chooses the first available orbit of pairs and covers it either by two-point lines or by a compatible orbit of longer lines. Remaining pairs with one moving and one fixed endpoint become two-point lines when no longer line can cover them. Different line orbits may cover identical sets of pair orbits, so the algorithm retains their multiplicities.

### Example with five points

The five block-size profiles of four neighbors contribute $1\cdot6+6\cdot3+3\cdot1+4\cdot1+1\cdot1=32$ labeled spaces.

| Cycle type | Class size | Fixed spaces | Contribution |
|---|---:|---:|---:|
| 1⁵ | 1 | 32 | 32 |
| 1³ 2 | 10 | 12 | 120 |
| 1 2² | 15 | 8 | 120 |
| 2 3 | 20 | 3 | 60 |
| 1² 3 | 20 | 5 | 100 |
| 1 4 | 30 | 4 | 120 |
| 5 | 24 | 2 | 48 |

The weighted sum is 600, giving $a(5)=600/120=5$.

## Verifying the 15-point result

| Quantity | Value |
|---|---:|
| Identity contribution | 15053602793717472361690155170 |
| Weighted sum for the other 175 types | 342815826637890076628830 |
| Total | 15053945609544110251766784000 |
| Divisor, 15! | 1307674368000 |
| Quotient | **11511998688609388** |
| Remainder | 0 |

The [verification script](verify.py) recomputes the class sizes and the Burnside sums in arbitrary-precision arithmetic. It checks cyclic periods, integrality for Young subgroups, and nonnegative integral multiplicities of irreducible characters. At 15 points the tests cover 545 proper periods, 176 Young subgroup types and 176 irreducible characters.

The [independent Python implementation](small.py) uses a direct exact cover of pairs by line orbits. It agrees on every cycle type through nine points. At 14 points both C++ pivot rules gave identical counts for all 135 classes. They share code. For 15 points the identity and nonidentity terms were computed separately. The checks on the supplied counts do not establish an independent 15-point enumeration.

## Reproduction

With Python 3.9 or newer, check the supplied data using only the standard library.

```sh
python3 verify.py cycles.csv
python3 small.py cycles.csv 9
```

To regenerate the table from scratch, use GCC with support for unsigned 128-bit integers.

```sh
g++ -O3 -march=native -std=c++17 A001200.cpp -o linear
./linear 15 --all --cycles 2> my-cycles.csv
python3 verify.py my-cycles.csv
cmp cycles.csv my-cycles.csv
```

For one term, run `./linear 14`. To repeat the alternative pivot check, run `./linear 14 --alternate --cycles 2> alternate.csv`. The [complete run notes](reproduction.txt) include command-line options, the output format, integer bounds, measured times, graph counts, and assumptions.

## References

- [OEIS A001200, unlabeled linear geometries](https://oeis.org/A001200)
- [OEIS A056642, labeled linear spaces](https://oeis.org/A056642)
- [Matej Veselovac, independent enumeration for 13 and 14 points](https://github.com/vepirson/A001200) and [run parameters](https://github.com/vepirson/A001200/blob/main/certificate/run_parameters.json)
