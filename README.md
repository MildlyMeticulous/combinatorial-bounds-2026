# Constructive bounds for two finite codes

Explicit witnesses improve two published bounds. The verifier proves existence. Optimality and priority remain open.

| Quantity | Published benchmark | Bound proved here |
| --- | ---: | ---: |
| Maximum permutation code size $M(13,5)$ | ≥ 10,454,400 [1] | **≥ 10,834,560** |
| Minimum asymmetric covering size $D(10,3)$ | ≤ 31 [2] | **≤ 30** |

A separate exact calculation concerns loss of positive curvature in conjugate gradients under stochastic rounding.

## Reproduce

Run from the repository root with Python 3.10 or later. All checks use the standard library and work offline.

~~~sh
python3 verify_final.py
~~~

Exit status 0 means all three checks passed. The [verifier](verify_final.py) reconstructs the group, enumerates the covering and evaluates the rounding model with rational arithmetic.

## Permutation code

$M(n,d)$ is the largest cardinality of a subset of $S_n$ whose distinct members disagree in at least $d$ positions. The [witness](m13_5_permutation_code/m12_witness_114cosets.json) lists 114 representatives in zero-based image notation. Each represents a left coset $rG$, with $G=M_{12}$ fixing symbol 12.

The verifier generates $G$ from three permutations and counts 95,040 elements. Every nonidentity element moves at least eight points. Hamming distance is invariant under composition on either side, so

$$
\min_{g,h\in G} d_H(rg,sh)=\min_{k\in G} d_H(r^{-1}s,k).
$$

For each pair of representatives, the verifier counts agreements with every group element in parallel using integer bit masks. Among the 6,441 pairs, the minimum distances are 5 for 2,562 pairs, 6 for 3,694 and 7 for 185. Thus the cosets are disjoint and their union has minimum distance 5. Replacing the 110 cosets in the benchmark with 114 gives $114 \times 95{,}040 = 10{,}834{,}560$ permutations.

## Asymmetric covering

$D(n,R)$ is the minimum size of a binary code such that every length-$n$ word can be obtained from a codeword by changing at most $R$ ones to zeros. The [30 codewords](d10_3_asymmetric_covering/code_n10_R3_M30.txt) are given in decimal and ten-bit binary, most significant bit first. The verifier checks both representations and enumerates every allowed erasure pattern. All 1,024 words are covered, including 444 covered exactly once.

## Stochastic rounding in conjugate gradients

Take $x_0=0$ and right-hand side $p=(1,1)^T$, the first search direction. Set $u=2^{-f}$ for $f=7,10,23$ fraction bits (BF16, FP16, FP32 respectively) and $K=4/u$. Use

$$
A=\begin{pmatrix}K+1+3u/4 & -K \\ -K & K-1-u/4\end{pmatrix}.
$$

The leading entry and determinant are positive. The exact product is $Ap=(1+3u/4,-1-u/4)^T$, giving $p^TAp=u/2>0$. Only the stored components of $Ap$ undergo unbiased stochastic rounding to adjacent representable values. The matrix, product before storage and dot product use exact arithmetic.

With independent rounding, the computed denominator is zero with probability $6/16$ and negative with probability $1/16$. A CG implementation requiring positive curvature therefore fails its first check with probability $7/16$. Only the zero case makes division undefined.

A positive denominator requires both the first component to round to $1+u$ and the second to round to $-1$. Each event has probability $3/4$. Their intersection has probability at most $3/4$, attained by making the events coincide. Thus the minimum probability of nonpositive curvature over all couplings with these marginals is $1/4$. The [exact calculation](sr_cg_counterexample/rounding.py) checks both the independent distribution and an attaining coupling.

## References

1. S. Bereg, A. Levy and I. H. Sudborough. [*Constructing Permutation Arrays from Groups*, Table 1](https://arxiv.org/html/1511.04494v3#S4.T1). arXiv:1511.04494, 2015, revised 2016.
2. P. R. J. Östergård and E. Seuranen. [*Constructing Asymmetric Covering Codes by Tabu Search*](https://combinatorialpress.com/article/jcmcc/Volume%20051/vol-051-paper%2011.pdf). Journal of Combinatorial Mathematics and Combinatorial Computing **51** (2004), 165–173. [Seuranen’s code archive](https://www.esaseuranen.fi/papers/acc/), entry N10Q2R3_31.
