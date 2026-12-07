# Domino tilings of the Aztec triangle: a from-scratch recount

## The statement

P. Di Francesco, *Twenty vertex model and domino tilings of the Aztec triangle*,
Electron. J. Combin. 28(4) (2021), Paper 4.38, [arXiv:2102.02920](https://arxiv.org/abs/2102.02920),
Conjecture 1.4 (Conjecture 8.1 in Section 8.1):

> The total numbers Z<sub>n</sub><sup>20V</sup> = Z<sub>n</sub><sup>DT</sup> of configurations of the 20V DWBC3
> model on the quadrangle Q<sub>n</sub> and of domino tilings of the Aztec triangle T<sub>n</sub> read
>
> Z<sub>n</sub> = 2<sup>n(n−1)/2</sup> ∏<sub>i=0</sub><sup>n−1</sup> (4i+2)! / (n+2i+1)!  = 1, 4, 60, 3328, 678912, …

The equality Z<sub>n</sub><sup>20V</sup> = Z<sub>n</sub><sup>DT</sup> is proved in the same paper (Theorem 1.3), so the
conjecture is the product formula for the number of domino tilings of T<sub>n</sub>.

T<sub>n</sub> (Di Francesco, Figure 11; Byun and Ciucu, Section 1 and Figure 1) is the top half of the
Aztec diamond of order n−1 placed right-justified on top of the upper-left half of the 2n×2n
square cut along its diagonal by a zigzag with steps of length two, leaving the bottom-left unit
square above the cut. Row by row from the top,
with columns 0..2n−2:

* rows k = 1, …, n−1: 2k cells, columns n−k … n+k−1;
* then, for m = n−1 down to 0, two rows of 2m+1 cells, columns 0 … 2m.

For n = 5 the row widths are 2, 4, 6, 8, 9, 9, 7, 7, 5, 5, 3, 3, 1, 1 (70 cells), as in Figure 1 of
Byun and Ciucu. T<sub>n</sub> has 3n² − n cells.

## Status: proved, three times

1. C. Koutschan, C. Krattenthaler, M. J. Schlosser, *Determinant evaluations inspired by Di Francesco's
   determinant for twenty-vertex configurations*, J. Symbolic Comput. 127 (2025) 102352,
   [arXiv:2401.08481](https://arxiv.org/abs/2401.08481) (journal version). Theorem 4 (Section 4) proves Di
   Francesco's binomial determinant evaluation (their Conjecture 1, "Di Francesco [Conj. 8.1 + Th. 8.2]")
   with Zeilberger's holonomic Ansatz, a computer-algebra proof whose intermediate results are in
   electronic material accompanying the paper. Koutschan found it in June 2021 in answer to a challenge
   from Zeilberger, who announced it at the 9th Lattice Path conference. With Di Francesco's Theorems 8.2
   and 1.3 this gives the formula.
2. S. Corteel, F. Huang, C. Krattenthaler, *Domino tilings of generalized Aztec triangles*,
   [arXiv:2305.01774](https://arxiv.org/abs/2305.01774) (arXiv preprint; still cited as a preprint by Byun
   and Ciucu in 2025). Theorem 1.2 (= Theorem 4.1) gives
   product formulas for the number of domino tilings of generalized Aztec triangles; Remark 4.6 reduces it
   to Di Francesco's formula for T<sub>n</sub>, and Corollary 1.3 states the resulting count of 20V
   configurations (via Di Francesco's Theorem 1.3). One step of the proof uses Koutschan's
   `HolonomicFunctions` package (Section 5 and the Appendix).
3. S. H. Byun, M. Ciucu, *A short combinatorial proof of Di Francesco's conjecture on Aztec triangles*,
   [arXiv:2508.04545](https://arxiv.org/abs/2508.04545) (arXiv preprint). Sections 2–3 prove formula (1.1) for
   the number M(T<sub>n</sub>) of domino tilings without computer algebra: equation (2.14) shows that
   M(T<sub>n+1</sub>)/M(T<sub>n</sub>) equals the ratio given by the product formula, using Ciucu's
   cruciform result and a new Theorem 2.2, which is proved in Section 3.

Di Francesco reports that he checked the formula numerically up to n = 30 (Section 8.1).
Nothing in this repository is a new proof. It is an independent numerical check that anyone can
rerun.

## What `recount.py` does

`recount.py` uses only the Python standard library. It builds T<sub>n</sub> cell by cell, from the row
description above, and computes:

* **A.** the number of domino tilings by a row-by-row transfer count (exact integers), n = 1…11;
* **B.** |det K| for a Kasteleyn signing of the cell-adjacency graph of T<sub>n</sub> (horizontal
  adjacencies +1, the vertical adjacency in column c gets (−1)<sup>c</sup>), exact by fraction-free
  elimination, n = 1…16;
* **C.** Di Francesco's own Lindström–Gessel–Viennot determinant
  det<sub>0≤i,j≤n−1</sub> [v<sup>i</sup>u<sup>j</sup>] (1+u)/(1 − v − 4uv − u²v + u²v²) (his Theorem 1.2 = 3.4, with entries from the generating function of his Theorem 3.3; this is the transpose of his [u<sup>i</sup>v<sup>j</sup>] matrix, so the determinant is the same),
  n = 1…40;

and compares each with the product formula, stopping with an error on any mismatch. A and B do not use
any formula from the papers; C checks Di Francesco's determinant against the product formula.

Before that, a self-test runs A and B on regions with classical answers: 2×w rectangles (Fibonacci
numbers), the 3×4 and 3×3 rectangles, the 8×8 board (12,988,816), and Aztec diamonds of orders 1–6
(2<sup>k(k+1)/2</sup>); and A on the 12-cell ring left by removing the central 2×2 block of a 4×4 board (2 tilings).

## Result

All three counts equal the product formula for every n checked, and n = 1…5 give the published values
1, 4, 60, 3328, 678912. The full table is in [`results.md`](results.md), produced by

```sh
python3 recount.py > results.md
```

(about 20 seconds). The GitHub Actions workflow reruns it on every push and fails if the output
differs from `results.md` in any character.

## What is proved and what is only computed

* Proved (by the three papers above, not here): the formula for all n.
* Computed here: the tiling counts of T<sub>n</sub> for n ≤ 16 by two independent methods, and Di
  Francesco's determinant for n ≤ 40, all equal to the product formula.
* Not done here: a direct count of 20V configurations; their equality with domino tilings is
  Di Francesco's Theorem 1.3.

## License

MIT.
