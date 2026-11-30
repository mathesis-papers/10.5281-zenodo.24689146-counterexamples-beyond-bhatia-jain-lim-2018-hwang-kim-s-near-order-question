# Counterexamples beyond Bhatia–Jain–Lim (2018)

Hwang and Kim's “open question” is the final unnumbered display in §6, page 17, of *Near-order relation of power means*, arXiv:2407.07438v1 (10 July 2024). The immediately preceding paragraph also suggests an entrywise-eigenvalue strengthening of weak log-majorization.

The note determines limits to the weak log-majorization theorem of Bhatia, Jain and Lim (arXiv:1803.03357v1, 9 March 2018, Theorem 1). Their theorem remains valid. Two positive definite 2×2 examples show that neither near order nor entrywise comparison can replace it universally:

- At equal weights, the near-order trace obstruction is strictly between 0.001205118538 and 0.001205118539, although both ordered eigenvalues of the log-Euclidean mean are smaller than those of the Wasserstein barycenter.
- At weights (3/4, 1/4), the second example satisfies λmin(W) < 107/100 < 2^(1/10) < λmin(L), answering the entrywise companion negatively.

Complete proofs also give a necessary-and-sufficient two-dimensional trace criterion when det L = 1, the commuting case with equality exactly for identical inputs, and counterexamples in every dimension and input count at least two. These are mathematical consequences rather than additional source problem identifiers.

The second example also rules out entrywise domination of Q_(1/2) by the Wasserstein mean, using Bhatia–Jain–Lim's formula (54). This stronger reading is not their Conjecture 1, which concerns weak majorization and remains outside the note's conclusions. Earlier Gan–Huang matrix examples for the metric geometric mean are credited separately from the algebraic log-Euclidean examples here.

## Contents and build

The source archive contains `note.tex`, this `README.md`, `metadata.json`, `verify.py`, and `verification.json`. The readable `note.pdf` accompanies it. The bibliography is embedded in the TeX source.

Use Tectonic 0.17.0:

```sh
tectonic note.tex
```

Alternatively run `pdflatex note.tex` twice. No BibTeX database or additional figures are required.

## Exact finite calculations

Python 3.10 or later, standard library only:

```sh
python3 verify.py > verification-recomputed.json
cmp verification.json verification-recomputed.json
```

The 34 checks cover polynomial identities, radical enclosures and rational sign comparisons for both examples. The variational characterization, trace criterion, spectral deductions, commuting equality and extensions have complete written proofs in the note.

The pinned Lean file is:

https://github.com/the-omega-institute/trureturing/blob/6974dba01daa1a25cc74b87a86c191e95fe2c681/D5/S3/Quantum/Matrix/HwangKimNearOrderRefutation.lean

Its declaration `D5.S3.Quantum.Matrix.HwangKimNearOrderRefutation.result` states the negation of the universal near-order assertion and uses the first, equal-weight example. The same file's `logEuclidean_witness`, `wasserstein_witness`, `trace_obstruction` and `witness_trace_test` establish the first example's mean formulas, trace implication and obstruction lower bound. The second example and the corollaries have the written proofs in the note and the indicated finite calculations.

## Creators and license

Haobo Ma — ChronoAI Pte Ltd, Singapore.

Wenlin Zhang — National University of Singapore; ChronoAI Pte Ltd, Singapore.

Creative Commons Attribution 4.0 International (CC BY 4.0), `cc-by-4.0`.
