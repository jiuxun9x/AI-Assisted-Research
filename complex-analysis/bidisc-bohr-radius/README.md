# Exact Value of the Bohr Radius of the Bidisc

双圆盘 Bohr 半径的精确值 · Bohr radius of the bidisk

**Tags** `complex-analysis` · `bohr-radius` · `bidisc` · `several-complex-variables` · `computer-assisted-proof`

This archive contains the preprint *An exact characterization of the Bohr radius of the bidisc* and its computational certificate. [MathDB problem statement](https://mathdb.com/p/392062/exact-value-of-the-bohr-radius-of-the-bidisc)

If the main theorem holds, it determines the largest radius at which
the weighted sum of the absolute Taylor coefficients is at most one
for every holomorphic function bounded by one on the unit bidisc.

- [Manuscript PDF](exact-value-of-the-bohr-radius-of-the-bidisc.pdf)
- [LaTeX source](exact-value-of-the-bohr-radius-of-the-bidisc.tex)
- [Computational certificate and replay instructions](anc/README.txt)
- [Description of the computations](anc/COMPUTATION.md)
- [Full replay transcript](anc/replay-full.txt)

Run `latexmk -pdf exact-value-of-the-bohr-radius-of-the-bidisc.tex` here to compile the manuscript. In
`anc/`, `bash replay.sh logs` reruns the rational checks and verifies
the interval bounds using the supplied endpoint records.
`bash replay.sh full` recomputes the endpoint records as well.
The recorded full replay covers 47 endpoints and 36 intervals.
