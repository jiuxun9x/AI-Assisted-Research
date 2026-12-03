# Exact Value of the Bohr Radius of the Bidisc

双圆盘 Bohr 半径的精确值 · Bohr radius of the bidisk

**Tags** `complex-analysis` · `bohr-radius` · `bidisc` · `several-complex-variables` · `computer-assisted-proof`

This repository contains the preprint *An exact characterization of the Bohr radius of the bidisc* and its computational certificate. [MathDB problem statement](https://mathdb.com/p/392062/exact-value-of-the-bohr-radius-of-the-bidisc)

If the main theorem and its computational certificate hold, this manuscript determines the **exact Bohr radius of the unit bidisc**. It is the largest radius $r$ at which $\sum_{j,k\geq 0}|a_{jk}|r^{j+k}\leq 1$ for every holomorphic $f(z,w)=\sum_{j,k\geq 0}a_{jk}z^j w^k$ bounded by one on the unit bidisc. The paper characterizes that radius as the unique solution to $\max_{0\leq t\leq 1} B_r(t)=1$ for its explicit one-parameter family.

## Research Status and Disclaimer

This manuscript is primarily AI-generated. GPT-6.2 Astra developed the proof, GPT-6.2 Sol (max) organized the manuscript and computational certificate, and Gemini 4 Hydrogen (XHigh) polished the English. Rethlas-OSV reviewed the proof and supporting files with GPT-6.2 Sol (max).

The maintainer curates and publishes the material. The conclusions are tentative and await independent human review of their correctness, completeness, originality, and reliability. Critiques, corrections, and counterexamples are welcome.

## Files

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
