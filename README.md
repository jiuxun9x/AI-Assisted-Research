# Exact Value of the Bohr Radius of the Bidisc

双圆盘 Bohr 半径的精确值 · Bohr radius of the bidisk

**Tags** `complex-analysis` · `bohr-radius` · `bidisc` · `several-complex-variables` · `computer-assisted-proof`

This repository contains the preprint *An exact characterization of the Bohr radius of the bidisc* and its computational certificate. [MathDB problem statement](https://mathdb.com/p/392062/exact-value-of-the-bohr-radius-of-the-bidisc)

If the main theorem and its computational certificate hold, this manuscript determines the **exact Bohr radius of the unit bidisc**. It is the largest radius $r$ at which $\sum_{j,k\geq 0}|a_{jk}|r^{j+k}\leq 1$ for every holomorphic $f(z,w)=\sum_{j,k\geq 0}a_{jk}z^j w^k$ bounded by one on the unit bidisc. The paper characterizes that radius as the unique solution to $\max_{0\leq t\leq 1} B_r(t)=1$ for its explicit one-parameter family.

## Research Status and Disclaimer

This manuscript is primarily AI-generated. GPT-6.2 Astra developed the proof, GPT-6.2 Sol (max) organized the manuscript and computational certificate, and Gemini 4 Hydrogen (XHigh) polished the English. Rethlas-OSV reviewed the proof and supporting files with GPT-6.2 Sol (max). OpenAI Codex prepared the finite numerical witness, exact replay, and 59a submission materials.

The maintainer curates and publishes the material. The conclusions are tentative and await independent human review of their correctness, completeness, originality, and reliability. Critiques, corrections, and counterexamples are welcome.

## Reproduce the 59a certificate

The finite certificate proves $K_2<0.3028252794909875948219$. The optional
scalar check gives $0.3028252794909875948218<R$ for the root in Theorem 1.1.
Using the lower endpoint for $K_2$ requires the theorem and its separate
computational certificate.

Run the upper-bound check from the repository root with Python 3.8 or later.
It uses only the standard library.

~~~sh
python3 -I -O certificates/59a/verify.py
~~~

~~~text
PASS upper: K_2 < 0.3028252794909875948219
1431 coefficients; finite majorant >= 1 + 69363932872400/10^65
~~~

The upper check took about five seconds on an Apple silicon Mac. Add
`--part all` to verify the scalar grid as well, which took about two minutes.
The verifier reads a fixed JSON certificate, and the optional bisection
generator lives under `certificates/59a/search/`. The certificate notes give
the proof and expected output for both checks. [Certificate and replay instructions](certificates/59a/README.md)

The SHA-256 manifest covers the certificate, verifier, and generator. Check it
with `cd certificates/59a && shasum -a 256 -c SHA256SUMS`. [Versioned archive](https://github.com/jiuxun9x/exact-value-of-the-bohr-radius-of-the-bidisc/releases/tag/v1.0.0)

## Files

- [Manuscript PDF](exact-value-of-the-bohr-radius-of-the-bidisc.pdf)
- [LaTeX source](exact-value-of-the-bohr-radius-of-the-bidisc.tex)
- [Exact 59a witness and scalar grid](certificates/59a/certificate.json)
- [Computational certificate and replay instructions](anc/README.txt)
- [Description of the computations](anc/COMPUTATION.md)
- [Full replay transcript](anc/replay-full.txt)

Run `latexmk -pdf exact-value-of-the-bohr-radius-of-the-bidisc.tex` here to compile the manuscript.

The main theorem's original endpoint certificate is in `anc/`. Run
`bash anc/replay.sh logs` with Python 3 and Node.js to replay the rational
checks and verify interval bounds from the stored records. Run
`CXX=clang++ bash anc/replay.sh full` to recompute those records with a
C++17 compiler on a little-endian IEEE binary64 system. The full calculation
uses the manuscript's explicit roundoff allowance. Both modes report
`47 endpoint records, 36 intervals, maximum cap 998384994616/10^12`.
