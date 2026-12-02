# An exact characterization of the Bohr radius of the bidisc

If the main theorem holds, it determines the largest radius at which
the weighted sum of the absolute Taylor coefficients is at most one
for every holomorphic function bounded by one on the unit bidisc.

- [Manuscript PDF](bohr-arxiv.pdf)
- [LaTeX source](bohr-arxiv.tex)
- [Computational certificate and replay instructions](anc/README.txt)
- [Description of the computations](anc/COMPUTATION.md)
- [Full replay transcript](anc/replay-full.txt)

Run `latexmk -pdf bohr-arxiv.tex` here to compile the manuscript. In
`anc/`, `bash replay.sh logs` reruns the rational checks and verifies
the interval bounds using the supplied endpoint records.
`bash replay.sh full` recomputes the endpoint records as well.
The recorded full replay covers 47 endpoints and 36 intervals.
