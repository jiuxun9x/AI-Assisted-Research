Computational certificate for the bidisc Bohr radius

Run from this directory with a recent Python 3 and Node.js:

    bash replay.sh logs

This checks the rational witness and parameter enclosures, the interpolation
constants, and the coverage using the included endpoint records.

For a full recomputation of the 47 endpoint records, run:

    bash replay.sh full

The full mode also needs a C++17 compiler on a little-endian system with IEEE
binary64 doubles. CXX selects the compiler (for example, CXX=clang++ or
CXX=g++). The computation checks all 36 intervals. The recorded maximum
upper bound is 998384994616 / 10^12.
