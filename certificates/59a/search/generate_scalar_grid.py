"""Regenerate the scalar grid by bisection. The verifier uses the saved grid."""

import argparse
import json
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify import CERTIFICATE, ceiling, endpoint_bound, load_certificate, scalar_allowances


def generate(data):
    r = Fraction(data["radius"])
    degree = data["total_degree"]
    scale = 10**data["rounding_digits"]
    curvature, tail = scalar_allowances(r, degree)

    @lru_cache(maxsize=None)
    def endpoint(t):
        return endpoint_bound(t, r, degree, scale)

    pending = [(Fraction(0), Fraction(1), 0)]
    breakpoints = set()
    max_depth = 0
    cap = Fraction(0)
    while pending:
        a, b, depth = pending.pop()
        upper = Fraction(max(endpoint(a), endpoint(b)), scale) + curvature * (b - a)**2 / 8 + tail
        if upper < 1:
            breakpoints.update((a, b))
            max_depth = max(max_depth, depth)
            cap = max(cap, upper)
            continue
        if depth == 64:
            raise ArithmeticError(f"Bisection did not certify [{a}, {b}]")
        middle = (a + b) / 2
        pending.extend([(a, middle, depth + 1), (middle, b, depth + 1)])

    return {
        "grid_power": max_depth,
        "breakpoints": [int(point * 2**max_depth) for point in sorted(breakpoints)],
        "majorant_cap_ceiling": str(ceiling(cap.numerator * scale, cap.denominator)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, default=CERTIFICATE)
    args = parser.parse_args()
    certificate = load_certificate(args.certificate)
    data = certificate["scalar_lower"]
    data.update(generate(data))
    print(json.dumps(certificate, indent=2))


if __name__ == "__main__":
    main()
