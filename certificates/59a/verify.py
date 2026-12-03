"""Replay the fixed 59a certificates using exact Python standard-library arithmetic."""

import argparse
import json
from fractions import Fraction
from math import isqrt
from pathlib import Path


CERTIFICATE = Path(__file__).with_name("certificate.json")


def reject_unquoted_number(value):
    raise ValueError(f"Use an exact integer or rational string in the certificate: {value}")


def load_certificate(path):
    certificate = json.loads(
        path.read_text(encoding="utf-8"),
        parse_float=reject_unquoted_number,
        parse_constant=reject_unquoted_number,
    )
    if certificate["schema"] != "bidisc-bohr-59a-v1":
        raise ValueError("Unsupported certificate schema")
    return certificate


def ceiling(numerator, denominator):
    return (numerator + denominator - 1) // denominator


def nonnegative_integer(data, field):
    value = data[field]
    if type(value) is not int or value < 0:
        raise ValueError(f"{field} must be a nonnegative integer")
    return value


def verify_upper(data):
    radius = Fraction(data["radius"])
    t = Fraction(data["parameter"])
    cayley_scale = int(data["cayley_scale"])
    total_degree = nonnegative_integer(data, "total_degree")
    rounding_digits = nonnegative_integer(data, "rounding_digits")
    if not (0 < radius < 1 and 0 <= t <= 1 and cayley_scale > 0):
        raise ValueError("Schur witness parameters are outside the allowed ranges")

    scale = 10**rounding_digits
    u, v = t.numerator, t.denominator
    m, c, s = v**2 + u**2, v**2 - u**2, 2 * u * v
    # The denominator is constant + linear * (z + w) + corner * z * w.
    constant, corner = m * (cayley_scale + 1), m * (cayley_scale - 1)
    diagonal_factor = constant * corner
    linear_real, linear_imag = -cayley_scale * c, s
    numerator = {
        (0, 0): (corner, 0),
        (1, 0): (linear_real, -s),
        (0, 1): (linear_real, -s),
        (1, 1): (constant, 0),
    }
    # A degree d Taylor coefficient is stored over the denominator constant**(d+1).
    coefficients = {}
    zero = (0, 0)
    majorant = 0
    for degree in range(total_degree + 1):
        power = constant**degree
        multiplier_squared = (scale * radius.numerator**degree) ** 2
        divisor = power * constant * radius.denominator**degree
        for j in range(degree + 1):
            k = degree - j
            left_real, left_imag = coefficients.get((j - 1, k), zero)
            below_real, below_imag = coefficients.get((j, k - 1), zero)
            diagonal_real, diagonal_imag = coefficients.get((j - 1, k - 1), zero)
            adj_real, adj_imag = left_real + below_real, left_imag + below_imag
            num_real, num_imag = numerator.get((j, k), zero)
            real = (
                power * num_real - linear_real * adj_real + linear_imag * adj_imag
                - diagonal_factor * diagonal_real
            )
            imag = (
                power * num_imag - linear_real * adj_imag - linear_imag * adj_real
                - diagonal_factor * diagonal_imag
            )
            coefficients[j, k] = real, imag
            radicand = (real**2 + imag**2) * multiplier_squared
            majorant += isqrt(radicand) // divisor

    excess = majorant - scale
    if excess <= 0 or excess != int(data["majorant_excess_floor"]):
        raise ArithmeticError(f"Unexpected finite excess {excess}/10^{rounding_digits}")
    count = len(coefficients)
    if count != data["coefficient_count"]:
        raise ArithmeticError(f"Unexpected coefficient count {count}")
    print(f"PASS upper: K_2 < {data['radius']}")
    print(f"{count} coefficients; finite majorant >= 1 + {excess}/10^{rounding_digits}")


def scalar_allowances(radius, total_degree):
    """Return the curvature bound and the tail bound for B_r(t)."""
    curvature = 16 * radius * (1 + 2 * radius) / (1 - radius)**4
    tail = (
        2 * radius**(total_degree + 1) * ((total_degree + 2) - (total_degree + 1) * radius)
        / (1 - radius)**2
    )
    return curvature, tail


def endpoint_bound(t, radius, total_degree, scale):
    """Bound the truncated majorant from above in units of 1/scale."""
    u, v = t.numerator, t.denominator
    m, c, s = v**2 + u**2, v**2 - u**2, 2 * u * v
    m_squared = m**2
    # A degree d coefficient of 1/D is stored over m**d.
    reciprocal = {(0, 0): 1}
    majorant = 0
    for degree in range(1, total_degree + 1):
        multiplier_squared = (scale * radius.numerator**degree) ** 2
        divisor = (m * radius.denominator) ** degree
        for j in range(degree + 1):
            k = degree - j
            adjacent = reciprocal.get((j - 1, k), 0) + reciprocal.get((j, k - 1), 0)
            corner = m_squared * reciprocal.get((j - 1, k - 1), 0)
            reciprocal[j, k] = c * adjacent - corner
            real, imag = c * adjacent - 2 * corner, s * adjacent
            radicand = (real**2 + imag**2) * multiplier_squared
            majorant += ceiling(isqrt(radicand) + 1, divisor)
    return majorant


def verify_scalar_lower(data):
    radius = Fraction(data["radius"])
    total_degree = nonnegative_integer(data, "total_degree")
    rounding_digits = nonnegative_integer(data, "rounding_digits")
    scale = 10**rounding_digits
    grid_denominator = 2**nonnegative_integer(data, "grid_power")
    points = data["breakpoints"]
    if not 0 < radius < 1:
        raise ValueError("The scalar radius must lie in (0, 1)")
    if (
        len(points) < 2 or any(type(point) is not int for point in points)
        or points[0] != 0 or points[-1] != grid_denominator
        or any(a >= b for a, b in zip(points, points[1:]))
    ):
        raise ValueError("The ordered dyadic endpoints must cover [0, 1]")

    curvature, tail = scalar_allowances(radius, total_degree)
    maximum_bound = Fraction(0)
    left_score = endpoint_bound(Fraction(0), radius, total_degree, scale)
    for a, b in zip(points, points[1:]):
        right_score = endpoint_bound(Fraction(b, grid_denominator), radius, total_degree, scale)
        length = Fraction(b - a, grid_denominator)
        upper = Fraction(max(left_score, right_score), scale) + curvature * length**2 / 8 + tail
        if upper >= 1:
            raise ArithmeticError(f"Could not certify interval [{a}, {b}]/{grid_denominator}")
        maximum_bound = max(maximum_bound, upper)
        left_score = right_score

    scaled = ceiling(maximum_bound.numerator * scale, maximum_bound.denominator)
    if scaled >= scale or scaled != int(data["majorant_cap_ceiling"]):
        raise ArithmeticError(f"Unexpected scalar cap {scaled}/10^{rounding_digits}")
    print(f"PASS scalar: R > {data['radius']}")
    print(f"{len(points) - 1} intervals; {len(points)} endpoints; max B_r(t) <= {scaled}/10^{rounding_digits}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, default=CERTIFICATE)
    parser.add_argument("--part", choices=("upper", "scalar", "all"), default="upper")
    args = parser.parse_args()
    try:
        certificate = load_certificate(args.certificate)
        if args.part in ("upper", "all"):
            verify_upper(certificate["upper"])
        if args.part in ("scalar", "all"):
            verify_scalar_lower(certificate["scalar_lower"])
    except (ArithmeticError, KeyError, OSError, TypeError, ValueError) as error:
        parser.exit(1, f"FAIL: {error}\n")


if __name__ == "__main__":
    main()
