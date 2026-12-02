"""Rational checks for the radius witness and the active-space bounds."""

from fractions import Fraction as Q
from math import isqrt
import json
from pathlib import Path


SCALE = 10**14
RADIUS = Q('0.3028253')
TRACE_LIMIT = Q(10, 107)
A0 = Q('2.73876')
A1 = Q('6.6044')
ELL_MIN = Q('0.9864')
F_MIN = Q('0.32')


def square_root_floor(value):
    integer = value.numerator * SCALE**2 // value.denominator
    return Q(isqrt(integer), SCALE)


def square_root_ceiling(value):
    return square_root_floor(value) + Q(1, SCALE)


def cosine(t):
    return (1 - t*t) / (1 + t*t)


def check_radius():
    t = Q(3559, 10000)
    denominator = t.denominator**2 + t.numerator**2
    c_num = t.denominator**2 - t.numerator**2
    s_num = 2*t.numerator*t.denominator
    reciprocal = {(0, 0): 1}
    score = Q(0)
    lower_bounds = []
    for d in range(1, 16):
        lower = 0
        for j in range(d + 1):
            k = d - j
            edge = reciprocal.get((j-1, k), 0) + reciprocal.get((j, k-1), 0)
            corner = denominator**2 * reciprocal.get((j-1, k-1), 0)
            reciprocal[j, k] = c_num*edge - corner
            real = c_num*edge - 2*corner
            imag = s_num*edge
            lower += isqrt(10**20*(real*real + imag*imag)) // denominator**d
        score += Q(lower, 10**10) * RADIUS**d
        lower_bounds.append(lower)
    assert score > Q('1.00000006')
    return lower_bounds


def check_thresholds():
    q = [Q(10, 3), Q(4), ]
    q.extend(2*square_root_ceiling(Q(d)) for d in range(5, 16))
    tail = sum(bound*RADIUS**d for d, bound in enumerate(q, 3))
    tail += 2*RADIUS**16*(16 - 15*RADIUS) / (1 - RADIUS)**2
    assert 2*RADIUS + A0*RADIUS**2 + tail < 1
    assert A1*RADIUS < 2
    assert (A0 + A1*(1 - ELL_MIN))**2 > 8
    assert 4*(1 + 4*F_MIN*(1 - F_MIN)) < A0**2
    assert A1 > 4


def defect_bounds(ell_lo, ell_hi, f_lo, f_hi):
    h = (A0 + A1*(1 - ell_hi)) / 2
    imbalance = max(0, 2*ell_lo*(1 - f_hi) - 1)
    chi = 1 - imbalance**2
    if h*h >= 1 + chi:
        return None

    p = 1 - square_root_floor(h*h - 1)
    norm_lo = square_root_floor(1 + chi)
    norm_hi = square_root_ceiling(1 + chi)
    if h*(norm_lo + imbalance) >= 2 and norm_lo > imbalance:
        p = min(p, 2*(norm_hi - h)/(norm_lo - imbalance))

    deficit = 1 - ell_lo
    w = deficit / (ell_lo*f_lo + deficit/2)
    sigma = p + w - p*w/2 + 2*square_root_ceiling(p*w*(1-p/4)*(1-w/4))
    assert 0 <= p < 1 and 0 <= w < 1 and 2 - sigma - p > 0
    shift = 2*(w + square_root_ceiling(p*(2-p)*w*(2-w))) / (2-sigma-p)

    level = h - p
    assert level > 1
    if level*level >= 1 + chi:
        return None
    gap = square_root_ceiling(chi*(1 + chi - level*level))
    lo = (level - gap)/(1 + chi) - shift
    hi = (level + gap)/(1 + chi) + shift
    return sigma, lo, hi


def check_geometry(bounds):
    regions = [
        (cosine(Q(a, 1000)), cosine(Q(b, 1000)), Q(u, 1000), Q(v, 1000))
        for a, b, u, v, *_ in bounds
    ]
    c_min, c_max = regions[-1][1], regions[0][0]
    pending = [(ELL_MIN, Q(1), F_MIN, Q(1, 2), 0)]
    accepted = discarded = deepest = 0
    max_sigma = Q(0)
    while pending:
        ell_lo, ell_hi, f_lo, f_hi, depth = pending.pop()
        deepest = max(deepest, depth)
        enclosure = defect_bounds(ell_lo, ell_hi, f_lo, f_hi)
        if enclosure is None:
            discarded += 1
            continue
        sigma, c_lo, c_hi = enclosure
        cap_ok = sigma <= TRACE_LIMIT and c_min <= c_lo <= c_hi <= c_max
        if cap_ok:
            balance_error = square_root_ceiling(sigma*(1-ell_lo**2)/(2-sigma))
            u_num = 1 - 2*f_lo + balance_error
            v_num = 2*(1 - ell_lo) / (1-sigma/2)
            for c_upper, c_lower, u_limit, v_limit in regions:
                left = max(c_lo, c_lower)
                right = min(c_hi, c_upper)
                if left <= right and (
                    u_num > u_limit*left or v_num > v_limit**2*(1-right**2)
                ):
                    cap_ok = False
                    break
        if cap_ok:
            accepted += 1
            max_sigma = max(max_sigma, sigma)
            continue

        assert depth < 30, (ell_lo, ell_hi, f_lo, f_hi, enclosure)
        if depth % 2 == 0:
            middle = (ell_lo + ell_hi) / 2
            pending.extend([
                (ell_lo, middle, f_lo, f_hi, depth+1),
                (middle, ell_hi, f_lo, f_hi, depth+1),
            ])
        else:
            middle = (f_lo + f_hi) / 2
            pending.extend([
                (ell_lo, ell_hi, f_lo, middle, depth+1),
                (ell_lo, ell_hi, middle, f_hi, depth+1),
            ])
    sigma_scaled = -((-max_sigma.numerator*SCALE)//max_sigma.denominator)
    return {
        'accepted': accepted,
        'discarded': discarded,
        'depth': deepest,
        'sigma_upper_scaled': sigma_scaled,
        'scale': SCALE,
    }


if __name__ == '__main__':
    config = json.loads(Path('rankstar-scope.json').read_text())
    assert config[0][0] == 150 and config[-1][1] == 700
    assert all(a[1] == b[0] for a, b in zip(config, config[1:]))
    check_thresholds()
    print(json.dumps({'radius_lower_coefficients': check_radius(), **check_geometry(config)}))
