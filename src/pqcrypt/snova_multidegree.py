"""The multi-degree (Cabarcas et al.) columns of the SNOVA Round-2 tables.

Sections 5.2.4 and 5.3.7 of the specification estimate the Forgery 2 and
Reconciliation 2 attacks through a multi-graded Hilbert series

    H(t_1, ..., t_l) =
        prod_{i<j} (1 - t_i t_j)^{2o} * prod_i (1 - t_i^2)^o
        --------------------------------------------------------
                  ( prod_i (1 - t_i) )^{ol - k/l  [+ 1 for Rec. 2]}

together with a solving multi-degree ``d_sol`` -- the multi-degree at which the
coefficient of H first becomes non-positive -- and a monomial count ``M(d_sol)``.

Unlike every other formula in Section 5, this one cannot be evaluated
unambiguously from the printed text. Three choices are left open:

1. the denominator exponent, printed as ``ol - k/l``, whose role as a variable
   count does not match any of the attack's stated variable counts;
2. which admissible multi-degree is meant, since ``d_sol`` is characterised by
   an inequality that many multi-degrees satisfy and H is symmetric under
   permuting the ``t_i``;
3. whether ``M(d)`` counts monomials of multi-degree ``<= d`` or ``< d`` -- the
   specification says "less than" in one place and writes ``d <= d*, d != d*``
   in another.

:func:`sweep_readings` evaluates the cross product of these choices against the
published Reconciliation 2 figures. None reproduces them. This module exists so
that the negative result is checkable rather than asserted.

The specification itself records that it could not reproduce the original
paper's numbers either: "The original paper contains minor typos in its
complexity estimation formula. Initially, we were unable to reproduce the
complexity results presented in their paper using the formula provided. After
contacting the authors, we confirmed the corrected complexity formula through
private correspondence."
"""

from __future__ import annotations

import itertools
import math
from math import comb

from .snova_estimates import SnovaParams, gate_factor, log2_int

__all__ = [
    "multigraded_series",
    "admissible_multidegrees",
    "monomial_count",
    "rec2_multidegree",
    "sweep_readings",
    "READINGS",
]


def multigraded_series(l: int, o: int, exponent: int, max_degree: int) -> dict[tuple[int, ...], int]:
    """Coefficients of H, truncated at ``max_degree`` in each variable.

    Args:
        l: number of variable blocks (the ring dimension).
        o: the scheme's oil parameter.
        exponent: the denominator exponent, per block.
        max_degree: per-coordinate truncation.
    """
    current: dict[tuple[int, ...], int] = {(0,) * l: 1}

    def multiply(cur, terms, positions):
        out: dict[tuple[int, ...], int] = {}
        for degrees, coeff in cur.items():
            for shift, fc in terms:
                nd = list(degrees)
                ok = True
                for pos, add in zip(positions, shift):
                    nd[pos] += add
                    if nd[pos] > max_degree:
                        ok = False
                        break
                if ok:
                    key = tuple(nd)
                    out[key] = out.get(key, 0) + coeff * fc
        return out

    for i, j in itertools.combinations(range(l), 2):
        terms = [((k, k), (-1) ** k * comb(2 * o, k)) for k in range(2 * o + 1) if k <= max_degree]
        current = multiply(current, terms, (i, j))
    for i in range(l):
        terms = [((2 * k,), (-1) ** k * comb(o, k)) for k in range(o + 1) if 2 * k <= max_degree]
        current = multiply(current, terms, (i,))
    for i in range(l):
        terms = [((k,), comb(exponent - 1 + k, k)) for k in range(max_degree + 1)]
        current = multiply(current, terms, (i,))
    return current


def admissible_multidegrees(series: dict[tuple[int, ...], int]) -> list[tuple[int, ...]]:
    """Every multi-degree whose coefficient is non-positive."""
    return [d for d, c in series.items() if c <= 0]


def monomial_count(dsol: tuple[int, ...], exponent: int, strict: bool) -> int:
    """Monomials of multi-degree below ``dsol`` in ``exponent`` variables per block."""
    total = 1
    for d in dsol:
        top = d - 1 if strict else d
        if top < 0:
            return 0
        total *= sum(comb(exponent - 1 + j, j) for j in range(top + 1))
    return total


#: The readings swept: (denominator exponent offset, d_sol selection, strictness).
READINGS: list[tuple[str, str, bool]] = [
    (exp_mode, dsel, strict)
    for exp_mode in ("ol+1", "ol")
    for dsel in ("minM", "mintot", "sym")
    for strict in (False, True)
]


def rec2_multidegree(
    p: SnovaParams,
    max_degree: int = 36,
    exp_mode: str = "ol+1",
    dsel: str = "minM",
    strict: bool = False,
) -> float | None:
    """Reconciliation 2 (eq. 5.42-5.43) under one reading. log2 gates, or None."""
    l, o, v, q = p.l, p.o, p.v, p.q
    best: float | None = None
    for k in range(l, l * l * o + 1, l):
        exponent = o * l - k // l + (1 if exp_mode == "ol+1" else 0)
        n_vars = o * l - k // l
        if exponent < 1 or n_vars < 1:
            continue
        series = multigraded_series(l, o, exponent, max_degree)
        cands = admissible_multidegrees(series)
        if not cands:
            continue
        if dsel == "minM":
            dsol = min(cands, key=lambda d: monomial_count(d, exponent, strict))
        elif dsel == "mintot":
            dsol = min(cands, key=lambda d: (sum(d), d))
        else:
            symmetric = [d for d in cands if len(set(d)) == 1]
            dsol = min(symmetric or cands, key=lambda d: (sum(d), d))
        monomials = monomial_count(dsol, exponent, strict)
        if monomials <= 0:
            continue
        cost = (
            (l * v - l * l * o + k) * math.log2(q)
            + log2_int(3 * n_vars * n_vars * monomials * monomials)
            + math.log2(gate_factor(q**l))
        )
        if best is None or cost < best:
            best = cost
    return best


def sweep_readings(params: list[SnovaParams], published: list[int], max_degree: int = 36):
    """Evaluate every reading in :data:`READINGS`; return name -> (values, bracket)."""
    from .experiments.snova_audit import offset_bracket

    out = {}
    for exp_mode, dsel, strict in READINGS:
        vals = [rec2_multidegree(p, max_degree, exp_mode, dsel, strict) for p in params]
        if any(v is None for v in vals):
            continue
        name = f"{exp_mode}/{dsel}/{'strict' if strict else 'nonstrict'}"
        out[name] = (vals, offset_bracket(vals, published, "floor"))
    return out
