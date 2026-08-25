"""Cost models of the four multivariate NIST additional-signature candidates.

UOV, MAYO and QR-UOV all state the hybrid Wiedemann-XL cost in the same form:

    XL(N, M, q) = min_k  gate(q) * 3 * q^k * C(N-k+D, D)^2 * C(N-k+2, 2)

with the operating degree ``D`` the least positive ``d`` at which the
coefficient of ``t^d`` in ``(1-t^2)^M / (1-t)^{N-k+1}`` is non-positive, and
``gate(q) = 2 r^2 + r`` for ``q = 2^r``. We call this the *family convention*.

SNOVA's Section 5.1 states the same quantity with each of the three
``+1``-style offsets reduced by one: ``C(N-1+d, d)^2``, ``C(N+1, 2)``, and
``(1-t)^{N}``. The two are related exactly by a shift of the variable count,

    family(N)  ==  snova(N + 1),

which is why the discrepancy is worth precisely one factor of ``q`` in the
hybrid regime and cannot be diagnosed from any single published row.

This module implements the family convention and the published attack formulas
of UOV and MAYO, so that their tables can be checked the same way SNOVA's were
in :mod:`pqcrypt.snova_estimates`.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from math import comb

from .snova_estimates import log2_int

__all__ = [
    "family_gate",
    "operating_degree",
    "xl_family",
    "UOVParamSet",
    "MayoParamSet",
    "UOV_ROUND2",
    "MAYO_ROUND2",
    "uov_collision",
    "uov_direct",
    "uov_ks",
    "uov_intersection",
    "mayo_reconciliation",
    "mayo_claw_finding",
    "QRUOVParamSet",
    "QRUOV_ROUND2",
    "xl_qruov",
    "qruov_claw",
    "qruov_ks",
    "qruov_reconciliation",
    "qruov_intersection",
    "mayo_ks",
    "mayo_intersection",
    "mayo_direct",
    "xl_family_raw",
    "QRUOV_TABLE15",
    "QRUOV_WXL",
    "qruov_plain_ks",
    "qruov_plain_reconciliation",
    "qruov_plain_intersection",
    "qruov_wxl",
    "QRUOV_PXL",
    "pxl_cost",
    "pxl_alpha",
    "qruov_pxl",
    "QRUOV_TABLE14_Q",
    "QRUOV_TABLE15_Q",
    "xl_qruov_quantum",
    "qruov_ks_quantum",
    "qruov_reconciliation_quantum",
    "qruov_intersection_quantum",
    "qruov_plain_ks_quantum",
    "qruov_plain_reconciliation_quantum",
    "qruov_plain_intersection_quantum",
    "pxl_cost_quantum",
    "qruov_pxl_quantum",
]


def family_gate(q: int) -> float:
    """The shared gate conversion 2 r^2 + r for q = 2^r.

    UOV, MAYO, QR-UOV and SNOVA all agree on this one. MAYO states plainly that
    the choice "is arbitrary, but we make it to be consistent with the
    multivariate literature".
    """
    r = math.log2(q)
    return 2 * r * r + r


@lru_cache(maxsize=200_000)
def operating_degree(n_vars: int, n_eqs: int, max_degree: int = 600) -> int:
    """Least positive d with non-positive coefficient of t^d in
    ``(1-t^2)^{n_eqs} / (1-t)^{n_vars + 1}``.

    The ``+1`` in the exponent is the family convention, stated explicitly by
    UOV ("(1-t)^{N+1}"), MAYO ("(1-t)^{n-k+1}") and QR-UOV ("(1-z)^{n-k+1}").
    """
    exponent = n_vars + 1
    if exponent <= 0 or n_eqs <= 0:
        return -1
    numerator = [0] * (max_degree + 1)
    for k in range(n_eqs + 1):
        if 2 * k > max_degree:
            break
        numerator[2 * k] = (-1) ** k * comb(n_eqs, k)
    inverse = [comb(exponent - 1 + j, j) for j in range(max_degree + 1)]
    for d in range(1, max_degree + 1):
        total = sum(numerator[j] * inverse[d - j] for j in range(d + 1) if numerator[j])
        if total <= 0:
            return d
    return -1


@lru_cache(maxsize=200_000)
def xl_family(n_vars: int, n_eqs: int, q: int) -> tuple[float, int, int] | None:
    """Hybrid Wiedemann-XL under the family convention.

    Returns ``(log2_bit_cost, k, D)`` for the minimising number of guesses
    ``k``, or ``None`` if no admissible ``k`` exists. Both ``k`` and ``D`` are
    returned because UOV and MAYO publish them alongside their costs, which
    makes them independent checks on the recomputation rather than free
    parameters.
    """
    if n_vars <= 0 or n_eqs <= 0:
        return None
    best: tuple[int, int, int] | None = None
    for k in range(0, n_vars):
        D = operating_degree(n_vars - k, n_eqs)
        if D < 0:
            continue
        cost = 3 * q**k * comb(n_vars - k + D, D) ** 2 * comb(n_vars - k + 2, 2)
        if best is None or cost < best[0]:
            best = (cost, k, D)
    if best is None:
        return None
    return log2_int(best[0]) + math.log2(family_gate(q)), best[1], best[2]


# --------------------------------------------------------------------------
# UOV
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class UOVParamSet:
    name: str
    n: int
    m: int
    q: int
    #: published Table 5 entries
    collision: int
    direct: int
    ks: int
    intersection: int
    #: published optimal guess counts for the direct and intersection attacks
    direct_k: int
    intersection_k: int

    @property
    def r(self) -> int:
        return int(math.log2(self.q))


UOV_ROUND2: tuple[UOVParamSet, ...] = (
    UOVParamSet("uov-Ip", 112, 44, 256, 191, 145, 218, 166, 2, 2),
    UOVParamSet("uov-Is", 160, 64, 16, 143, 165, 154, 176, 12, 3),
    UOVParamSet("uov-III", 184, 72, 256, 303, 218, 348, 250, 4, 2),
    UOVParamSet("uov-V", 244, 96, 256, 399, 278, 445, 312, 6, 2),
)


def uov_collision(p: UOVParamSet) -> float:
    """UOV Sec. 4.1: 2^10.7 * sqrt(q^m * m * r) bit operations.

    Memory is deliberately not priced; the specification says so, noting that
    "there is some dispute as to how much the large memory penalty is".
    """
    return 10.7 + 0.5 * log2_int(p.q**p.m * p.m * p.r)


def uov_direct(p: UOVParamSet) -> tuple[float, int, int] | None:
    """UOV Sec. 4.2: Thomae-Wolf reduction to m-1 equations in m-1 variables,
    then hybrid Wiedemann-XL."""
    return xl_family(p.m - 1, p.m - 1, p.q)


def uov_ks(p: UOVParamSet) -> float:
    """UOV Sec. 4.3: q^(n-2m) * n^2.8 * (2 r^2 + r)."""
    return (
        (p.n - 2 * p.m) * math.log2(p.q)
        + 2.8 * math.log2(p.n)
        + math.log2(family_gate(p.q))
    )


def uov_intersection(p: UOVParamSet, k: int | None = None) -> float | None:
    """UOV Sec. 4.4: solve C(k+1,2) m - 2 C(k,2) equations in k n - (2k-1) m
    variables.

    For ``uov-Ip`` the specification takes k = 3 even though the intersection is
    then not guaranteed non-trivial; it succeeds with probability 1/(q-1), so
    the attack is repeated q-1 times. That factor is applied here whenever
    ``n >= (2k-1)/(k-1) * m``.
    """
    k = p.intersection_k if k is None else k
    n_eqs = comb(k + 1, 2) * p.m - 2 * comb(k, 2)
    n_vars = k * p.n - (2 * k - 1) * p.m
    res = xl_family(n_vars, n_eqs, p.q)
    if res is None:
        return None
    cost = res[0]
    if (k - 1) * p.n >= (2 * k - 1) * p.m:
        cost += math.log2(p.q - 1)
    return cost


# --------------------------------------------------------------------------
# MAYO
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class MayoParamSet:
    name: str
    n: int
    m: int
    o: int
    k: int
    q: int
    #: published Table 5.1 entries
    ks: int
    reconciliation: int
    reconciliation_D: int
    reconciliation_k: int
    intersection: int
    direct: int
    claw: int

    @property
    def r(self) -> int:
        return int(math.log2(self.q))


MAYO_ROUND2: tuple[MayoParamSet, ...] = (
    MayoParamSet("MAYO1", 86, 78, 8, 10, 16, 303, 197, 17, 17, 355, 156, 169),
    MayoParamSet("MAYO2", 81, 64, 17, 4, 16, 211, 167, 14, 15, 228, 155, 141),
    MayoParamSet("MAYO3", 118, 108, 10, 11, 16, 416, 262, 23, 22, 482, 224, 229),
    MayoParamSet("MAYO5", 154, 142, 12, 12, 16, 546, 334, 30, 27, 629, 296, 298),
)


def mayo_reconciliation(p: MayoParamSet) -> tuple[float, int, int] | None:
    """MAYO Sec. 5.4: XL Cost_{m, n-o, q}. At all four parameter sets
    ``m == n - o``, so this is a determined system in m variables."""
    return xl_family(p.m, p.n - p.o, p.q)


def mayo_claw_finding(p: MayoParamSet) -> float:
    """MAYO Sec. 5.4: 2^11.0 * sqrt(m log2(q) q^m / (q-1)) bit operations.

    As with UOV, memory is deliberately not priced.
    """
    return 11.0 + 0.5 * log2_int(p.m * p.r * p.q**p.m) - 0.5 * math.log2(p.q - 1)


#: NIST classical-gate requirements, identical across all four specifications.
NIST_LEVEL_GATES: dict[str, int] = {"I": 143, "III": 207, "V": 272}


# --------------------------------------------------------------------------
# QR-UOV
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class QRUOVParamSet:
    """A QR-UOV Round-2 parameter set (q, v, m, ell) with its Table 14 entries.

    Note that QR-UOV is the only member of the family with odd q, so log2(q) is
    not an integer and the gate conversion 2(log2 q)^2 + log2 q is evaluated at
    a non-integral r.
    """

    q: int
    v: int
    m: int
    ell: int
    security_level: str
    claw: int
    wxl: int
    pxl: int
    ks: int
    reconciliation: int
    intersection: int
    rectangular_minrank: int

    @property
    def n(self) -> int:
        return self.v + self.m

    @property
    def label(self) -> str:
        return f"({self.q}, {self.v}, {self.m}, {self.ell})"


QRUOV_ROUND2: tuple[QRUOVParamSet, ...] = (
    QRUOVParamSet(127, 156, 54, 3, "I", 201, 160, 150, 718, 164, 460, 158),
    QRUOVParamSet(7, 740, 100, 10, "I", 155, 184, 201, 1793, 148, 1641, 157),
    QRUOVParamSet(31, 165, 60, 3, "I", 162, 163, 152, 531, 151, 343, 153),
    QRUOVParamSet(31, 600, 70, 10, "I", 187, 164, 162, 2600, 152, 2415, 157),
    QRUOVParamSet(127, 228, 78, 3, "III", 286, 222, 211, 1056, 231, 653, 219),
    QRUOVParamSet(7, 1100, 140, 10, "III", 211, 262, 283, 2693, 219, 2452, 229),
    QRUOVParamSet(31, 246, 87, 3, "III", 229, 226, 215, 801, 221, 508, 220),
    QRUOVParamSet(31, 890, 100, 10, "III", 261, 235, 232, 3890, 216, 3585, 223),
    QRUOVParamSet(127, 306, 105, 3, "V", 380, 288, 279, 1414, 291, 851, 277),
    QRUOVParamSet(7, 1490, 190, 10, "V", 281, 354, 384, 3649, 277, 3291, 287),
    QRUOVParamSet(31, 324, 114, 3, "V", 296, 286, 279, 1055, 283, 658, 279),
    QRUOVParamSet(31, 1120, 120, 10, "V", 311, 280, 275, 4931, 283, 4540, 290),
)


def xl_qruov(n_vars: int, n_eqs: int, big_q: int, gate: float) -> tuple[float, int, int] | None:
    """QR-UOV eq. (9): min_k Q^k * 3 * C(N-k+2, 2) * C(D + N-k, D)^2.

    Identical to :func:`xl_family` up to the order in which the two binomials
    are written; QR-UOV states it over the extension field, so the guessing base
    ``big_q`` and the gate factor are supplied separately.
    """
    if n_vars <= 0 or n_eqs <= 0:
        return None
    best: tuple[int, int, int] | None = None
    for k in range(0, n_vars):
        D = operating_degree(n_vars - k, n_eqs)
        if D < 0:
            continue
        cost = 3 * big_q**k * comb(n_vars - k + 2, 2) * comb(D + n_vars - k, D) ** 2
        if best is None or cost < best[0]:
            best = (cost, k, D)
    if best is None:
        return None
    return log2_int(best[0]) + math.log2(gate), best[1], best[2]


def qruov_claw(p: QRUOVParamSet) -> float:
    """QR-UOV eq. (8), incorporating Saarinen's 2/(q-1) reduction for odd q:

        2 * ( 2/(q-1) * q^m * m * 2^17 * (2 (log2 q)^2 + log2 q) )^{1/2}
    """
    inner = (
        math.log2(2 / (p.q - 1))
        + p.m * math.log2(p.q)
        + math.log2(p.m)
        + 17
        + math.log2(family_gate(p.q))
    )
    return 1 + 0.5 * inner


def qruov_ks(p: QRUOVParamSet) -> float:
    """QR-UOV Sec. 7.3.1 against UOV(q^ell, v/ell, m/ell, m):
    q^(v - m - ell) * (m/ell)^4 field operations over F_{q^ell}."""
    return (
        (p.v - p.m - p.ell) * math.log2(p.q)
        + 4 * math.log2(p.m / p.ell)
        + math.log2(family_gate(p.q**p.ell))
    )


def qruov_reconciliation(p: QRUOVParamSet) -> tuple[float, int, int] | None:
    """QR-UOV Sec. 7.3.2 against UOV(q^ell, v/ell, m/ell, m): m equations in
    v/ell variables over F_{q^ell}."""
    big_q = p.q**p.ell
    return xl_qruov(p.v // p.ell, p.m, big_q, family_gate(big_q))


def qruov_intersection(p: QRUOVParamSet) -> tuple[float, int, int] | None:
    """QR-UOV Sec. 7.3.3, the v >= 2o branch that applies to every proposed
    parameter set:

        q^(v - 2m + ell) * min_k Q^k * 3 * C(n/ell - k + 2, 2)
                                        * C(D + n/ell - k, D)^2

    with 3m - 2 equations. The leading factor is the reciprocal of the
    probability that the intersection contains a target vector.
    """
    big_q = p.q**p.ell
    res = xl_qruov(p.n // p.ell, 3 * p.m - 2, big_q, family_gate(big_q))
    if res is None:
        return None
    return (
        (p.v - 2 * p.m + p.ell) * math.log2(p.q) + res[0],
        res[1],
        res[2],
    )


# --------------------------------------------------------------------------
# MAYO: the remaining three columns of Table 5.1
# --------------------------------------------------------------------------

#: Published (ell, a) parameters of Hashimoto's algorithm for MAYO's direct
#: attack, from Table 5.1. Like the (D, k) pairs, these are independent checks.
MAYO_DIRECT_LA: dict[str, tuple[int, int]] = {
    "MAYO1": (20, 22),
    "MAYO2": (14, 6),
    "MAYO3": (32, 23),
    "MAYO5": (32, 19),
}


def mayo_ks(p: MayoParamSet) -> float:
    """MAYO Sec. 5.4: 36 q^(n-2o) n^2.8 as a lower bound on the bit cost."""
    return math.log2(36) + (p.n - 2 * p.o) * math.log2(p.q) + 2.8 * math.log2(p.n)


def mayo_intersection(p: MayoParamSet) -> tuple[float, int, int] | None:
    """MAYO Sec. 5.4: q^(n-3o+1) * XL Cost_{3m-2, n, q}, at k = 2.

    Note that the subscripts here read (equations, variables), the opposite of
    the order in MAYO's own definition of ``XL Cost_{n,m,q}`` -- taken the other
    way the system is underdetermined and the operating degree is undefined.
    The reading used here reproduces the published costs and the published
    (D, k) pairs at all four parameter sets.
    """
    res = xl_family(p.n, 3 * p.m - 2, p.q)
    if res is None:
        return None
    return (p.n - 3 * p.o + 1) * math.log2(p.q) + res[0], res[1], res[2]


def mayo_direct(p: MayoParamSet) -> float | None:
    """MAYO Sec. 5.4, Hashimoto's algorithm at the published (ell, a):

        q^ell (XL_{m-a-ell, m-a} + XL_{a-1, a-1}) + (m-a-ell+1) XL_{a,a}
    """
    ell, a = MAYO_DIRECT_LA[p.name]
    parts = [
        xl_family_raw(p.m - a - ell, p.m - a, p.q),
        xl_family_raw(a - 1, a - 1, p.q),
        xl_family_raw(a, a, p.q),
    ]
    if any(x is None for x in parts):
        return None
    t1, t2, t3 = parts
    total = p.q**ell * (t1 + t2) + (p.m - a - ell + 1) * t3
    return log2_int(total) + math.log2(family_gate(p.q))


@lru_cache(maxsize=200_000)
def xl_family_raw(n_vars: int, n_eqs: int, q: int) -> int | None:
    """Hybrid Wiedemann-XL in field operations, without the gate conversion.

    Needed where XL costs are summed before being converted, as in Hashimoto's
    algorithm.
    """
    if n_vars <= 0 or n_eqs <= 0:
        return None
    best: int | None = None
    for k in range(0, n_vars):
        D = operating_degree(n_vars - k, n_eqs)
        if D < 0:
            continue
        cost = 3 * q**k * comb(n_vars - k + D, D) ** 2 * comb(n_vars - k + 2, 2)
        if best is None or cost < best:
            best = cost
    return best


# --------------------------------------------------------------------------
# QR-UOV Table 15: attacks on the unstructured UOV(q, v, m, m)
# --------------------------------------------------------------------------

#: QR-UOV Table 15, classical gates: (KS, reconciliation, intersection).
QRUOV_TABLE15: dict[tuple[int, int, int, int], tuple[int, int, int]] = {
    (127, 156, 54, 3): (736, 421, 772),
    (7, 740, 100, 10): (1825, 1350, 2089),
    (31, 165, 60, 3): (545, 408, 666),
    (31, 600, 70, 10): (2651, 1368, 2788),
    (127, 228, 78, 3): (1073, 596, 1115),
    (7, 1100, 140, 10): (2725, 1980, 3088),
    (31, 246, 87, 3): (814, 591, 980),
    (31, 890, 100, 10): (3941, 2001, 4129),
    (127, 306, 105, 3): (1431, 782, 1477),
    (7, 1490, 190, 10): (3681, 2661, 4167),
    (31, 324, 114, 3): (1069, 763, 1278),
    (31, 1120, 120, 10): (4983, 2502, 5201),
}

#: QR-UOV Table 14, the WXL column (Hashimoto's method with Wiedemann XL).
QRUOV_WXL: dict[tuple[int, int, int, int], int] = {
    (127, 156, 54, 3): 160, (7, 740, 100, 10): 184, (31, 165, 60, 3): 163,
    (31, 600, 70, 10): 164, (127, 228, 78, 3): 222, (7, 1100, 140, 10): 262,
    (31, 246, 87, 3): 226, (31, 890, 100, 10): 235, (127, 306, 105, 3): 288,
    (7, 1490, 190, 10): 354, (31, 324, 114, 3): 286, (31, 1120, 120, 10): 280,
}


def qruov_plain_ks(p: QRUOVParamSet) -> float:
    """QR-UOV Sec. 7.3.1 against the unstructured UOV(q, v, m, m):
    q^(v-m-1) * m^4."""
    return (
        (p.v - p.m - 1) * math.log2(p.q)
        + 4 * math.log2(p.m)
        + math.log2(family_gate(p.q))
    )


def qruov_plain_reconciliation(p: QRUOVParamSet) -> tuple[float, int, int] | None:
    """QR-UOV Sec. 7.3.2 against UOV(q, v, m, m), the v > m branch.

    The specification lower-bounds this by "solving the MQ problem with v
    variables and equations" -- v equations, not m. That reading reproduces all
    twelve entries; using m equations misses by hundreds of bits.
    """
    res = xl_qruov(p.v, p.v, p.q, family_gate(p.q))
    return res


def qruov_plain_intersection(p: QRUOVParamSet) -> tuple[float, int, int] | None:
    """QR-UOV Sec. 7.3.3 against UOV(q, v, m, m), the v >= 2o branch:
    q^(v-2m+1) times the cost of solving 3m-2 equations in min(n, 3m-2)
    variables."""
    res = xl_qruov(min(p.n, 3 * p.m - 2), 3 * p.m - 2, p.q, family_gate(p.q))
    if res is None:
        return None
    return (p.v - 2 * p.m + 1) * math.log2(p.q) + res[0], res[1], res[2]


def qruov_wxl(p: QRUOVParamSet, search_bound: int = 60) -> tuple[float, int, int, int] | None:
    """QR-UOV Sec. 7.2, Hashimoto's two techniques over the MQ system with
    n variables and m equations.

    Technique 1:  q^k MQ(m-a-k, m-a) + (m-k) MQ(a, a),
                  valid when n - m + k >= a (m - k).
    Technique 2:  q^k (MQ(m-a-k, m-a) + MQ(a, a)) + (m-a-k) MQ(a, a),
                  valid when n - m >= a (m - k - a).

    ``MQ`` is eq. (9), i.e. hybrid Wiedemann-XL including its own minimisation.
    Returns ``(log2 gates, technique, a, k)``.
    """
    n, m, q = p.n, p.m, p.q
    best: tuple[int, int, int, int] | None = None
    for a in range(1, min(m, search_bound)):
        t3 = xl_family_raw(a, a, q)
        if t3 is None:
            continue
        for k in range(0, min(m, search_bound)):
            t1 = xl_family_raw(m - a - k, m - a, q)
            if t1 is None:
                continue
            if n - m + k >= a * (m - k) and m - k > 0:
                cost = q**k * t1 + (m - k) * t3
                if best is None or cost < best[0]:
                    best = (cost, 1, a, k)
            if n - m >= a * (m - k - a) and m - a - k > 0:
                cost = q**k * (t1 + t3) + (m - a - k) * t3
                if best is None or cost < best[0]:
                    best = (cost, 2, a, k)
    if best is None:
        return None
    return log2_int(best[0]) + math.log2(family_gate(q)), best[1], best[2], best[3]


# --------------------------------------------------------------------------
# QR-UOV: the PXL column
# --------------------------------------------------------------------------

#: QR-UOV Table 14, the PXL (polynomial XL) column.
QRUOV_PXL: dict[tuple[int, int, int, int], int] = {
    (127, 156, 54, 3): 150, (7, 740, 100, 10): 201, (31, 165, 60, 3): 152,
    (31, 600, 70, 10): 162, (127, 228, 78, 3): 211, (7, 1100, 140, 10): 283,
    (31, 246, 87, 3): 215, (31, 890, 100, 10): 232, (127, 306, 105, 3): 279,
    (7, 1490, 190, 10): 384, (31, 324, 114, 3): 279, (31, 1120, 120, 10): 275,
}

#: Exponent of matrix multiplication used by QR-UOV in the PXL estimate.
OMEGA = 2.37


def _truncated_product(a: list[int], b: list[int], cap: int) -> list[int]:
    out = [0] * (cap + 1)
    for i, x in enumerate(a):
        if x == 0 or i > cap:
            continue
        for j, y in enumerate(b):
            if i + j > cap:
                break
            out[i + j] += x * y
    return out


def pxl_alpha(n_vars_after_guess: int, n_eqs: int, dreg: int) -> int:
    """QR-UOV Sec. 7.2:

        alpha = sum_{d=0}^{dreg} max( coeff( (1-z)^{m-(n-k)} (1+z)^m, z^d ), 0 )

    Negative exponents on ``(1-z)`` are expanded as the corresponding positive
    power series.
    """
    e = n_eqs - n_vars_after_guess
    if e >= 0:
        left = [((-1) ** i) * comb(e, i) for i in range(min(e, dreg) + 1)]
    else:
        left = [comb(-e - 1 + i, i) for i in range(dreg + 1)]
    right = [comb(n_eqs, i) for i in range(min(n_eqs, dreg) + 1)]
    prod = _truncated_product(left, right, dreg)
    return sum(max(prod[d], 0) for d in range(dreg + 1))


@lru_cache(maxsize=200_000)
def pxl_cost(n_vars: int, n_eqs: int, q: int) -> int | None:
    """QR-UOV Sec. 7.2, polynomial XL, in field operations:

        min_k  k^2 alpha C(N-k+D, D) C(N+D, D)
               + q^k alpha^2 C(k+D, D) + alpha^omega
    """
    if n_vars <= 0 or n_eqs <= 0:
        return None
    best: int | None = None
    for k in range(0, n_vars):
        D = operating_degree(n_vars - k, n_eqs)
        if D < 0:
            continue
        a = pxl_alpha(n_vars - k, n_eqs, D)
        if a <= 0:
            continue
        cost = (
            k * k * a * comb(n_vars - k + D, D) * comb(n_vars + D, D)
            + q**k * a * a * comb(k + D, D)
            + int(a**OMEGA)
        )
        if best is None or cost < best:
            best = cost
    return best


def qruov_pxl(p: QRUOVParamSet) -> float | None:
    """QR-UOV's PXL column: polynomial XL on the Thomae-Wolf reduced system.

    The specification's own underdetermined-case text fixes the reduction:
    "For alpha = floor(n/m) - 1, they reduce the (n-m+alpha) variables and alpha
    equations and thereby obtain a quadratic system with m-alpha variables and
    equations." PXL is then applied to that determined system of size
    ``m - alpha``.

    Applying PXL instead to the raw underdetermined system, or inside
    Hashimoto's framework as the WXL column does, reproduces nothing -- the
    former by thousands of bits, the latter by 16 to 47.
    """
    alpha = p.n // p.m - 1
    size = p.m - alpha
    res = pxl_cost(size, size, p.q)
    if res is None:
        return None
    return log2_int(res) + math.log2(family_gate(p.q))


# --------------------------------------------------------------------------
# QR-UOV: the quantum columns
# --------------------------------------------------------------------------
#
# QR-UOV reports every attack twice, as classical and quantum gate counts. The
# quantum rows apply Grover's algorithm to the guessing loop: eq. (11) is
# eq. (9) with q^k replaced by q^{k/2}, and the Kipnis-Shamir and intersection
# exponents are likewise halved. The specification states explicitly that the
# claw-finding column is *not* improved by Grover -- "attackers with limited
# time will prefer the classical attacks" -- and reuses eq. (8) unchanged, which
# is why the quantum claw column equals the classical one.

#: QR-UOV Table 14, quantum rows: (claw, wxl, pxl, ks, recon, inter, rm).
QRUOV_TABLE14_Q: dict[tuple[int, int, int, int], tuple[int, ...]] = {
    (127, 156, 54, 3): (201, 132, 128, 372, 164, 282, 158),
    (7, 740, 100, 10): (155, 105, 136, 908, 148, 869, 157),
    (31, 165, 60, 3): (162, 117, 127, 279, 151, 224, 153),
    (31, 600, 70, 10): (187, 111, 134, 1312, 152, 1251, 157),
    (127, 228, 78, 3): (286, 182, 180, 542, 227, 390, 219),
    (7, 1100, 140, 10): (211, 152, 188, 1359, 219, 1287, 229),
    (31, 246, 87, 3): (229, 171, 180, 415, 220, 323, 220),
    (31, 890, 100, 10): (261, 164, 193, 1958, 216, 1851, 223),
    (127, 306, 105, 3): (380, 237, 238, 722, 289, 505, 277),
    (7, 1490, 190, 10): (281, 213, 253, 1838, 277, 1719, 287),
    (31, 324, 114, 3): (296, 218, 232, 543, 280, 413, 279),
    (31, 1120, 120, 10): (311, 197, 230, 2479, 283, 2335, 290),
}

#: QR-UOV Table 15, quantum rows: (ks, reconciliation, intersection).
QRUOV_TABLE15_Q: dict[tuple[int, int, int, int], tuple[int, int, int]] = {
    (127, 156, 54, 3): (383, 348, 527),
    (7, 740, 100, 10): (928, 891, 1140),
    (31, 165, 60, 3): (287, 314, 450),
    (31, 600, 70, 10): (1341, 1038, 1528),
    (127, 228, 78, 3): (553, 491, 753),
    (7, 1100, 140, 10): (1379, 1302, 1673),
    (31, 246, 87, 3): (423, 451, 653),
    (31, 890, 100, 10): (1987, 1516, 2250),
    (127, 306, 105, 3): (732, 644, 997),
    (7, 1490, 190, 10): (1858, 1745, 2253),
    (31, 324, 114, 3): (551, 581, 848),
    (31, 1120, 120, 10): (2508, 1893, 2820),
}


@lru_cache(maxsize=200_000)
def xl_qruov_quantum(n_vars: int, n_eqs: int, q: int) -> float | None:
    """QR-UOV eq. (11): Grover-accelerated hybrid Wiedemann-XL, in log2 field
    operations.

    Identical to eq. (9) with the guessing factor q^k replaced by q^{k/2}.
    """
    if n_vars <= 0 or n_eqs <= 0:
        return None
    best: float | None = None
    for k in range(0, n_vars):
        D = operating_degree(n_vars - k, n_eqs)
        if D < 0:
            continue
        cost = (k / 2) * math.log2(q) + log2_int(
            3 * comb(n_vars - k + 2, 2) * comb(D + n_vars - k, D) ** 2
        )
        if best is None or cost < best:
            best = cost
    return best


def qruov_ks_quantum(p: QRUOVParamSet) -> float:
    """Grover-accelerated Kipnis-Shamir against UOV(q^ell, v/ell, m/ell, m)."""
    return (
        (p.v - p.m - p.ell) / 2 * math.log2(p.q)
        + 4 * math.log2(p.m / p.ell)
        + math.log2(family_gate(p.q**p.ell))
    )


def qruov_reconciliation_quantum(p: QRUOVParamSet) -> float | None:
    """Grover-accelerated reconciliation against UOV(q^ell, v/ell, m/ell, m)."""
    res = xl_qruov_quantum(p.v // p.ell, p.m, p.q**p.ell)
    if res is None:
        return None
    return res + math.log2(family_gate(p.q**p.ell))


def qruov_intersection_quantum(p: QRUOVParamSet) -> float | None:
    """Grover-accelerated intersection, v >= 2o branch."""
    res = xl_qruov_quantum(p.n // p.ell, 3 * p.m - 2, p.q**p.ell)
    if res is None:
        return None
    return (
        (p.v - 2 * p.m + p.ell) / 2 * math.log2(p.q)
        + res
        + math.log2(family_gate(p.q**p.ell))
    )


def qruov_plain_ks_quantum(p: QRUOVParamSet) -> float:
    """Grover-accelerated Kipnis-Shamir against the unstructured UOV(q,v,m,m)."""
    return (
        (p.v - p.m - 1) / 2 * math.log2(p.q)
        + 4 * math.log2(p.m)
        + math.log2(family_gate(p.q))
    )


def qruov_plain_reconciliation_quantum(p: QRUOVParamSet) -> float | None:
    res = xl_qruov_quantum(p.v, p.v, p.q)
    return None if res is None else res + math.log2(family_gate(p.q))


def qruov_plain_intersection_quantum(p: QRUOVParamSet) -> float | None:
    res = xl_qruov_quantum(min(p.n, 3 * p.m - 2), 3 * p.m - 2, p.q)
    if res is None:
        return None
    return (p.v - 2 * p.m + 1) / 2 * math.log2(p.q) + res + math.log2(family_gate(p.q))


@lru_cache(maxsize=200_000)
def pxl_cost_quantum(n_vars: int, n_eqs: int, q: int) -> float | None:
    """Grover-accelerated polynomial XL, in log2 field operations."""
    if n_vars <= 0 or n_eqs <= 0:
        return None
    best: float | None = None
    for k in range(0, n_vars):
        D = operating_degree(n_vars - k, n_eqs)
        if D < 0:
            continue
        a = pxl_alpha(n_vars - k, n_eqs, D)
        if a <= 0:
            continue
        classical_part = log2_int(
            k * k * a * comb(n_vars - k + D, D) * comb(n_vars + D, D) + int(a**OMEGA)
        )
        grover_part = (k / 2) * math.log2(q) + log2_int(a * a * comb(k + D, D))
        top = max(classical_part, grover_part)
        cost = top + math.log2(2 ** min(classical_part - top, 0)
                               + 2 ** min(grover_part - top, 0))
        if best is None or cost < best:
            best = cost
    return best


def qruov_pxl_quantum(p: QRUOVParamSet) -> float | None:
    """Grover-accelerated PXL on the Thomae-Wolf reduced system."""
    alpha = p.n // p.m - 1
    size = p.m - alpha
    res = pxl_cost_quantum(size, size, p.q)
    return None if res is None else res + math.log2(family_gate(p.q))
