"""Independent reimplementation of the SNOVA Round-2 security estimates.

The SNOVA Round-2 NIST submission states 132 concrete complexity figures
(11 parameter sets x 12 attack columns, Tables 8, 9 and 10) and gives the
explicit formula behind every one of them in its Section 5. This module
reimplements those formulas *from the specification text alone* -- not from the
designers' scripts, which are not published -- so that the published numbers can
be checked.

Everything here is deliberately literal. Where the specification prints a
formula, that formula is transcribed as printed, ambiguities and all, and any
alternative reading is implemented alongside it as a named variant rather than
silently substituted. The point of the exercise is to find out whether the
printed formulas reproduce the printed numbers; quietly "fixing" a formula so
that it does would destroy the measurement.

Reference: *SNOVA Proposal for NISTPQC: Additional Digital Signature Schemes,
Version 2.0*, Sections 4.1 and 5. Equation numbers in docstrings are the
specification's own.

All complexities are returned as ``log2(gates)`` unless stated otherwise.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from math import comb

__all__ = [
    "SnovaParams",
    "SNOVA_ROUND2_SETS",
    "SPEC_TABLE_8",
    "SPEC_TABLE_9",
    "SPEC_TABLE_10",
    "log2_int",
    "gate_factor",
    "mq_field_mults",
    "mq_hybrid",
    "mq_hashimoto",
    "comp_direct",
    "comp_collision",
    "comp_mlc",
    "comp_forgery1",
    "comp_reconciliation1",
    "comp_rec2_heuristic",
    "comp_ks",
    "comp_intersection",
    "comp_lifting_reconciliation",
    "comp_lifting_ks",
    "comp_lifting_intersection",
]


# --------------------------------------------------------------------------
# Parameter sets and the published tables
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class SnovaParams:
    """A SNOVA parameter set (v, o, q, l), with the induced m = o and n = v + o."""

    v: int
    o: int
    q: int
    l: int
    security_level: str = ""

    @property
    def m(self) -> int:
        return self.o

    @property
    def n(self) -> int:
        return self.v + self.o

    @property
    def label(self) -> str:
        return f"({self.v}, {self.o}, {self.q}, {self.l})"


#: The eleven Round-2 parameter sets, from Tables 8-10 of the specification.
SNOVA_ROUND2_SETS: tuple[SnovaParams, ...] = (
    SnovaParams(37, 17, 16, 2, "I"),
    SnovaParams(25, 8, 16, 3, "I"),
    SnovaParams(24, 5, 16, 4, "I"),
    SnovaParams(56, 25, 16, 2, "III"),
    SnovaParams(49, 11, 16, 3, "III"),
    SnovaParams(37, 8, 16, 4, "III"),
    SnovaParams(24, 5, 16, 5, "III"),
    SnovaParams(75, 33, 16, 2, "V"),
    SnovaParams(66, 15, 16, 3, "V"),
    SnovaParams(60, 10, 16, 4, "V"),
    SnovaParams(29, 6, 16, 5, "V"),
)

#: Table 8 -- forgery attacks, log2(#gates). ``None`` marks the entries the
#: specification itself gives only as a heuristic ("approximately").
SPEC_TABLE_8: dict[tuple[int, int, int, int], dict[str, int | None]] = {
    (37, 17, 16, 2): {"Direct": 165, "Collision": 168, "MLC": 158, "Forgery1": 188, "Forgery2": 167},
    (25, 8, 16, 3): {"Direct": 171, "Collision": 176, "MLC": 166, "Forgery1": 217, "Forgery2": 171},
    (24, 5, 16, 4): {"Direct": 184, "Collision": 192, "MLC": 182, "Forgery1": 219, "Forgery2": 180},
    (56, 25, 16, 2): {"Direct": 234, "Collision": 248, "MLC": 222, "Forgery1": 264, "Forgery2": 236},
    (49, 11, 16, 3): {"Direct": 226, "Collision": 244, "MLC": 220, "Forgery1": 249, "Forgery2": 228},
    (37, 8, 16, 4): {"Direct": 287, "Collision": 360, "MLC": 279, "Forgery1": 361, "Forgery2": 281},
    (24, 5, 16, 5): {"Direct": 281, "Collision": 348, "MLC": 273, "Forgery1": 435, "Forgery2": None},
    (75, 33, 16, 2): {"Direct": 302, "Collision": 376, "MLC": 287, "Forgery1": 344, "Forgery2": 303},
    (66, 15, 16, 3): {"Direct": 302, "Collision": 388, "MLC": 293, "Forgery1": 333, "Forgery2": 303},
    (60, 10, 16, 4): {"Direct": 350, "Collision": 488, "MLC": 343, "Forgery1": 392, "Forgery2": 347},
    (29, 6, 16, 5): {"Direct": 334, "Collision": 448, "MLC": 323, "Forgery1": 517, "Forgery2": None},
}

#: Table 9 -- key recovery attacks, log2(#gates). ``None`` marks the two
#: heuristic Rec. 2 entries for l = 5.
SPEC_TABLE_9: dict[tuple[int, int, int, int], dict[str, int | None]] = {
    (37, 17, 16, 2): {"Rec1": 203, "Rec2": 195, "KS": 165, "Int": 153},
    (25, 8, 16, 3): {"Rec1": 200, "Rec2": 187, "KS": 209, "Int": 221},
    (24, 5, 16, 4): {"Rec1": 269, "Rec2": 249, "KS": 309, "Int": 353},
    (56, 25, 16, 2): {"Rec1": 297, "Rec2": 288, "KS": 253, "Int": 221},
    (49, 11, 16, 3): {"Rec1": 438, "Rec2": 424, "KS": 461, "Int": 529},
    (37, 8, 16, 4): {"Rec1": 387, "Rec2": 365, "KS": 469, "Int": 506},
    (24, 5, 16, 5): {"Rec1": 281, "Rec2": None, "KS": 385, "Int": 412},
    (75, 33, 16, 2): {"Rec1": 389, "Rec2": 379, "KS": 341, "Int": 288},
    (66, 15, 16, 3): {"Rec1": 574, "Rec2": 558, "KS": 617, "Int": 690},
    (60, 10, 16, 4): {"Rec1": 695, "Rec2": 673, "KS": 805, "Int": 922},
    (29, 6, 16, 5): {"Rec1": 334, "Rec2": None, "KS": 465, "Int": 494},
}

#: The two heuristic Rec. 2 values the specification states in prose (Sec. 5.3.7).
SPEC_REC2_HEURISTIC: dict[tuple[int, int, int, int], int] = {
    (24, 5, 16, 5): 257,
    (29, 6, 16, 5): 310,
}

#: Table 10 -- key recovery attacks via the lifting method, log2(#gates).
SPEC_TABLE_10: dict[tuple[int, int, int, int], dict[str, int]] = {
    (37, 17, 16, 2): {"LiftRec": 196, "LiftKS": 167, "LiftInt": 157},
    (25, 8, 16, 3): {"LiftRec": 195, "LiftKS": 212, "LiftInt": 275},
    (24, 5, 16, 4): {"LiftRec": 319, "LiftKS": 313, "LiftInt": 510},
    (56, 25, 16, 2): {"LiftRec": 289, "LiftKS": 255, "LiftInt": 289},
    (49, 11, 16, 3): {"LiftRec": 510, "LiftKS": 464, "LiftInt": 510},
    (37, 8, 16, 4): {"LiftRec": 425, "LiftKS": 473, "LiftInt": 425},
    (24, 5, 16, 5): {"LiftRec": 320, "LiftKS": 389, "LiftInt": 623},
    (75, 33, 16, 2): {"LiftRec": 376, "LiftKS": 343, "LiftInt": 302},
    (66, 15, 16, 3): {"LiftRec": 655, "LiftKS": 620, "LiftInt": 918},
    (60, 10, 16, 4): {"LiftRec": 785, "LiftKS": 809, "LiftInt": 1319},
    (29, 6, 16, 5): {"LiftRec": 384, "LiftKS": 469, "LiftInt": 734},
}

#: NIST security requirements in log2(classical gates), specification Table 5.
NIST_LEVEL_GATES: dict[str, int] = {"I": 143, "III": 207, "V": 272}


# --------------------------------------------------------------------------
# Numeric helpers
# --------------------------------------------------------------------------


def log2_int(n: int | float) -> float:
    """log2 of a possibly astronomically large integer.

    ``math.log2`` overflows on integers beyond a float's exponent range, and
    every quantity in this module is beyond it. Shift down first, then correct.
    """
    if isinstance(n, float):
        return math.log2(n)
    if n <= 0:
        return float("-inf")
    bits = n.bit_length()
    if bits <= 1000:
        return math.log2(n)
    shift = bits - 900
    return shift + math.log2(n >> shift)


def gate_factor(q: int) -> float:
    """The field-multiplication-to-gate conversion 2*(log2 q)^2 + log2 q.

    Used throughout Section 5; for q = 16 it is 36, for q^l = 256 it is 136.
    """
    lg = math.log2(q)
    return 2 * lg * lg + lg


@lru_cache(maxsize=100_000)
def degree_of_regularity(n: int, m: int, max_degree: int = 400) -> int:
    """Specification eq. (5.2): smallest positive d with a non-positive
    coefficient of t^d in (1 - t^2)^m / (1 - t)^n.

    Returns -1 when no such degree exists below ``max_degree``, which happens
    for badly underdetermined systems (the series stays positive forever).
    """
    if n <= 0 or m <= 0:
        return -1

    numerator = [0] * (max_degree + 1)
    for k in range(m + 1):
        if 2 * k > max_degree:
            break
        numerator[2 * k] = (-1) ** k * comb(m, k)

    inv = [comb(n - 1 + j, j) for j in range(max_degree + 1)]
    for d in range(1, max_degree + 1):
        total = 0
        for j in range(0, d + 1, 1):
            if numerator[j]:
                total += numerator[j] * inv[d - j]
        if total <= 0:
            return d
    return -1


# --------------------------------------------------------------------------
# Section 5.1 -- the MQ cost model
# --------------------------------------------------------------------------


@lru_cache(maxsize=100_000)
def mq_field_mults(N: int, M: int, q: int) -> int | None:
    """Specification eq. (5.1): MQ(N, M, q) = 3 * C(N-1+dreg, dreg)^2 * C(N+1, 2)
    field multiplications.

    Returns ``None`` when the degree of regularity is undefined (the system is
    so underdetermined that the Hilbert series never turns non-positive), which
    the specification's formula does not cover.
    """
    if N <= 0 or M <= 0:
        return None
    dreg = degree_of_regularity(N, M)
    if dreg < 0:
        return None
    return 3 * comb(N - 1 + dreg, dreg) ** 2 * comb(N + 1, 2)


@lru_cache(maxsize=100_000)
def mq_hybrid(N: int, M: int, q: int) -> tuple[int, int] | None:
    """Specification eq. (5.3): min over k of q^k * MQ(N - k, M, q).

    Returns ``(cost_in_field_mults, k)`` for the minimising k, or ``None`` if no
    k yields a defined cost.
    """
    best: tuple[int, int] | None = None
    for k in range(0, N):
        inner = mq_field_mults(N - k, M, q)
        if inner is None:
            continue
        cost = q**k * inner
        if best is None or cost < best[0]:
            best = (cost, k)
    return best


@lru_cache(maxsize=100_000)
def mq_hashimoto(N: int, M: int, q: int) -> tuple[int, int, int] | None:
    """Specification eqs. (5.6)-(5.8), Hashimoto's underdetermined-MQ algorithm.

        MQ_Hashimoto(N, M, q)
          = (M - a - k + 1) * MQ_Hybrid(a, a, q)
            + q^k * ( MQ_Hybrid(a-1, a-1, q) + MQ_Hybrid(M-a-k, M-a, q) )

    valid when ``N >= max{ (a+1)(M-k-a+1), a(M-k) - (a-1)^2 + k }``.

    The specification prints the first bound with an unbalanced parenthesis,
    ``(alpha + 1)(M - k - alpha + 1``; the only reading that closes it is used.
    Minimised over the free parameters alpha and k, which the specification
    leaves implicit.

    Returns ``(cost_in_field_mults, alpha, k)``, or ``None`` if no admissible
    (alpha, k) exists.
    """
    if N <= 0 or M <= 0:
        return None

    best: tuple[int, int, int] | None = None
    # alpha >= 2 and M - alpha - k >= 1 keep every sub-call well posed. Without
    # them the printed expression admits a degenerate branch (alpha = 1,
    # k = M - 1) in which both inner terms vanish, the q^k guessing cost is
    # never charged, and the whole attack costs three field multiplications.
    for alpha in range(2, M + 1):
        for k in range(0, M - alpha):
            bound_a = (alpha + 1) * (M - k - alpha + 1)
            bound_b = alpha * (M - k) - (alpha - 1) ** 2 + k
            if N < max(bound_a, bound_b):
                continue

            t1 = mq_hybrid(alpha, alpha, q)
            t2a = mq_hybrid(alpha - 1, alpha - 1, q)
            t2b = mq_hybrid(M - alpha - k, M - alpha, q)
            if t1 is None or t2a is None or t2b is None:
                continue

            cost = (M - alpha - k + 1) * t1[0] + q**k * (t2a[0] + t2b[0])
            if best is None or cost < best[0]:
                best = (cost, alpha, k)
    return best


# --------------------------------------------------------------------------
# Section 5.2 -- forgery attacks
# --------------------------------------------------------------------------


def comp_direct(p: SnovaParams) -> float | None:
    """Eq. (5.9): MQ_Hashimoto(l^2 n, l^2 m, q) * (2 (log2 q)^2 + log2 q)."""
    res = mq_hashimoto(p.l**2 * p.n, p.l**2 * p.m, p.q)
    if res is None:
        return None
    return log2_int(res[0]) + math.log2(gate_factor(p.q))


def comp_collision(p: SnovaParams, storage_bound_bits: int = 167) -> float:
    """Eqs. (5.11) and (5.12), the collision attack.

    The specification uses eq. (5.12) -- which prices the storage -- when
    q^(l^2 m / 2) < 2^167, and the memory-unbounded eq. (5.11) otherwise. It
    states that this means eq. (5.12) at SL I and eq. (5.11) at SL III and V.
    """
    lg_q = math.log2(p.q)
    l2m = p.l**2 * p.m
    half = l2m * lg_q / 2

    if half >= storage_bound_bits:
        # Eq. (5.11): q^(l^2 m) / 2^167 * 2^17
        return l2m * lg_q - storage_bound_bits + 17
    # Eq. (5.12): q^(l^2 m/2) * (2 * l^2 m * (2 (log2 q)^2 + 3 log2 q) * 2^17 * 2^35)^(1/2)
    inner = 2 * l2m * (2 * lg_q * lg_q + 3 * lg_q)
    return half + 0.5 * (math.log2(inner) + 17 + 35)


def comp_mlc(p: SnovaParams, vinegar_speedup: bool = True) -> float:
    """Eq. (5.13): q^(l^2 m / 2) * 2 * (N_P N_H)^(1/2), Nikolic-Sasaki.

    N_P = m n^2 l^3 (l^2 + l) (2 log2(q)^2 + log2 q), N_H = 2^17. The
    specification notes that fixing the vinegar variables divides N_P by n/m;
    ``vinegar_speedup`` applies that reduction.
    """
    lg_q = math.log2(p.q)
    l2m = p.l**2 * p.m
    n_p = p.m * p.n**2 * p.l**3 * (p.l**2 + p.l) * (2 * lg_q * lg_q + lg_q)
    if vinegar_speedup:
        n_p = n_p * p.m / p.n
    n_h = 2**17
    return l2m * lg_q / 2 + 1 + 0.5 * (math.log2(n_p) + math.log2(n_h))


def er_rank(p: SnovaParams) -> int:
    """R = rank(E_R) = l^2 m - l + 1, stated for all parameter sets in Sec. 5.2.3."""
    return p.l**2 * p.m - p.l + 1


def comp_forgery1(p: SnovaParams) -> float | None:
    """Eq. (5.22): MQ_Hashimoto(ln - l^2 m + R, R, q) * (2 (log2 q)^2 + log2 q),
    with R = l^2 m - l + 1 (Beullens' forgery attack)."""
    R = er_rank(p)
    N = p.l * p.n - p.l**2 * p.m + R
    res = mq_hashimoto(N, R, p.q)
    if res is None:
        return None
    return log2_int(res[0]) + math.log2(gate_factor(p.q))


def comp_finding_salt(p: SnovaParams) -> float:
    """Sec. 5.2.4: q^(l^2 m - R) * (l^2 o)^3, the salt-search step of the
    Cabarcas et al. forgery attack. With R = l^2 m - l + 1 this is q^(l-1) (l^2 o)^3."""
    R = er_rank(p)
    return (p.l**2 * p.m - R) * math.log2(p.q) + 3 * math.log2(p.l**2 * p.o)


# --------------------------------------------------------------------------
# Section 5.3 -- key recovery attacks
# --------------------------------------------------------------------------


def comp_reconciliation1(p: SnovaParams, variables: str = "spec") -> float | None:
    """Eq. (5.31): MQ_Hybrid(lv + 1, l^2 m, q) * (2 (log2 q)^2 + log2 q).

    The specification derives the variable count explicitly, in its own text:
    "l^2 m equations in lv + 1 = ln - (lo - 1) variables". That derivation is
    right -- the oil space has dimension lo, so imposing lo - 1 constraints on
    ln coordinates leaves lv + 1.

    The published Table 9 column, however, is reproduced exactly at all eleven
    parameter sets only with **lv + 2** variables, which in the hybrid regime is
    exactly one extra factor of q. ``variables="published"`` selects that
    reading; ``"spec"`` (the default) follows the printed formula.
    """
    extra = 2 if variables == "published" else 1
    res = mq_hybrid(p.l * p.v + extra, p.l**2 * p.m, p.q)
    if res is None:
        return None
    return log2_int(res[0]) + math.log2(gate_factor(p.q))


def comp_rec2_heuristic(p: SnovaParams, variables: str = "spec") -> float | None:
    """Sec. 5.3.7's heuristic for the l = 5 sets: Rec. 1 improved by q^(l+1).

    The specification writes "we estimate the improvement ... as q^(l+1) = 2^24.
    Consequently ... for the (24, 5, 16, 5) parameter set is 281 - 24 = 257, and
    for the (29, 6, 16, 5) parameter set, it is 334 - 24 = 310."

    Those two subtrahends are its own Rec. 1 entries, so this heuristic inherits
    whatever Rec. 1 carries.
    """
    if p.l != 5:
        return None
    base = comp_reconciliation1(p, variables=variables)
    if base is None:
        return None
    return base - (p.l + 1) * math.log2(p.q)


def comp_ks(p: SnovaParams) -> float:
    """Eq. (5.32): q^(lv - lo) * (2 (log2 q)^2 + log2 q)."""
    return (p.l * p.v - p.l * p.o) * math.log2(p.q) + math.log2(gate_factor(p.q))


def comp_intersection(p: SnovaParams) -> float | None:
    """Eqs. (5.35) and (5.36), Beullens' intersection attack over F_q.

    For v < 2o, eq. (5.35) with M = 4 l^2 o - 2l equations in
    N = 2lv - lo + 1 variables. For v >= 2o the intersection is not guaranteed
    to exist and eq. (5.36) adds the guessing factor q^(lv - 2lo + 1 + k).
    """
    M = 4 * p.l**2 * p.o - 2 * p.l
    factor = math.log2(gate_factor(p.q))

    if p.v < 2 * p.o:
        N = 2 * p.l * p.v - p.l * p.o + 1
        res = mq_hybrid(N, M, p.q)
        if res is None:
            return None
        return log2_int(res[0]) + factor

    N = p.l * p.n
    best: float | None = None
    for k in range(0, N):
        res = mq_hybrid(N - k + 1, M, p.q)
        if res is None:
            continue
        cost = (p.l * p.v - 2 * p.l * p.o + 1 + k) * math.log2(p.q) + log2_int(res[0]) + factor
        if best is None or cost < best:
            best = cost
    return best


def lifting_c(p: SnovaParams) -> int:
    """c = min{ a | a^2 m > a v }, Sec. 5.3.4 -- the smallest number of oil
    vectors making the lifted reconciliation subsystem overdetermined."""
    a = 1
    while a * a * p.m <= a * p.v:
        a += 1
    return a


def comp_lifting_reconciliation(p: SnovaParams, variables: str = "spec") -> float | None:
    """Eq. (5.37): MQ_Hybrid(cv, c^2 m, q^l) * (2 (log2 q^l)^2 + log2 q^l).

    As with :func:`comp_reconciliation1`, the published Table 10 column is
    reproduced exactly at all eleven parameter sets only with one variable more
    than the printed formula, here ``cv + 1``. ``variables="published"``
    selects that reading.
    """
    c = lifting_c(p)
    Q = p.q**p.l
    extra = 1 if variables == "published" else 0
    res = mq_hybrid(c * p.v + extra, c * c * p.m, Q)
    if res is None:
        return None
    return log2_int(res[0]) + math.log2(gate_factor(Q))


def comp_lifting_ks(p: SnovaParams) -> float:
    """Eq. (5.38): (q^l)^(v - o) * (2 (log2 q^l)^2 + log2 q^l)."""
    Q = p.q**p.l
    return (p.v - p.o) * math.log2(Q) + math.log2(gate_factor(Q))


def comp_lifting_intersection(p: SnovaParams, inner_field: str = "spec") -> float | None:
    """Eqs. (5.39)-(5.41), the intersection attack on the lifted (v, o, q^l)-UOV.

    For v < 2o, eq. (5.39) with M = 4m - 2 and N = n - (2o - v).

    For v >= 2o, eq. (5.41) as printed reads

        min_k (q^l)^(v - 2o + 1 + k + c) * MQ_Hybrid(N - k + 1, M, q)
              * (2 (log2 q^l)^2 + log2 q^l)

    with N = min{n, 4m - 2}, M = 4m - 2, c = max{n - 4m + 2, 0}. Note that the
    field inside MQ_Hybrid is printed as ``q`` while every other field in the
    lifted section is ``q^l``; eq. (5.39) two lines earlier uses ``q^l`` for the
    same quantity.

    ``inner_field="spec"`` uses ``q`` as printed; ``inner_field="lifted"`` uses
    ``q^l``, the reading consistent with the rest of Sec. 5.3.6.
    """
    Q = p.q**p.l
    factor = math.log2(gate_factor(Q))
    M = 4 * p.m - 2

    if p.v < 2 * p.o:
        N = p.n - (2 * p.o - p.v)
        res = mq_hybrid(N, M, Q)
        if res is None:
            return None
        return log2_int(res[0]) + factor

    N = min(p.n, 4 * p.m - 2)
    c = max(p.n - 4 * p.m + 2, 0)
    inner_q = p.q if inner_field == "spec" else Q
    best: float | None = None
    for k in range(0, N):
        res = mq_hybrid(N - k + 1, M, inner_q)
        if res is None:
            continue
        cost = (p.v - 2 * p.o + 1 + k + c) * math.log2(Q) + log2_int(res[0]) + factor
        if best is None or cost < best:
            best = cost
    return best
