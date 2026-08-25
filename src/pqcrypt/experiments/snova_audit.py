"""Audit the SNOVA Round-2 specification's published security tables.

Recomputes every entry of Tables 8, 9 and 10 from the formulas printed in
Section 5 of the specification, and reports where the recomputation agrees.

The central tool is :func:`offset_bracket`. The specification reports
complexities as integers, so a column reproduced only up to a constant
multiplicative factor cannot be diagnosed row by row -- the rounding hides it.
But a *constant* factor is sharply falsifiable across eleven parameter sets at
once: if the published integer for every set is ``floor(computed + c)`` for a
single ``c``, then the eleven constraints

    s_i <= y_i + c < s_i + 1

intersect in an interval of width strictly below 1, pinning ``c`` far more
tightly than any one row could. An interval containing 0 means the column is
reproduced; an interval containing log2(q) but not 0 means the published
numbers carry exactly one extra factor of q relative to the printed formula.

Run with ``python -m pqcrypt.experiments.snova_audit``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from ..snova_estimates import (
    NIST_LEVEL_GATES,
    SNOVA_ROUND2_SETS,
    SPEC_REC2_HEURISTIC,
    SPEC_TABLE_8,
    SPEC_TABLE_9,
    SPEC_TABLE_10,
    SnovaParams,
    comp_collision,
    comp_direct,
    comp_forgery1,
    comp_intersection,
    comp_ks,
    comp_lifting_intersection,
    comp_lifting_ks,
    comp_lifting_reconciliation,
    comp_mlc,
    comp_rec2_heuristic,
    comp_reconciliation1,
)

__all__ = [
    "ColumnAudit",
    "offset_bracket",
    "audit_column",
    "audit_all",
    "COLUMNS",
    "REPRODUCING",
    "duplicate_liftint_rows",
    "security_summary",
]


#: Column name -> (formula exactly as printed in Section 5, its published table).
COLUMNS: dict[str, tuple] = {
    "Direct": (comp_direct, SPEC_TABLE_8),
    "Collision": (comp_collision, SPEC_TABLE_8),
    "MLC": (comp_mlc, SPEC_TABLE_8),
    "Forgery1": (comp_forgery1, SPEC_TABLE_8),
    "Rec1": (comp_reconciliation1, SPEC_TABLE_9),
    "KS": (comp_ks, SPEC_TABLE_9),
    "Int": (comp_intersection, SPEC_TABLE_9),
    "LiftRec": (comp_lifting_reconciliation, SPEC_TABLE_10),
    "LiftKS": (comp_lifting_ks, SPEC_TABLE_10),
    "LiftInt": (comp_lifting_intersection, SPEC_TABLE_10),
}

#: For the three columns the printed formula does not reproduce, the reading
#: that does, found by sweeping the plausible alternatives.
REPRODUCING: dict[str, tuple] = {
    "Rec1": (
        lambda p: comp_reconciliation1(p, variables="published"),
        "lv + 2 variables (the text says lv + 1)",
    ),
    "LiftRec": (
        lambda p: comp_lifting_reconciliation(p, variables="published"),
        "cv + 1 variables (eq. 5.37 says cv)",
    ),
    "LiftInt": (
        lambda p: comp_lifting_intersection(p, inner_field="lifted"),
        "field q^l inside MQ_Hybrid (eq. 5.41 prints q)",
    ),
}


def offset_bracket(
    computed: list[float], published: list[int], mode: str = "floor"
) -> tuple[float, float] | None:
    """The interval of additive log2 offsets consistent with every row.

    Args:
        computed: recomputed log2(gates), one per parameter set.
        published: the specification's integers, in the same order.
        mode: ``"floor"`` if the specification truncates, ``"round"`` if it
            rounds to nearest.

    Returns:
        ``(lo, hi)`` meaning ``lo <= c < hi``, or ``None`` if no single constant
        explains every row -- which itself says the discrepancy is not a
        constant factor.
    """
    if not computed:
        return None
    if mode == "floor":
        lows = [s - y for y, s in zip(computed, published)]
        highs = [s - y + 1.0 for y, s in zip(computed, published)]
    else:
        lows = [s - y - 0.5 for y, s in zip(computed, published)]
        highs = [s - y + 0.5 for y, s in zip(computed, published)]
    lo, hi = max(lows), min(highs)
    return (lo, hi) if lo < hi else None


@dataclass
class ColumnAudit:
    """The result of auditing one attack column across all parameter sets."""

    name: str
    params: list[SnovaParams] = field(default_factory=list)
    computed: list[float] = field(default_factory=list)
    published: list[int] = field(default_factory=list)
    missing: list[SnovaParams] = field(default_factory=list)

    @property
    def exact_matches(self) -> int:
        return sum(1 for y, s in zip(self.computed, self.published) if math.floor(y) == s)

    @property
    def bracket_floor(self) -> tuple[float, float] | None:
        return offset_bracket(self.computed, self.published, "floor")

    @property
    def reproduced(self) -> bool:
        b = self.bracket_floor
        return b is not None and b[0] <= 0.0 < b[1]

    def verdict(self, q: int = 16) -> str:
        b = self.bracket_floor
        if b is None:
            return "NOT a constant offset -- the rows disagree with each other"
        lo, hi = b
        if lo <= 0.0 < hi:
            return "reproduced (offset 0 admissible)"
        lgq = math.log2(q)
        if lo <= lgq < hi:
            return f"exactly one extra factor of q (log2 q = {lgq:g} lies in the bracket)"
        return f"constant offset pinned to [{lo:.3f}, {hi:.3f}), no natural value"


def audit_column(name: str, fn=None) -> ColumnAudit:
    """Recompute one column at all eleven parameter sets and bracket the offset."""
    printed_fn, table = COLUMNS[name]
    fn = fn or printed_fn
    out = ColumnAudit(name=name)
    for p in SNOVA_ROUND2_SETS:
        key = (p.v, p.o, p.q, p.l)
        spec = table[key].get(name)
        got = fn(p)
        if spec is None or got is None:
            out.missing.append(p)
            continue
        out.params.append(p)
        out.computed.append(got)
        out.published.append(spec)
    return out


def audit_all() -> dict[str, ColumnAudit]:
    return {name: audit_column(name) for name in COLUMNS}


def duplicate_liftint_rows() -> list[tuple[SnovaParams, bool, bool]]:
    """Rows where published LiftInt equals published LiftRec, against whether
    the corrected LiftInt formula reproduces that row.

    The two coincide exactly, which identifies those entries as copies of the
    neighbouring column rather than computed values.
    """
    out = []
    for p in SNOVA_ROUND2_SETS:
        t = SPEC_TABLE_10[(p.v, p.o, p.q, p.l)]
        duplicate = t["LiftInt"] == t["LiftRec"]
        got = comp_lifting_intersection(p, inner_field="lifted")
        reproduced = got is not None and math.floor(got) == t["LiftInt"]
        out.append((p, duplicate, reproduced))
    return out


def security_summary() -> list[dict]:
    """Published vs corrected minimum over all attack columns, per parameter set."""
    rows = []
    for p in SNOVA_ROUND2_SETS:
        key = (p.v, p.o, p.q, p.l)
        published = {
            k: v
            for tbl in (SPEC_TABLE_8, SPEC_TABLE_9, SPEC_TABLE_10)
            for k, v in tbl[key].items()
            if v is not None
        }
        if key in SPEC_REC2_HEURISTIC:
            published["Rec2"] = SPEC_REC2_HEURISTIC[key]

        corrected: dict[str, float] = {}
        for name, (fn, _t) in COLUMNS.items():
            got = fn(p)
            if got is not None:
                corrected[name] = got
        # Forgery 2 and (for l < 5) Rec 2 are multi-degree estimates not
        # recomputed here; carry the published value so the minimum is honest.
        for name in ("Forgery2", "Rec2"):
            val = published.get(name)
            if val is not None and name not in corrected:
                corrected[name] = float(val)
        if p.l == 5:
            h = comp_rec2_heuristic(p)
            if h is not None:
                corrected["Rec2"] = h

        pub_name = min(published, key=lambda k: published[k])
        cor_name = min(corrected, key=lambda k: corrected[k])
        rows.append(
            {
                "params": p,
                "requirement": NIST_LEVEL_GATES[p.security_level],
                "published_min": published[pub_name],
                "published_col": pub_name,
                "corrected_min": corrected[cor_name],
                "corrected_col": cor_name,
            }
        )
    return rows


def _fmt(b: tuple[float, float] | None) -> str:
    return "none" if b is None else f"[{b[0]:+.3f}, {b[1]:+.3f})"


def main() -> None:
    bar = "=" * 92
    print(bar)
    print("SNOVA Round-2 specification: independent recomputation of Tables 8, 9 and 10")
    print(bar)

    results = audit_all()

    print("\n--- Formulas exactly as printed in Section 5 " + "-" * 47)
    for name, res in results.items():
        print(f"\n{name:10s} {res.exact_matches:2d}/{len(res.published)} exact"
              f"   bracket {_fmt(res.bracket_floor):22s} {res.verdict()}")
        for p, y, s in zip(res.params, res.computed, res.published):
            flag = "" if math.floor(y) == s else "   <-- differs"
            print(f"    {p.label:18s} published {s:5d}   recomputed {y:9.3f}{flag}")

    print("\n--- The three columns that do not reproduce, under the reading that does "
          + "-" * 19)
    for name, (fn, why) in REPRODUCING.items():
        res = audit_column(name, fn)
        print(f"\n{name:10s} {res.exact_matches:2d}/{len(res.published)} exact"
              f"   bracket {_fmt(res.bracket_floor):22s} {why}")

    print("\n--- Lifting Intersection: the failures are exactly the duplicated entries "
          + "-" * 18)
    print(f"    {'params':18s} {'LiftRec':>8s} {'LiftInt':>8s} {'duplicate':>10s} {'reproduced':>11s}")
    for p, dup, rep in duplicate_liftint_rows():
        t = SPEC_TABLE_10[(p.v, p.o, p.q, p.l)]
        print(f"    {p.label:18s} {t['LiftRec']:8d} {t['LiftInt']:8d} "
              f"{str(dup):>10s} {str(rep):>11s}")

    print("\n--- Effect on the claimed NIST security level " + "-" * 46)
    print(f"    {'params':18s} {'SL':>3s} {'needs':>6s} {'published':>21s} {'corrected':>21s}  verdict")
    for row in security_summary():
        p = row["params"]
        pub = f"{row['published_min']:6.0f} ({row['published_col']})"
        cor = f"{row['corrected_min']:8.2f} ({row['corrected_col']})"
        ok = "meets" if row["corrected_min"] >= row["requirement"] else "FAILS"
        print(f"    {p.label:18s} {p.security_level:>3s} {row['requirement']:6d} "
              f"{pub:>21s} {cor:>21s}  {ok}")


if __name__ == "__main__":
    main()
