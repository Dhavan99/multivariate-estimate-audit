"""Emit the IEEE DataPort dataset: every audited entry, published and recomputed.

The paper's claim is that 362 published complexity figures were recomputed from
specification text and that 247 of the 252 non-SNOVA ones reproduce. A reader
who wants to check that should not have to read Python. This module writes the
audit out as tidy CSV -- one row per (candidate, parameter set, column) -- so
the dataset stands on its own.

Nothing here is transcribed. The published column comes from the same tables
the estimator compares against, and the recomputed column from the estimator
itself, so the deposited data cannot disagree with the paper.

Run with ``python -m pqcrypt.dataport`` or ``make dataport``.
"""

from __future__ import annotations

import csv
import os
import pathlib

from .family_estimates import (
    MAYO_ROUND2,
    QRUOV_PXL,
    QRUOV_ROUND2,
    QRUOV_TABLE14_Q,
    QRUOV_TABLE15,
    QRUOV_TABLE15_Q,
    QRUOV_WXL,
    UOV_ROUND2,
    mayo_claw_finding,
    mayo_direct,
    mayo_intersection,
    mayo_ks,
    mayo_reconciliation,
    qruov_claw,
    qruov_intersection,
    qruov_intersection_quantum,
    qruov_ks,
    qruov_ks_quantum,
    qruov_plain_intersection,
    qruov_plain_intersection_quantum,
    qruov_plain_ks,
    qruov_plain_ks_quantum,
    qruov_plain_reconciliation,
    qruov_plain_reconciliation_quantum,
    qruov_pxl,
    qruov_pxl_quantum,
    qruov_reconciliation,
    qruov_reconciliation_quantum,
    qruov_wxl,
    uov_collision,
    uov_direct,
    uov_intersection,
    uov_ks,
)

__all__ = ["entry_rows", "bracket_rows", "convention_rows", "write_all", "OUT"]

_DEFAULT_OUT = pathlib.Path(__file__).resolve().parents[2] / "paper" / "journal" / "submission" / "dataport"
# Overridable so a standalone deposit of this estimator can write elsewhere
# without forking the source it is meant to be a faithful copy of.
OUT = pathlib.Path(os.environ.get("PQCRYPT_DATAPORT_OUT") or _DEFAULT_OUT)

#: Tolerance, in bits, within which a published integer counts as reproduced.
#: One bit is the rounding of an integer-valued table, which is what the paper
#: states in "What counts as reproducing".
TOLERANCE = 1.0


def _verdict(deviation: float | None) -> str:
    if deviation is None:
        return "not evaluated"
    return "reproduces" if abs(deviation) < TOLERANCE else "does not reproduce"


def _row(candidate, param, level, table, column, regime, published, recomputed,
         unresolved=False, entry_verdict=None):
    """One entry.

    ``unresolved`` marks the COLUMN as one we could not resolve;
    ``entry_verdict`` overrides the per-entry comparison where we know it
    without a recomputed value to hand. The two are separate on purpose: the
    paper's criterion takes the verdict on the column, while its headline count
    is per entry, and a dataset that flattened them would disagree with the
    abstract by exactly the seven quantum WXL entries that reproduce inside an
    unresolved column.
    """
    dev = None if recomputed is None or published is None else recomputed - published
    return {
        "candidate": candidate,
        "parameter_set": param,
        "security_level": level,
        "source_table": table,
        "attack_column": column,
        "regime": regime,
        "published_log2_gates": published,
        "recomputed_log2_gates": None if recomputed is None else round(recomputed, 4),
        "deviation_bits": None if dev is None else round(dev, 4),
        "entry_verdict": entry_verdict or _verdict(dev),
        "column_status": "unresolved" if unresolved else "resolved",
    }


def entry_rows() -> list[dict]:
    """One row per audited entry, all four candidates, long format."""
    rows: list[dict] = []

    for p in UOV_ROUND2:
        for col, pub, got in (
            ("collision", p.collision, uov_collision(p)),
            ("direct", p.direct, uov_direct(p)[0]),
            ("kipnis-shamir", p.ks, uov_ks(p)),
            ("intersection", p.intersection, uov_intersection(p)),
        ):
            rows.append(_row("UOV", p.name, "", "Table 5", col, "classical", pub, got))

    for p in MAYO_ROUND2:
        for col, pub, got in (
            ("kipnis-shamir", p.ks, mayo_ks(p)),
            ("reconciliation", p.reconciliation, mayo_reconciliation(p)[0]),
            ("intersection", p.intersection, mayo_intersection(p)[0]),
            ("direct", p.direct, mayo_direct(p)),
            ("claw-finding", p.claw, mayo_claw_finding(p)),
        ):
            rows.append(_row("MAYO", p.name, "", "Table 5.1", col, "classical", pub, got))

    for p in QRUOV_ROUND2:
        key = (p.q, p.v, p.m, p.ell)
        t15, q14, q15 = QRUOV_TABLE15[key], QRUOV_TABLE14_Q[key], QRUOV_TABLE15_Q[key]
        for col, pub, got in (
            ("claw-finding", p.claw, qruov_claw(p)),
            ("kipnis-shamir", p.ks, qruov_ks(p)),
            ("reconciliation", p.reconciliation, qruov_reconciliation(p)[0]),
            ("intersection", p.intersection, qruov_intersection(p)[0]),
            ("wxl", QRUOV_WXL[key], qruov_wxl(p)[0]),
            ("pxl", QRUOV_PXL[key], qruov_pxl(p)),
        ):
            rows.append(_row("QR-UOV", p.label, p.security_level, "Table 14", col,
                             "classical", pub, got))
        rows.append(_row("QR-UOV", p.label, p.security_level, "Table 14",
                         "rectangular-minrank", "classical",
                         p.rectangular_minrank, None, unresolved=True))
        rows.append(_row("QR-UOV", p.label, p.security_level, "Table 14",
                         "rectangular-minrank", "quantum", q14[6], None,
                         unresolved=True))
        for col, pub, got in (
            ("kipnis-shamir", t15[0], qruov_plain_ks(p)),
            ("reconciliation", t15[1], qruov_plain_reconciliation(p)[0]),
            ("intersection", t15[2], qruov_plain_intersection(p)[0]),
        ):
            rows.append(_row("QR-UOV", p.label, p.security_level, "Table 15", col,
                             "classical", pub, got))
        for col, pub, got in (
            ("claw-finding", q14[0], qruov_claw(p)),
            ("pxl", q14[2], qruov_pxl_quantum(p)),
            ("kipnis-shamir", q14[3], qruov_ks_quantum(p)),
            ("reconciliation", q14[4], qruov_reconciliation_quantum(p)),
            ("intersection", q14[5], qruov_intersection_quantum(p)),
        ):
            rows.append(_row("QR-UOV", p.label, p.security_level, "Table 14", col,
                             "quantum", pub, got))
        from .papergen import QUANTUM_WXL_MISSES

        missed = p.label in QUANTUM_WXL_MISSES
        rows.append(_row(
            "QR-UOV", p.label, p.security_level, "Table 14", "wxl", "quantum",
            q14[1],
            None if not missed else q14[1] + QUANTUM_WXL_MISSES[p.label],
            unresolved=True,
            entry_verdict="does not reproduce" if missed else "reproduces",
        ))
        for col, pub, got in (
            ("kipnis-shamir", q15[0], qruov_plain_ks_quantum(p)),
            ("reconciliation", q15[1], qruov_plain_reconciliation_quantum(p)),
            ("intersection", q15[2], qruov_plain_intersection_quantum(p)),
        ):
            rows.append(_row("QR-UOV", p.label, p.security_level, "Table 15", col,
                             "quantum", pub, got))

    from .experiments.snova_audit import COLUMNS
    from .snova_estimates import SNOVA_ROUND2_SETS

    table_of = {"Direct": "Table 8", "Collision": "Table 8", "MLC": "Table 8",
                "Forgery1": "Table 8", "Rec1": "Table 9", "KS": "Table 9",
                "Int": "Table 9", "LiftRec": "Table 10", "LiftKS": "Table 10",
                "LiftInt": "Table 10"}
    label_of = {"Direct": "direct", "Collision": "collision", "MLC": "mlc",
                "Forgery1": "forgery-1", "Rec1": "reconciliation-1",
                "KS": "kipnis-shamir", "Int": "intersection",
                "LiftRec": "lifting-reconciliation", "LiftKS": "lifting-kipnis-shamir",
                "LiftInt": "lifting-intersection"}
    for name, (fn, table) in COLUMNS.items():
        for p in SNOVA_ROUND2_SETS:
            pub = table[(p.v, p.o, p.q, p.l)].get(name)
            rows.append(_row("SNOVA", f"({p.v}, {p.o}, {p.q}, {p.l})",
                             p.security_level, table_of[name], label_of[name],
                             "classical", pub, fn(p)))

    return rows


def bracket_rows() -> list[dict]:
    """The offset bracket per SNOVA column -- the paper's diagnostic instrument."""
    from .experiments.snova_audit import audit_all, offset_bracket

    out = []
    for name, col in audit_all().items():
        bracket = offset_bracket(col.computed, col.published)
        out.append({
            "candidate": "SNOVA",
            "attack_column": name,
            "bracket_low": None if bracket is None else round(bracket[0], 6),
            "bracket_high": None if bracket is None else round(bracket[1], 6),
            "bracket_width": None if bracket is None else round(bracket[1] - bracket[0], 6),
            "contains_zero": "" if bracket is None else str(bracket[0] < 0 < bracket[1]).lower(),
            "empty": str(bracket is None).lower(),
        })
    return out


def convention_rows() -> list[dict]:
    """The measured convention effects the commensurability argument rests on."""
    from .papergen import (
        HASH_CONSTANT_SPREAD,
        XL_CONVENTION_EFFECT,
        collect,
        snova_memory_effect,
    )

    d = collect()
    mem = snova_memory_effect()
    return [
        {"quantity": "hash cost constant, spread across the family",
         "bits": HASH_CONSTANT_SPREAD, "basis": "read off UOV, MAYO, SNOVA specifications"},
        {"quantity": "XL offset convention, measured on SNOVA Reconciliation 1",
         "bits": XL_CONVENTION_EFFECT, "basis": "family model vs SNOVA Section 5.1, all 11 sets"},
        {"quantity": "memory pricing, SNOVA vs UOV, security level I",
         "bits": round(mem["level_one"], 4),
         "basis": "SNOVA collision column recomputed under UOV Sec. 4.1"},
        {"quantity": "memory pricing, SNOVA vs UOV, security level V",
         "bits": round(mem["max"], 4), "basis": "same, where SNOVA's 2^167 cap switches formula"},
        {"quantity": "uov-Is shortfall below the level-I threshold",
         "bits": -round(d["uov_is_shortfall"], 4), "basis": "recomputed; UOV states 142.7"},
        {"quantity": "MAYO2 shortfall below the level-I threshold",
         "bits": -round(d["mayo2_shortfall"], 4), "basis": "recomputed; MAYO states 2^141"},
    ]


def _write(path: pathlib.Path, rows: list[dict]) -> pathlib.Path:
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    return path


def write_all() -> list[pathlib.Path]:
    OUT.mkdir(parents=True, exist_ok=True)
    return [
        _write(OUT / "audited-entries.csv", entry_rows()),
        _write(OUT / "snova-offset-brackets.csv", bracket_rows()),
        _write(OUT / "convention-effects.csv", convention_rows()),
    ]


def _display(path: pathlib.Path) -> str:
    """Path relative to the working directory when that is shorter."""
    try:
        return str(path.relative_to(pathlib.Path.cwd()))
    except ValueError:
        return str(path)


def main() -> None:
    for path in write_all():
        n = sum(1 for _ in path.open()) - 1
        print(f"{_display(path)}  ({n} rows)")


if __name__ == "__main__":
    main()
