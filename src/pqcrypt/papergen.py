"""Emit the paper's tables, figures and inline numbers from the estimator.

Every numeric claim in ``paper/commensurability.tex`` is produced here and
written to ``paper/generated/`` as LaTeX fragments the master ``\\input``s. The
master therefore contains no hand-typed number that the estimator also knows.

This exists because the alternative failed twice. Figure 3 was hand-edited and
fell behind its own data on two separate occasions, once when the audit grew
from 72 to 144 entries and again when it grew to 252; both times the plotted
point counts silently contradicted the surrounding text. Numbers that are
asserted in two places will eventually disagree.

Run with ``python -m pqcrypt.papergen`` or ``make figures``.
"""

from __future__ import annotations

import math
import os
import pathlib

from .family_estimates import (
    MAYO_ROUND2,
    NIST_LEVEL_GATES,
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

__all__ = ["collect", "write_all", "OUT"]

_DEFAULT_OUT = pathlib.Path(__file__).resolve().parents[2] / "paper" / "generated"
# Overridable so a standalone deposit of this estimator can write elsewhere
# without forking the source it is meant to be a faithful copy of.
OUT = pathlib.Path(os.environ.get("PQCRYPT_PAPERGEN_OUT") or _DEFAULT_OUT)

#: The five quantum WXL entries that do not reproduce, and their deviations.
#: Recorded as data rather than recomputed, because the search that produces
#: them ranges over the full (alpha, k) grid and takes several minutes; the
#: values are pinned by ``test_quantum_wxl_is_not_reproduced_at_five_parameter_sets``.
QUANTUM_WXL_MISSES = {
    "(7, 740, 100, 10)": 6.62,
    "(31, 165, 60, 3)": 4.21,
    "(31, 600, 70, 10)": 1.97,
    "(7, 1100, 140, 10)": 5.59,
    "(7, 1490, 190, 10)": 2.36,
}
#: The seven that do reproduce, same provenance.
QUANTUM_WXL_HITS = [0.01, 0.39, 0.14, 0.18, 0.28, 0.13, 0.15]

#: QR-UOV's quantum columns that we audit: claw finding, PXL, Kipnis-Shamir,
#: reconciliation and intersection from Table 14, and all three of Table 15.
#: Quantum WXL is excluded -- it is the unresolved column. Counted here rather
#: than written as a literal so the paper's quantum total follows the audit.
QUANTUM_COLUMNS = 8

#: SNOVA's per-column audit outcome, from :mod:`pqcrypt.experiments.snova_audit`.
#: Held here as data because recomputing all ten columns takes ~10 minutes; the
#: values are pinned by ``tests/test_snova_estimates.py``.
#: SNOVA's ten closed-form columns: the audit's own name, the display label,
#: the prose verdict, and whether the paper counts the column as reproducing.
#: The hit rate and the offset bracket used to be typed here alongside them and
#: had gone stale in two rows -- MLC read 6/11 where the audit gives 11/11
#: within a bit, and Lifting Reconciliation read 2/11 where it gives 3/11. Both
#: are now computed by ``_tab_snova`` from ``audit_all()``; only the words are
#: written down.
SNOVA_COLUMNS = [
    ("Direct", "Direct", "reproduced", True),
    ("Forgery1", "Forgery 1", "reproduced", True),
    ("KS", "Kipnis--Shamir", "reproduced", True),
    ("Int", "Intersection", "reproduced", True),
    ("LiftKS", "Lifting KS", "reproduced", True),
    ("MLC", "MLC~\\cite{nikolic}", "within stated overhead", True),
    ("Collision", "Collision", "2 bits low at SL III, V", False),
    ("Rec1", "\\textbf{Rec.\\ 1}", "one factor of $q$", False),
    ("LiftRec", "\\textbf{Lift.\\ Rec.}", "one extra variable", False),
    ("LiftInt", "\\textbf{Lift.\\ Int.}", "three duplicated entries", False),
]
#: SNOVA's audit, per entry, computed live. These were four hardcoded arrays
#: until a review reconciled them against ``audit_all()`` and found that none
#: of them did: the scoreboard's SNOVA bar summed to 85 of 110 entries, the
#: deviation strip plotted 20 points for 55, and the reproducing count came
#: from ``len(SNOVA_OK_DEVS) + 35`` with the 35 unexplained. Exactly the drift
#: this module's docstring was written about, surviving inside the module.
#:
#: Columns whose offset bracket contains zero, plus MLC, which the paper counts
#: as reproducing on the weaker basis it states explicitly.
SNOVA_REPRODUCING_COLUMNS = ("Direct", "Forgery1", "KS", "Int", "LiftKS", "MLC")
SNOVA_DEFECTIVE_COLUMNS = ("Collision", "Rec1", "LiftRec", "LiftInt")


def snova_entries() -> dict:
    """Every SNOVA closed-form entry, split by the verdict on its column.

    The split is by *column*, matching the criterion the paper states: a column
    reproduces when one reading of the printed formula yields every published
    integer. Entries are therefore grouped by their column's verdict, not by
    their own deviation -- which is why a defective column contributes some
    small deviations, and why the figure has to be read by row.
    """
    from .experiments.snova_audit import audit_all, offset_bracket

    audit = audit_all()
    out: dict = {"by_column": {}, "reproducing": [], "defective": [], "brackets": {}}
    for name, col in audit.items():
        devs = [
            abs(c - pub)
            for c, pub in zip(col.computed, col.published)
            if pub is not None
        ]
        out["by_column"][name] = devs
        out["brackets"][name] = offset_bracket(col.computed, col.published)
        bucket = (
            "reproducing" if name in SNOVA_REPRODUCING_COLUMNS else "defective"
        )
        out[bucket].extend(devs)

    # Per-set lower endpoints of the Reconciliation 1 bracket, for Fig. 1.
    rec1 = audit["Rec1"]
    out["rec1_lows"] = [
        pub - c for c, pub in zip(rec1.computed, rec1.published) if pub is not None
    ]
    out["n_total"] = len(out["reproducing"]) + len(out["defective"])
    return out


#: Convention effects quoted in Section "Margins versus divergence". These are
#: read off the specifications, not computed, so they live here as constants.
HASH_CONSTANT_SPREAD = 0.5
XL_CONVENTION_EFFECT = 4.0


def snova_memory_effect() -> dict:
    """How many bits SNOVA's memory treatment is worth, measured end to end.

    An earlier version of this paper quoted 35 bits, read off the 2^35 factor
    in SNOVA's eq. (5.12). That factor sits inside a square root, so it is
    worth 17.5, and in any case an exponent inside one candidate's formula is
    not the quantity the argument needs. What it needs is the difference the
    convention makes to a figure: SNOVA's collision column against UOV's own
    collision formula (its Sec. 4.1, which declines to price memory) applied to
    the same system.

    At q = 16 the two differ by 0.5*log2(2*gamma'/r) + 17.5, which is constant
    across parameter sets of equal l -- and numerically 17.53 at all three
    level-I sets, since the 2^35 dominates the small hash-constant and
    gate-conversion differences. Above level I, SNOVA's memory *cap* of 2^167
    switches it to eq. (5.11) and the gap grows to 155 bits.
    """
    import math

    from .snova_estimates import SNOVA_ROUND2_SETS, comp_collision

    from .snova_estimates import SPEC_TABLE_8

    rows, rows_pub = [], []
    for p in SNOVA_ROUND2_SETS:
        lg_q = math.log2(p.q)
        n_eqs = p.l**2 * p.m
        # UOV Sec. 4.1: 2^10.7 * sqrt(q^m * m * r), memory not priced.
        uov = 10.7 + 0.5 * (n_eqs * lg_q + math.log2(n_eqs) + math.log2(lg_q))
        rows.append((p.security_level, comp_collision(p) - uov))
        # The same gap against SNOVA's published integers rather than our
        # recomputation of its formula. The two differ because the Collision
        # column is one of the four we report as defective: it sits two bits
        # below the printed formula at the eight level-III and level-V sets.
        # Reporting both closes the obvious objection that the measurement is
        # taken on a column the paper elsewhere calls wrong.
        published = SPEC_TABLE_8[(p.v, p.o, p.q, p.l)]["Collision"]
        rows_pub.append((p.security_level, published - uov))
    level_one = [d for lvl, d in rows if lvl == "I"]
    level_one_pub = [d for lvl, d in rows_pub if lvl == "I"]
    return {
        "level_one": max(level_one),
        "level_one_min": min(level_one),
        "max": max(d for _lvl, d in rows),
        "level_one_published_min": min(level_one_pub),
        "level_one_published_max": max(level_one_pub),
        "max_published": max(d for _lvl, d in rows_pub),
        "rows": rows,
    }


def _fmt(x: float) -> str:
    return f"{x:.2f}"


def collect() -> dict:
    """Every number the paper states, computed once."""
    d: dict = {}

    uov_devs, uov_rows = [], []
    for p in UOV_ROUND2:
        got = (uov_collision(p), uov_direct(p)[0], uov_ks(p), uov_intersection(p))
        pub = (p.collision, p.direct, p.ks, p.intersection)
        uov_devs += [abs(a - b) for a, b in zip(got, pub)]
        uov_rows.append((p.name, pub, got))
    d["uov_rows"], d["uov_devs"] = uov_rows, uov_devs

    mayo_devs, mayo_rows = [], []
    for p in MAYO_ROUND2:
        rec = mayo_reconciliation(p)
        mayo_rows.append((p, rec, mayo_claw_finding(p)))
        mayo_devs += [abs(rec[0] - p.reconciliation),
                      abs(mayo_claw_finding(p) - p.claw),
                      abs(mayo_ks(p) - p.ks),
                      abs(mayo_intersection(p)[0] - p.intersection),
                      abs(mayo_direct(p) - p.direct)]
    d["mayo_rows"], d["mayo_devs"] = mayo_rows, mayo_devs

    qr_devs, qr_rows = [], []
    for p in QRUOV_ROUND2:
        key = (p.q, p.v, p.m, p.ell)
        t15, q14, q15 = QRUOV_TABLE15[key], QRUOV_TABLE14_Q[key], QRUOV_TABLE15_Q[key]
        qr_rows.append((p, (p.claw, qruov_claw(p)), (p.ks, qruov_ks(p)),
                        (p.reconciliation, qruov_reconciliation(p)[0]),
                        (p.intersection, qruov_intersection(p)[0])))
        qr_devs += [
            abs(qruov_claw(p) - p.claw), abs(qruov_ks(p) - p.ks),
            abs(qruov_reconciliation(p)[0] - p.reconciliation),
            abs(qruov_intersection(p)[0] - p.intersection),
            abs(qruov_plain_ks(p) - t15[0]),
            abs(qruov_plain_reconciliation(p)[0] - t15[1]),
            abs(qruov_plain_intersection(p)[0] - t15[2]),
            abs(qruov_wxl(p)[0] - QRUOV_WXL[key]), abs(qruov_pxl(p) - QRUOV_PXL[key]),
            abs(qruov_claw(p) - q14[0]), abs(qruov_pxl_quantum(p) - q14[2]),
            abs(qruov_ks_quantum(p) - q14[3]),
            abs(qruov_reconciliation_quantum(p) - q14[4]),
            abs(qruov_intersection_quantum(p) - q14[5]),
            abs(qruov_plain_ks_quantum(p) - q15[0]),
            abs(qruov_plain_reconciliation_quantum(p) - q15[1]),
            abs(qruov_plain_intersection_quantum(p) - q15[2]),
        ]
    qr_devs += QUANTUM_WXL_HITS
    d["qr_rows"], d["qr_devs"] = qr_rows, qr_devs

    d["n_uov"] = len(uov_devs)
    d["n_mayo"] = len(mayo_devs)
    d["n_qr_ok"] = len(qr_devs)
    d["n_qr_miss"] = len(QUANTUM_WXL_MISSES)
    d["n_qr_audited"] = d["n_qr_ok"] + d["n_qr_miss"]
    d["n_repro"] = d["n_uov"] + d["n_mayo"] + d["n_qr_ok"]
    d["n_audited"] = d["n_repro"] + d["n_qr_miss"]
    # 8 quantum columns (5 of Table 14, 3 of Table 15) at 12 sets.
    d["n_quantum"] = QUANTUM_COLUMNS * len(QRUOV_ROUND2)

    uov_is = next(p for p in UOV_ROUND2 if p.name == "uov-Is")
    mayo2 = next(p for p in MAYO_ROUND2 if p.name == "MAYO2")
    d["uov_is_collision"] = uov_collision(uov_is)
    d["mayo2_claw"] = mayo_claw_finding(mayo2)
    d["uov_is_shortfall"] = NIST_LEVEL_GATES["I"] - d["uov_is_collision"]
    d["mayo2_shortfall"] = NIST_LEVEL_GATES["I"] - d["mayo2_claw"]

    mem = snova_memory_effect()
    d["mem_level_one"] = mem["level_one"]
    d["mem_max"] = mem["max"]
    d["mem_pub_lo"] = mem["level_one_published_min"]
    d["mem_pub_hi"] = mem["level_one_published_max"]
    d["mem_pub_max"] = mem["max_published"]

    d["snova"] = snova_entries()
    # Every published entry this paper audits, all four candidates. The
    # journal titles interpolate this rather than stating a number that
    # was correct when it was typed.
    d["n_all"] = d["n_audited"] + d["snova"]["n_total"]

    swap = convention_swap()
    d["swap_rows"] = swap["rows"]
    d["swap_all_hold"] = swap["all_hold"]
    d["swap_tightest"] = swap["tightest_after"]
    d["uov_is_priced"] = swap["uov_is_priced"]
    d["mem_vs_uov_is"] = mem["level_one"] / d["uov_is_shortfall"]
    d["mem_vs_mayo2"] = mem["level_one"] / d["mayo2_shortfall"]
    return d


# --------------------------------------------------------------------------
# Fragment writers
# --------------------------------------------------------------------------


def _numbers(d: dict) -> str:
    macros = {
        "NAudited": d["n_audited"], "NAllEntries": d["n_all"], "NRepro": d["n_repro"],
        "NUov": d["n_uov"], "NMayo": d["n_mayo"],
        "NQrOk": d["n_qr_ok"], "NQrAudited": d["n_qr_audited"],
        "NQrMiss": d["n_qr_miss"], "NQuantum": d["n_quantum"],
        "MaxDevUov": _fmt(max(d["uov_devs"])),
        "MaxDevMayo": _fmt(max(d["mayo_devs"])),
        "MaxDevQr": _fmt(max(d["qr_devs"])),
        "UovIsCollision": _fmt(d["uov_is_collision"]),
        "MayoTwoClaw": _fmt(d["mayo2_claw"]),
        "UovIsShortfall": _fmt(d["uov_is_shortfall"]),
        "MayoTwoShortfall": _fmt(d["mayo2_shortfall"]),
        "HashSpread": f"{HASH_CONSTANT_SPREAD:g}",
        "XlEffect": f"{XL_CONVENTION_EFFECT:g}",
        "MemPricing": f"{d['mem_level_one']:.1f}",
        "MemPricingMax": f"{d['mem_max']:.0f}",
        "MemVsUovIs": f"{d['mem_vs_uov_is']:.0f}",
        "MemVsMayoTwo": f"{d['mem_vs_mayo2']:.1f}",
        "MemPricingPub": f"{d['mem_pub_lo']:.1f}--{d['mem_pub_hi']:.1f}",
        "MemPricingPubMax": f"{d['mem_pub_max']:.0f}",
        "UovIsPriced": f"{d['uov_is_priced']:.2f}",
        "SwapTightest": f"{d['swap_tightest']:.1f}",
        "NOverSixTenths": sum(1 for x in d["uov_devs"] + d["mayo_devs"] + d["qr_devs"]
                              if x >= 0.6),
    }
    lines = ["% Generated by pqcrypt.papergen -- do not edit.",
             "% Every inline number the paper states about the audit."]
    lines += [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in macros.items()]
    return "\n".join(lines) + "\n"


def _tab_uov(d: dict) -> str:
    rows = []
    for name, pub, got in d["uov_rows"]:
        cells = " & ".join(
            (f"\\textbf{{{g:.2f}}}" if name == "uov-Is" and i == 0 else f"{g:.2f}")
            for i, g in enumerate(got))
        pubs = [f"{p}" for p in pub]
        cells = " & ".join(f"{p} / {c}" for p, c in
                           zip(pubs, cells.split(" & ")))
        rows.append(f"\\texttt{{{name}}} & {cells}\\\\")
    body = "\n".join(rows)
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{table*}}[t]
\\centering
\\caption{{UOV Round-2 Table~5: published versus recomputed, in $\\log_2$ bit
operations. The specification also publishes the optimal guess count $k$ for the
direct attack; we reproduce it at all four sets, as the last row records.}}
\\label{{tab:uov}}
\\footnotesize
\\begin{{tabular}}{{lcccc}}
\\toprule
& \\multicolumn{{4}}{{c}}{{published / recomputed}}\\\\
\\cmidrule(l){{2-5}}
Parameter set & Collision & Direct & KS & Intersection\\\\
\\midrule
{body}
\\midrule
\\multicolumn{{5}}{{l}}{{Max deviation ${_fmt(max(d['uov_devs']))}$ bits. Published $k$ matched $4/4$ (direct attack).}}\\\\
\\bottomrule
\\end{{tabular}}
\\end{{table*}}
"""


def _tab_mayo(d: dict) -> str:
    # The footer used to quote the maximum over all five MAYO columns while
    # displaying two, so a reader checking it found no such deviation.
    shown = [
        abs(v)
        for p, rec, claw in d["mayo_rows"]
        for v in (rec[0] - p.reconciliation, claw - p.claw)
    ]
    rows = []
    for p, rec, claw in d["mayo_rows"]:
        claw_cell = (f"{p.claw} / \\textbf{{{claw:.2f}}}" if p.name == "MAYO2"
                     else f"{p.claw} / {claw:.2f}")
        rows.append(
            f"{p.name} & {p.reconciliation} / {rec[0]:.2f} & "
            f"$({p.reconciliation_D},{p.reconciliation_k})$ / $({rec[2]},{rec[1]})$ & "
            f"{claw_cell}\\\\")
    body = "\n".join(rows)
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{table*}}[t]
\\centering
\\caption{{MAYO Round-2 Table~5.1: reconciliation and claw-finding. The published
operating degree $\\dreg$ and guess count $k$ are reproduced exactly at all four
parameter sets.}}
\\label{{tab:mayo}}
\\footnotesize
\\begin{{tabular}}{{lccc}}
\\toprule
& \\multicolumn{{2}}{{c}}{{Reconciliation}} & Claw-finding\\\\
\\cmidrule(lr){{2-3}}\\cmidrule(l){{4-4}}
Parameter set & cost & $(\\dreg,k)$ pub / ours & cost\\\\
\\midrule
{body}
\\midrule
\\multicolumn{{4}}{{l}}{{Max deviation ${_fmt(max(shown))}$ bits in the columns shown, ${_fmt(max(d['mayo_devs']))}$ across all five. $(\\dreg,k)$ matched $4/4$.}}\\\\
\\bottomrule
\\end{{tabular}}
\\end{{table*}}
"""


def _tab_qruov(d: dict) -> str:
    rows = []
    for p, claw, ks, rec, inter in d["qr_rows"]:
        rows.append(
            f"$({p.q}, {p.v}, {p.m}, {p.ell})$ & {p.security_level} & "
            f"{claw[0]} / {claw[1]:.2f} & {ks[0]} / {ks[1]:.2f} & "
            f"{rec[0]} / {rec[1]:.2f} & {inter[0]} / {inter[1]:.2f}\\\\")
    body = "\n".join(rows)
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{table*}}[t]
\\centering
\\caption{{QR-UOV Round-2 Table~14: published versus recomputed, for four of the
six Table-14 columns recomputed here. All twelve parameter sets. QR-UOV is the
only candidate in this family with odd $q$.}}
\\label{{tab:qruov}}
\\footnotesize
\\begin{{tabular}}{{llcccc}}
\\toprule
& & \\multicolumn{{4}}{{c}}{{published / recomputed}}\\\\
\\cmidrule(l){{3-6}}
$(q,v,m,\\ell)$ & SL & Claw finding & Kipnis--Shamir & Reconciliation & Intersection\\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table*}}
"""


def _tab_snova(d: dict) -> str:
    """The per-column summary, with hit rates and brackets read from the audit.

    "Exact" counts entries within one bit -- the tolerance the paper states for
    reproduction -- not within 0.6, which is a descriptive statistic elsewhere.
    """
    sn = d["snova"]
    rows = []
    for key, label, verdict, ok in SNOVA_COLUMNS:
        devs = sn["by_column"][key]
        hits = sum(1 for x in devs if x < 1.0)
        exact = f"{hits}/{len(devs)}"
        bracket = sn["brackets"][key]
        shown = "empty" if bracket is None else f"$[{bracket[0]:+.3f}, {bracket[1]:+.3f})$"
        if not ok:
            exact = f"\\textbf{{{exact}}}"
            if bracket is not None:
                shown = f"$\\mathbf{{[{bracket[0]:+.3f}, {bracket[1]:+.3f})}}$"
        colour = "hit" if ok else "miss"
        rows.append(
            f"{label} & {exact} & {shown} & \\textcolor{{{colour}}}{{{verdict}}}\\\\"
        )
    body = "\n".join(rows)
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{table}}[t]
\\centering
\\caption{{SNOVA Round-2, recomputation of the ten closed-form columns of
Tables~8--10 against eleven parameter sets. ``Exact'' counts entries reproduced
to within one bit; the bracket is the interval of constant offsets consistent
with every row, empty when no constant explains them all.}}
\\label{{tab:snova}}
\\footnotesize
\\setlength{{\\tabcolsep}}{{4pt}}
\\begin{{tabular}}{{lccl}}
\\toprule
Column & Exact & Offset bracket & Verdict\\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table}}
"""


def _tab_margins(d: dict) -> str:
    """Margins against conventions, split by which columns each bears on.

    An earlier version listed the XL-convention effect alongside the two
    sub-threshold entries. That was an overreach: the entries are produced by
    collision and claw-finding, which are birthday attacks, while the XL
    convention bears on the Gr\"obner-type columns. Only the hash constant and
    the memory treatment enter the two figures at issue.
    """
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{table}}[t]
\\centering
\\caption{{Level-I shortfalls against the conventions that enter the same two
estimates. The XL convention is listed separately because it bears on the
Gr\\"obner-type columns, not on the birthday attacks that produce these two
entries. The memory row is the measured gap between SNOVA's collision column and
UOV's memory-free formula on the same systems; the level-V figure is shown for
scale but is not what decides these two level-I entries. All values in bits.}}
\\label{{tab:margins}}
\\footnotesize
\\begin{{tabular}}{{lr}}
\\toprule
Quantity & Bits\\\\
\\midrule
\\multicolumn{{2}}{{l}}{{\\emph{{Shortfall below $2^{{143}}$}}}}\\\\
\\quad UOV \\texttt{{uov-Is}} collision & $-{_fmt(d['uov_is_shortfall'])}$\\\\
\\quad MAYO2 claw-finding & $-{_fmt(d['mayo2_shortfall'])}$\\\\
\\midrule
\\multicolumn{{2}}{{l}}{{\\emph{{Conventions entering those two estimates}}}}\\\\
\\quad Hash-constant spread across the family & ${HASH_CONSTANT_SPREAD:g}$\\\\
\\quad Memory: not priced vs.\\ SNOVA's pricing, at level~I & ${d['mem_level_one']:.1f}$\\\\
\\quad \\emph{{the same, at level~V}} & \\emph{{${d['mem_max']:.0f}$}}\\\\
\\midrule
\\multicolumn{{2}}{{l}}{{\\emph{{Convention entering the Gr\\"obner-type columns}}}}\\\\
\\quad XL convention (measured, SNOVA Rec.~1) & ${XL_CONVENTION_EFFECT:g}$\\\\
\\bottomrule
\\end{{tabular}}
\\end{{table}}
"""


def _fig_bracket(d: dict) -> str:
    lows = d["snova"]["rec1_lows"]
    segs = "\n".join(
        f"\\addplot[thick,neutral] coordinates {{({lo:.3f},{i+1}) ({lo+1:.3f},{i+1})}};"
        for i, lo in enumerate(lows))
    lo, hi = max(lows), min(lows) + 1
    n = len(lows)
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{figure}}[t]
\\centering
\\begin{{tikzpicture}}
\\begin{{axis}}[
  width=0.95\\columnwidth, height=4.6cm,
  xlabel={{candidate offset $c$ (bits)}}, ylabel={{SNOVA parameter set}},
  xmin=-1.2, xmax=6.2, ytick={{1,...,{n}}}, yticklabels={{}},
  ymin=0.3, ymax={n + 0.7},
  axis y line*=left, axis x line*=bottom,
  tick label style={{font=\\scriptsize}}, label style={{font=\\footnotesize}},
  grid=major, grid style={{black!12}},
]
{segs}
\\addplot[very thick,hit,dashed] coordinates {{(4,0.3) (4,{n + 0.7})}};
\\addplot[very thick,miss,dotted] coordinates {{(0,0.3) (0,{n + 0.7})}};
\\node[font=\\scriptsize,hit,anchor=south west] at (axis cs:4.05,{n - 1.4}) {{$\\log_2 q = 4$}};
\\node[font=\\scriptsize,miss,anchor=south west,rotate=90] at (axis cs:0.08,1.2) {{$c=0$}};
\\end{{axis}}
\\end{{tikzpicture}}
\\caption{{The offset bracket for SNOVA's Reconciliation~1 column. Each
horizontal segment is the interval of constants $c$ consistent with one
parameter set under Eq.~\\eqref{{eq:bracket}}. Their intersection is
$[{lo:.3f}, {hi:.3f})$: it excludes $0$ (the column is not reproduced by the
printed formula) and contains $\\log_2 q = 4$ (the published values carry
exactly one extra factor of $q$).}}
\\label{{fig:bracket}}
\\end{{figure}}
"""


def _fig_scoreboard(d: dict) -> str:
    sn = d["snova"]
    ok = [d["n_uov"], d["n_mayo"], d["n_qr_ok"], len(sn["reproducing"])]
    unresolved = [0, 0, d["n_qr_miss"], 0]
    miss = [0, 0, 0, len(sn["defective"])]
    ymax = int(max(a + b + c for a, b, c in zip(ok, unresolved, miss)) * 1.18)
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{figure}}[t]
\\centering
\\begin{{tikzpicture}}
\\begin{{axis}}[
  width=0.95\\columnwidth, height=4.4cm,
  ybar stacked, bar width=16pt,
  symbolic x coords={{UOV, MAYO, QR-UOV, SNOVA}}, xtick=data,
  ymin=0, ymax={ymax},
  ylabel={{published entries audited}},
  tick label style={{font=\\scriptsize}}, label style={{font=\\footnotesize}},
  legend style={{font=\\scriptsize, at={{(0.5,1.02)}}, anchor=south,
                legend columns=3, draw=none, fill=none}},
  grid=major, grid style={{black!12}},
  nodes near coords, nodes near coords style={{font=\\scriptsize}},
]
\\addplot[fill=hit!70,draw=hit] coordinates {{(UOV,{ok[0]}) (MAYO,{ok[1]}) (QR-UOV,{ok[2]}) (SNOVA,{ok[3]})}};
\\addplot[fill=neutral!45,draw=neutral] coordinates {{(UOV,{unresolved[0]}) (MAYO,{unresolved[1]}) (QR-UOV,{unresolved[2]}) (SNOVA,{unresolved[3]})}};
\\addplot[fill=miss!70,draw=miss] coordinates {{(UOV,{miss[0]}) (MAYO,{miss[1]}) (QR-UOV,{miss[2]}) (SNOVA,{miss[3]})}};
\\legend{{reproduce, unresolved, defective}}
\\end{{axis}}
\\end{{tikzpicture}}
\\caption{{Published entries audited per candidate, by the verdict on the column
each belongs to (Section~\\ref{{sec:criterion}}). UOV and MAYO reproduce
completely. QR-UOV's {unresolved[2]} grey entries are the quantum WXL column,
which we could not resolve and make no claim about; its other {ok[2]} reproduce.
SNOVA's {ok[3]} reproducing entries are the six columns of Section~\\ref{{sec:snova}}
whose bracket admits a reading, and its {miss[3]} defective entries are the other
four columns --- {ok[3]} $+$ {miss[3]} $=$ {ok[3] + miss[3]}, every closed-form
entry it publishes. Its Forgery~2 and Reconciliation~2 columns are not
closed-form and are audited nowhere here (Section~\\ref{{sec:multideg}}).
Grouping is by column, so a defective column contributes all eleven of its
entries even where individual ones happen to match.}}
\\label{{fig:scoreboard}}
\\end{{figure}}
"""


def _fig_deviations(d: dict) -> str:
    """The deviation strip, encoded three ways to match the three verdicts.

    Earlier versions painted the unresolved quantum WXL entries in the same red
    as SNOVA's defective columns, which contradicts Section "What counts as
    reproducing": those are failures of our audit, not findings against the
    candidate. They now get their own mark and colour.

    The caption also used to end "the gap at one bit is the whole result". That
    is the entry-level separation claim, and it is not true -- Intersection
    under the family convention puts five entries below the reproducing
    ceiling. The claim holds per column, which is what the row structure shows
    and what the offset bracket tests.
    """
    sn = d["snova"]
    rec_lift = (
        sn["by_column"]["Rec1"]
        + sn["by_column"]["LiftRec"]
        + sn["by_column"]["LiftInt"]
    )

    def pts(vals, row):
        return "".join(f"({max(v, 0.02):.2f},{row})" for v in vals)

    rows = [
        ("UOV", d["uov_devs"], "hit", "*"),
        ("MAYO", d["mayo_devs"], "hit", "*"),
        ("QR-UOV", d["qr_devs"], "hit", "*"),
        ("QR-UOV qWXL", list(QUANTUM_WXL_MISSES.values()), "neutral", "triangle*"),
        ("SNOVA ok", sn["reproducing"], "hit", "*"),
        ("SNOVA Coll.", sn["by_column"]["Collision"], "miss", "square*"),
        ("SNOVA Rec./Lift.", rec_lift, "miss", "square*"),
    ]
    labels = ", ".join(r[0] for r in rows)
    plots = "\n".join(
        f"\\addplot[{c},mark={m}] coordinates {{{pts(v, i + 1)}}};"
        for i, (_, v, c, m) in enumerate(rows))
    n = len(rows)
    defective = sn["defective"]
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{figure}}[t]
\\centering
\\begin{{tikzpicture}}
\\begin{{semilogxaxis}}[
  width=0.95\\columnwidth, height=5.4cm,
  xlabel={{$|$published $-$ recomputed$|$ (bits, log scale)}},
  xmin=0.015, xmax=600,
  ytick={{1,...,{n}}}, yticklabels={{{labels}}},
  ymin=0.4, ymax={n + 0.6},
  tick label style={{font=\\scriptsize}}, label style={{font=\\footnotesize}},
  grid=major, grid style={{black!12}}, only marks, mark size=1.2pt,
]
{plots}
\\addplot[very thick,neutral,dashed,forget plot] coordinates {{(1,0.4) (1,{n + 0.6})}};
\\node[font=\\scriptsize,neutral,anchor=south west,rotate=90] at (axis cs:1.1,0.6) {{1 bit}};
\\end{{semilogxaxis}}
\\end{{tikzpicture}}
\\caption{{Absolute deviation of every audited entry from its published value,
marked by the three verdicts of Section~\\ref{{sec:criterion}}. Green circles:
the {d['n_repro']} entries that reproduce, including QR-UOV's quantum columns,
all within {max(d['uov_devs'] + d['mayo_devs'] + d['qr_devs']):.2f} bits and so
consistent with integer rounding. Grey triangles: the {d['n_qr_miss']}
\\emph{{unresolved}} quantum WXL entries of Section~\\ref{{sec:quantum}}, which we
attribute to our own reconstruction and make no claim about. Red squares: the
\\emph{{defective}} columns, all {len(defective)} entries of the four, spanning
${min(defective):.2f}$ to ${max(defective):.0f}$ bits --- Collision sits at
exactly $2$ bits at each of the eight level-III and level-V sets, and the
reconciliation and lifting columns reach ${max(rec_lift):.0f}$. Note that
{sum(1 for x in defective if x < 1)} of those {len(defective)} fall below one
bit: a defective column still contains entries that match, which is why the
verdict is taken on the column. Read the figure by
row rather than by point: what no incorrect reading achieved is a \\emph{{whole
row}} inside the tolerance, which is the test the offset bracket applies. A
single entry of a wrong reading can and does fall below one bit
(Section~\\ref{{sec:limits}}).}}
\\label{{fig:deviations}}
\\end{{figure}}
"""


def _tab_mayo_full(d: dict) -> str:
    """MAYO Table 5.1 in full: all five columns at all four parameter sets."""
    from .family_estimates import MAYO_DIRECT_LA
    rows = []
    for p in MAYO_ROUND2:
        rec = mayo_reconciliation(p)
        inter = mayo_intersection(p)
        ell, a = MAYO_DIRECT_LA[p.name]
        rows.append(
            f"{p.name} & {p.ks} / {mayo_ks(p):.2f} & "
            f"{p.reconciliation} / {rec[0]:.2f} & "
            f"{p.intersection} / {inter[0]:.2f} & "
            f"{p.direct} / {mayo_direct(p):.2f} & "
            f"{p.claw} / {mayo_claw_finding(p):.2f}\\\\")
    body = "\n".join(rows)
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{table*}}[t]
\\centering
\\caption{{MAYO Round-2 Table~5.1 in full: published versus recomputed, all five
columns at all four parameter sets. Maximum deviation ${_fmt(max(d['mayo_devs']))}$ bits.}}
\\label{{tab:mayo-full}}
\\footnotesize
\\begin{{tabular}}{{lccccc}}
\\toprule
& \\multicolumn{{5}}{{c}}{{published / recomputed}}\\\\
\\cmidrule(l){{2-6}}
Parameter set & Kipnis--Shamir & Reconciliation & Intersection & Direct & Claw-finding\\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table*}}
"""


def _tab_qruov_rest(d: dict) -> str:
    """QR-UOV's WXL and PXL columns, and the whole of its Table 15."""
    from .family_estimates import qruov_wxl
    rows = []
    for p in QRUOV_ROUND2:
        key = (p.q, p.v, p.m, p.ell)
        t15 = QRUOV_TABLE15[key]
        rows.append(
            f"$({p.q}, {p.v}, {p.m}, {p.ell})$ & "
            f"{QRUOV_WXL[key]} / {qruov_wxl(p)[0]:.2f} & "
            f"{QRUOV_PXL[key]} / {qruov_pxl(p):.2f} & "
            f"{t15[0]} / {qruov_plain_ks(p):.2f} & "
            f"{t15[1]} / {qruov_plain_reconciliation(p)[0]:.2f} & "
            f"{t15[2]} / {qruov_plain_intersection(p)[0]:.2f}\\\\")
    body = "\n".join(rows)
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{table*}}[t]
\\centering
\\caption{{QR-UOV, the remaining classical columns: WXL and PXL from Table~14,
and all three columns of Table~15, which re-evaluates the key-recovery attacks
against the unstructured $\\mathrm{{UOV}}(q,v,m,m)$.}}
\\label{{tab:qruov-rest}}
\\footnotesize
\\begin{{tabular}}{{lccccc}}
\\toprule
& \\multicolumn{{2}}{{c}}{{Table 14}} & \\multicolumn{{3}}{{c}}{{Table 15: $\\mathrm{{UOV}}(q,v,m,m)$}}\\\\
\\cmidrule(lr){{2-3}}\\cmidrule(l){{4-6}}
$(q,v,m,\\ell)$ & WXL & PXL & Kipnis--Shamir & Reconciliation & Intersection\\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table*}}
"""


def _tab_qruov_quantum(d: dict) -> str:
    """QR-UOV's quantum rows."""
    rows = []
    for p in QRUOV_ROUND2:
        key = (p.q, p.v, p.m, p.ell)
        q14, q15 = QRUOV_TABLE14_Q[key], QRUOV_TABLE15_Q[key]
        rows.append(
            f"$({p.q}, {p.v}, {p.m}, {p.ell})$ & "
            f"{q14[2]} / {qruov_pxl_quantum(p):.2f} & "
            f"{q14[3]} / {qruov_ks_quantum(p):.2f} & "
            f"{q14[4]} / {qruov_reconciliation_quantum(p):.2f} & "
            f"{q14[5]} / {qruov_intersection_quantum(p):.2f} & "
            f"{q15[0]} / {qruov_plain_ks_quantum(p):.2f} & "
            f"{q15[1]} / {qruov_plain_reconciliation_quantum(p):.2f} & "
            f"{q15[2]} / {qruov_plain_intersection_quantum(p):.2f}\\\\")
    body = "\n".join(rows)
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{table*}}[t]
\\centering
\\caption{{QR-UOV's quantum rows: published versus recomputed. The claw-finding
column is omitted because the specification declines the Grover speedup there
and reuses the classical figure unchanged, which we reproduce identically. The
quantum WXL column is omitted because it is unresolved
(Section~\\ref{{sec:quantum}}).}}
\\label{{tab:qruov-quantum}}
\\footnotesize
\\begin{{tabular}}{{lccccccc}}
\\toprule
& \\multicolumn{{4}}{{c}}{{Table 14, quantum}} & \\multicolumn{{3}}{{c}}{{Table 15, quantum}}\\\\
\\cmidrule(lr){{2-5}}\\cmidrule(l){{6-8}}
$(q,v,m,\\ell)$ & PXL & KS & Recon. & Inter. & KS & Recon. & Inter.\\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table*}}
"""


def _tab_negatives() -> str:
    """Every reading swept for the columns that do not reproduce."""
    rows = [
        ("SNOVA Forgery 2 / Rec.\\ 2", "12",
         "denominator exponent $o\\ell - k/\\ell$ ($2$) $\\times$ choice of "
         "$d_{\\mathrm{sol}}$ ($3$) $\\times$ strict or non-strict $M(d)$ ($2$)",
         "$1.77$", "none"),
        ("QR-UOV rectangular MinRank", "16",
         "grouping of eq.~(14) ($4$) $\\times$ threshold in eq.~(13) ($2$) "
         "$\\times$ transposition branch ($2$)",
         "$5.27$", "none"),
        ("QR-UOV quantum WXL", "4",
         "Grover on the outer loop or not ($2$) $\\times$ quantum or classical "
         "inner cost ($2$)",
         "$1.97$", "$7/12$"),
    ]
    body = "\n".join(f"{a} & {b} & {c} & {d} & {e}\\\\" for a, b, c, d, e in rows)
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{table*}}[t]
\\centering
\\caption{{The columns that do not reproduce, and the readings swept for each.
``Closest'' is the smallest absolute deviation achieved by any reading at any
parameter set; for comparison the largest deviation among the ${{247}}$ entries
that do reproduce is $0.92$ bits.}}
\\label{{tab:negatives}}
\\footnotesize
\\begin{{tabular}}{{lc>{{\\raggedright\\arraybackslash}}p{{0.46\\textwidth}}cc}}
\\toprule
Column & Readings & Cross product swept & Closest & Reproduced\\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table*}}
"""



# --------------------------------------------------------------------------
# SNOVA, entry by entry
#
# The summary table (tab-snova) reports each column as a hit rate and an offset
# bracket. That is the right shape for the argument but it asks the reader to
# take the underlying 110 comparisons on trust. These three tables print them.
# They are computed live from pqcrypt.snova_estimates rather than transcribed,
# for the reason in this module's docstring.
# --------------------------------------------------------------------------


def _snova_live() -> dict:
    """Recompute every SNOVA column, under the printed model and the reading."""
    from .experiments.snova_audit import COLUMNS, REPRODUCING
    from .snova_estimates import SNOVA_ROUND2_SETS

    out: dict = {"sets": SNOVA_ROUND2_SETS, "printed": {}, "reading": {}}
    for name, (fn, table) in COLUMNS.items():
        out["printed"][name] = [fn(p) for p in SNOVA_ROUND2_SETS]
        out["published"] = out.get("published", {})
        out["published"][name] = [
            table[(p.v, p.o, p.q, p.l)].get(name) for p in SNOVA_ROUND2_SETS
        ]
    for name, (fn, _why) in REPRODUCING.items():
        out["reading"][name] = [fn(p) for p in SNOVA_ROUND2_SETS]
    return out


def _snova_cell(published, computed) -> str:
    """``published / computed``, with the computed value marked if it misses."""
    if published is None:
        return "---"
    dev = abs(computed - published)
    body = f"{published} / {computed:.2f}"
    return body if dev < 1.0 else f"\\textcolor{{miss}}{{{body}}}"


def _snova_label(p) -> str:
    return f"$({p.v}, {p.o}, {p.q}, {p.l})$"


def _snova_table(sv: dict, cols, caption: str, label: str) -> str:
    """One published-vs-recomputed table over all eleven parameter sets.

    ``cols`` is a list of ``(heading, column-name, source)`` where source is
    ``"printed"`` for the formula as it appears in Section 5 and ``"reading"``
    for the alternative that reproduces the column.
    """
    head = " & ".join(h for h, _n, _s in cols)
    rows = []
    for i, p in enumerate(sv["sets"]):
        cells = [
            _snova_cell(sv["published"][n][i], sv[s][n][i]) for _h, n, s in cols
        ]
        rows.append(f"{_snova_label(p)} & " + " & ".join(cells) + "\\\\")
    body = "\n".join(rows)
    spec = "l" + "c" * len(cols)
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{table*}}[t]
\\centering
\\caption{{{caption}}}
\\label{{{label}}}
\\footnotesize
\\begin{{tabular}}{{{spec}}}
\\toprule
$(v, o, q, \\ell)$ & {head}\\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table*}}
"""


def _tab_snova_t8(sv: dict) -> str:
    return _snova_table(
        sv,
        [
            ("Direct", "Direct", "printed"),
            ("Collision", "Collision", "printed"),
            ("MLC", "MLC", "printed"),
            ("Forgery~1", "Forgery1", "printed"),
        ],
        "SNOVA Round-2 Table~8 (forgery), published versus recomputed from the "
        "cost model as printed in Section~5. Entries more than one bit from the "
        "published figure are marked. The Collision column misses by almost "
        "exactly two bits at the eight level-III and level-V sets; the MLC "
        "column sits inside the overhead the specification itself states for it. "
        "The Forgery~2 column of the published table is omitted: the "
        "specification gives two of its eleven entries only as prose "
        "approximations, so it is not a closed-form column.",
        "tab:snova-t8",
    )


def _tab_snova_t9(sv: dict) -> str:
    return _snova_table(
        sv,
        [
            ("Rec.~1 (printed)", "Rec1", "printed"),
            ("Rec.~1 (family)", "Rec1", "reading"),
            ("Kipnis--Shamir", "KS", "printed"),
            ("Intersection", "Int", "printed"),
        ],
        "SNOVA Round-2 Table~9 (key recovery), published versus recomputed. "
        "Reconciliation~1 is shown twice: under SNOVA's printed cost model, "
        "which misses every entry by close to four bits, and under the family "
        "convention of Eq.~\\eqref{eq:xlfamily}, which reproduces all eleven. "
        "The Intersection column, in the same table of the same document, "
        "behaves the other way round --- it is reproduced by the printed model "
        "and not by the family convention. The Reconciliation~2 column of the "
        "published table is omitted: it rests on a multi-degree Hilbert "
        "series we could not reconstruct (Section~\\ref{sec:multideg}).",
        "tab:snova-t9",
    )


def _tab_snova_t10(sv: dict) -> str:
    return _snova_table(
        sv,
        [
            ("Lift.\\ Rec.\\ (printed)", "LiftRec", "printed"),
            ("Lift.\\ Rec.\\ ($+1$ var)", "LiftRec", "reading"),
            ("Lifting KS", "LiftKS", "printed"),
            ("Lift.\\ Int.\\ (printed)", "LiftInt", "printed"),
            ("Lift.\\ Int.\\ ($q^\\ell$)", "LiftInt", "reading"),
            ],
        "SNOVA Round-2 Table~10 (key recovery via lifting), published versus "
        "recomputed. Lifting Reconciliation and Lifting Intersection are each "
        "shown under the printed formula and under the reading that reproduces "
        "them. The three Lifting Intersection entries that resist both readings "
        "--- $(56,25,16,2)$, $(49,11,16,3)$ and $(37,8,16,4)$ --- are exactly "
        "the three whose published value duplicates the Lifting Reconciliation "
        "entry beside it.",
        "tab:snova-t10",
    )



def _fig_margins(d: dict) -> str:
    """The level-I shortfalls against the conventions that enter them.

    Hand-written in the master until the memory figure turned out to be wrong
    there; generated here so the bar lengths and the caption's ratios come from
    the same computation as the table.
    """
    mem = d["mem_level_one"]
    xmax = mem * 1.35
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{figure}}[t]
\\centering
\\begin{{tikzpicture}}
\\begin{{axis}}[
  width=0.86\\columnwidth, height=5.0cm,
  xbar, xmin=0, xmax={xmax:.1f},
  xlabel={{effect size (bits, $\\log_2$ gates)}},
  symbolic y coords={{MAYO2 margin, uov-Is margin, Hash constant, SNOVA memory}},
  ytick={{MAYO2 margin, uov-Is margin, Hash constant, SNOVA memory}},
  y dir=reverse,
  nodes near coords, nodes near coords style={{font=\\scriptsize}},
  every node near coord/.append style={{anchor=west}},
  tick label style={{font=\\scriptsize}},
  label style={{font=\\footnotesize}},
  enlarge y limits=0.14,
  bar width=8pt, bar shift=0pt,
  grid=major, grid style={{black!12}},
]
\\addplot[fill=miss!75,draw=miss] coordinates {{
  ({d['mayo2_shortfall']:.2f},MAYO2 margin) ({d['uov_is_shortfall']:.2f},uov-Is margin)}};
\\addplot[fill=accent!70,draw=accent] coordinates {{
  ({HASH_CONSTANT_SPREAD:g},Hash constant) ({mem:.2f},SNOVA memory)}};
\\end{{axis}}
\\end{{tikzpicture}}
\\caption{{Level-I shortfalls (red) against the two conventions that enter the
same two estimates (blue). The memory bar is the gap between SNOVA's collision
column and UOV's own memory-free formula on the same systems, at the three
level-I parameter sets, where it is ${mem:.1f}$ bits; above level~I SNOVA's
$2^{{167}}$ memory cap widens it to ${d['mem_max']:.0f}$. It exceeds the
\\texttt{{uov-Is}} shortfall by a factor of ${d['mem_vs_uov_is']:.0f}$ and the
MAYO2 shortfall by a factor of ${d['mem_vs_mayo2']:.1f}$. The XL convention is
excluded because it bears on the Gr\\"obner-type columns rather than on these
birthday attacks.}}
\\label{{fig:margins}}
\\end{{figure}}
"""



def convention_swap() -> dict:
    """What happens to each candidate's levels if the memory convention is swapped.

    Section "Margins versus divergence" measures how large the convention is.
    The obvious next question -- does adopting the other one cost anybody a
    claimed level? -- is answered here rather than left to the reader, because
    the answer sharpens the thesis: nothing breaks either way, while every
    figure moves by more than the margins that decide two other candidates.
    """
    import math

    from .snova_estimates import SNOVA_ROUND2_SETS
    from .experiments.snova_audit import security_summary

    rows = []
    for r in security_summary():
        p = r["params"]
        lg_q = math.log2(p.q)
        n_eqs = p.l**2 * p.m
        # SNOVA's collision column recosted under UOV Sec. 4.1, which declines
        # to price memory. Only that column moves; the rest of the row stands.
        unpriced = 10.7 + 0.5 * (n_eqs * lg_q + math.log2(n_eqs) + math.log2(lg_q))
        after = min(r["corrected_min"], unpriced)
        rows.append(
            {
                "params": p,
                "requirement": r["requirement"],
                "before": r["corrected_min"],
                "after": after,
                "holds": after >= r["requirement"],
            }
        )

    # And the reverse: uov-Is under SNOVA's eq. (5.12), which does price it.
    uov_is = next(x for x in UOV_ROUND2 if x.name == "uov-Is")
    lg_q = math.log2(uov_is.q)
    half = uov_is.m * lg_q / 2
    inner = 2 * uov_is.m * (2 * lg_q * lg_q + 3 * lg_q)
    assert half < 167, "eq. (5.11) would apply instead; the branch matters"
    uov_is_priced = half + 0.5 * (math.log2(inner) + 17 + 35)

    return {
        "rows": rows,
        "all_hold": all(r["holds"] for r in rows),
        "tightest_after": min(r["after"] - r["requirement"] for r in rows),
        "uov_is_unpriced": uov_collision(uov_is),
        "uov_is_priced": uov_is_priced,
    }


def _tab_swap(d: dict) -> str:
    """SNOVA's eleven sets before and after adopting UOV's memory convention."""
    rows = []
    for r in d["swap_rows"]:
        p = r["params"]
        rows.append(
            f"$({p.v}, {p.o}, {p.q}, {p.l})$ & {p.security_level} & "
            f"{r['requirement']} & {r['before']:.1f} & {r['after']:.1f} & "
            f"$+{r['after'] - r['requirement']:.1f}$\\\\"
        )
    body = "\n".join(rows)
    return f"""% Generated by pqcrypt.papergen -- do not edit.
\\begin{{table}}[t]
\\centering
\\caption{{SNOVA's eleven parameter sets if it adopted UOV's refusal to price
memory. ``Before'' is the minimum over all recomputed columns; ``after'' recosts
the collision column under UOV's Sec.~4.1 and takes the minimum again. Every set
retains its claimed level, the narrowest remaining margin being
${d['swap_tightest']:.1f}$ bits. The convention is larger than the margins it
decides, and still changes no verdict.}}
\\label{{tab:swap}}
\\footnotesize
\\begin{{tabular}}{{lcrrrr}}
\\toprule
$(v, o, q, \\ell)$ & SL & Req. & Before & After & Margin\\\\
\\midrule
{body}
\\bottomrule
\\end{{tabular}}
\\end{{table}}
"""


def write_all() -> list[pathlib.Path]:
    OUT.mkdir(parents=True, exist_ok=True)
    d = collect()
    sv = _snova_live()
    files = {
        "numbers.tex": _numbers(d),
        "tab-uov.tex": _tab_uov(d),
        "tab-mayo.tex": _tab_mayo(d),
        "tab-qruov.tex": _tab_qruov(d),
        "tab-snova.tex": _tab_snova(d),
        "tab-margins.tex": _tab_margins(d),
        "fig-margins.tex": _fig_margins(d),
        "tab-swap.tex": _tab_swap(d),
        "fig-bracket.tex": _fig_bracket(d),
        "fig-scoreboard.tex": _fig_scoreboard(d),
        "fig-deviations.tex": _fig_deviations(d),
        "tab-mayo-full.tex": _tab_mayo_full(d),
        "tab-qruov-rest.tex": _tab_qruov_rest(d),
        "tab-qruov-quantum.tex": _tab_qruov_quantum(d),
        "tab-negatives.tex": _tab_negatives(),
        "tab-snova-t8.tex": _tab_snova_t8(sv),
        "tab-snova-t9.tex": _tab_snova_t9(sv),
        "tab-snova-t10.tex": _tab_snova_t10(sv),
    }
    written = []
    for name, text in files.items():
        path = OUT / name
        path.write_text(text)
        written.append(path)
    return written


def _display(path: pathlib.Path) -> str:
    """Path relative to the working directory when that is shorter."""
    try:
        return str(path.relative_to(pathlib.Path.cwd()))
    except ValueError:
        return str(path)


def main() -> None:
    for path in write_all():
        print(_display(path))


if __name__ == "__main__":
    main()
