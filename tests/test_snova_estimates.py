"""Regression tests for the SNOVA Round-2 security-table audit.

These tests pin the audit's findings. They are written so that a change in the
specification, or a bug introduced into the estimator, breaks them loudly:
every claim made in ``docs/11-snova-table-audit.md`` has a test here.
"""

from __future__ import annotations

import math

import pytest

from pqcrypt.experiments.snova_audit import (
    COLUMNS,
    audit_column,
    duplicate_liftint_rows,
    offset_bracket,
    security_summary,
)
from pqcrypt.snova_multidegree import (
    monomial_count,
    multigraded_series,
    sweep_readings,
)
from pqcrypt.snova_estimates import (
    SNOVA_ROUND2_SETS,
    SPEC_TABLE_9,
    SPEC_TABLE_10,
    comp_lifting_intersection,
    comp_rec2_heuristic,
    comp_reconciliation1,
    comp_lifting_reconciliation,
    degree_of_regularity,
    gate_factor,
    lifting_c,
    log2_int,
    mq_hashimoto,
)

#: Columns whose printed formula reproduces every published entry exactly.
EXACT_COLUMNS = ["Direct", "Forgery1", "KS", "Int", "LiftKS"]


def test_parameter_sets_are_the_eleven_published_ones():
    assert len(SNOVA_ROUND2_SETS) == 11
    assert all(p.q == 16 for p in SNOVA_ROUND2_SETS)
    assert all(p.n == p.v + p.o and p.m == p.o for p in SNOVA_ROUND2_SETS)


def test_log2_int_handles_astronomically_large_integers():
    assert log2_int(2**5000) == pytest.approx(5000.0)
    assert log2_int(3 * 2**4000) == pytest.approx(4000 + math.log2(3))


def test_gate_factor_matches_the_specification_constants():
    assert gate_factor(16) == pytest.approx(36.0)  # 2*16 + 4
    assert gate_factor(256) == pytest.approx(136.0)  # 2*64 + 8


def test_degree_of_regularity_is_undefined_for_underdetermined_systems():
    # 75 variables, 68 equations: the Hilbert series never turns non-positive.
    assert degree_of_regularity(75, 68) == -1
    # Guessing 20 variables makes it well defined.
    assert degree_of_regularity(55, 68) == 16


@pytest.mark.parametrize("name", EXACT_COLUMNS)
def test_printed_formula_reproduces_column_exactly(name):
    res = audit_column(name)
    assert res.exact_matches == len(res.published) == 11, res.verdict()
    assert res.reproduced


def test_reconciliation1_is_off_by_exactly_one_factor_of_q():
    res = audit_column("Rec1")
    assert res.exact_matches == 0
    lo, hi = res.bracket_floor
    # The eleven rows pin the constant to a window of width < 0.15 that
    # contains log2(q) = 4 and excludes 0.
    assert hi - lo < 0.15
    assert lo <= 4.0 < hi
    assert not (lo <= 0.0 < hi)


def test_reconciliation1_reproduces_with_one_extra_variable():
    res = audit_column("Rec1", lambda p: comp_reconciliation1(p, variables="published"))
    assert res.exact_matches == 11
    assert res.reproduced


def test_lifting_reconciliation_reproduces_with_one_extra_variable():
    printed = audit_column("LiftRec")
    assert printed.bracket_floor is None, "printed reading should not be a constant offset"
    fixed = audit_column(
        "LiftRec", lambda p: comp_lifting_reconciliation(p, variables="published")
    )
    assert fixed.exact_matches == 11
    assert fixed.reproduced


def test_lifting_intersection_failures_are_exactly_the_duplicated_entries():
    rows = duplicate_liftint_rows()
    assert len(rows) == 11
    duplicates = {p.label for p, dup, _ in rows if dup}
    failures = {p.label for p, _, rep in rows if not rep}
    assert duplicates == failures
    assert len(duplicates) == 3


def test_lifting_intersection_duplicates_copy_the_neighbouring_column():
    for p, dup, _ in duplicate_liftint_rows():
        if not dup:
            continue
        t = SPEC_TABLE_10[(p.v, p.o, p.q, p.l)]
        assert t["LiftInt"] == t["LiftRec"]


def test_lifting_intersection_correct_value_for_56_25_16_2():
    p = next(x for x in SNOVA_ROUND2_SETS if (x.v, x.o, x.l) == (56, 25, 2))
    got = comp_lifting_intersection(p, inner_field="lifted")
    published = SPEC_TABLE_10[(p.v, p.o, p.q, p.l)]["LiftInt"]
    assert published == 289
    # The recomputed value is far below the published one -- but still above
    # the intersection attack over F_q, so it does not become the minimum.
    assert 232 <= got < 233
    assert published - got > 55


def test_rec2_heuristic_inherits_the_reconciliation1_error():
    for p in SNOVA_ROUND2_SETS:
        if p.l != 5:
            assert comp_rec2_heuristic(p) is None
            continue
        published_reading = comp_rec2_heuristic(p, variables="published")
        spec_reading = comp_rec2_heuristic(p, variables="spec")
        # The published reading reproduces the specification's own arithmetic.
        target = {(24, 5, 16, 5): 257, (29, 6, 16, 5): 310}[(p.v, p.o, p.q, p.l)]
        assert math.floor(published_reading) == target
        # Following the specification's text instead costs four bits.
        assert spec_reading == pytest.approx(published_reading - 4.0, abs=1e-9)


def test_lifting_c_matches_the_published_definition():
    # c = min{a | a^2 m > a v}, i.e. the smallest a with a*m > v.
    for p in SNOVA_ROUND2_SETS:
        c = lifting_c(p)
        assert c * p.m > p.v
        assert (c - 1) * p.m <= p.v


def test_hashimoto_rejects_the_degenerate_branch():
    # As printed, alpha = 1 with k = M - 1 makes both inner terms vanish and the
    # q^k guessing cost is never charged, giving an absurd three-multiplication
    # "attack". The constrained search must not return anything like that.
    res = mq_hashimoto(216, 68, 16)
    assert res is not None
    cost, alpha, k = res
    assert alpha >= 2
    assert log2_int(cost) > 100


def test_no_parameter_set_drops_below_its_nist_requirement():
    for row in security_summary():
        assert row["corrected_min"] >= row["requirement"], row["params"].label


def test_corrections_lower_the_two_l5_claims_but_not_below_requirement():
    rows = {r["params"].label: r for r in security_summary()}
    for label, published, lo, hi in [
        ("(24, 5, 16, 5)", 257, 253.0, 254.0),
        ("(29, 6, 16, 5)", 310, 306.0, 307.0),
    ]:
        row = rows[label]
        assert row["published_min"] == published
        assert lo <= row["corrected_min"] < hi
        assert row["corrected_min"] >= row["requirement"]


def test_offset_bracket_detects_a_planted_constant():
    computed = [10.2, 20.7, 30.4]
    published = [math.floor(c + 4.0) for c in computed]
    lo, hi = offset_bracket(computed, published, "floor")
    assert lo <= 4.0 < hi


def test_offset_bracket_returns_none_when_no_constant_fits():
    assert offset_bracket([10.0, 20.0], [11, 25], "floor") is None


def test_every_column_has_eleven_published_entries_or_declares_them_missing():
    for name in COLUMNS:
        res = audit_column(name)
        assert len(res.published) + len(res.missing) == 11


# ---------------------------------------------------------------------------
# The multi-degree columns (Forgery 2, Rec. 2 for l < 5)
# ---------------------------------------------------------------------------


def test_multigraded_series_matches_the_univariate_case_when_l_is_1():
    # With l = 1 there are no pairs, so H = (1 - t^2)^o / (1 - t)^e, which is
    # the ordinary semi-regular series.
    from math import comb as _c

    o, e, D = 5, 7, 12
    series = multigraded_series(1, o, e, D)
    for d in range(D + 1):
        expected = sum(
            (-1) ** k * _c(o, k) * _c(e - 1 + (d - 2 * k), d - 2 * k)
            for k in range(o + 1)
            if 0 <= d - 2 * k
        )
        assert series[(d,)] == expected


def test_monomial_count_is_multiplicative_over_blocks():
    from math import comb as _c

    assert monomial_count((2, 3), 4, strict=False) == (
        sum(_c(3 + j, j) for j in range(3)) * sum(_c(3 + j, j) for j in range(4))
    )
    assert monomial_count((0,), 5, strict=True) == 0


def test_rec2_multidegree_is_not_reproducible_under_any_tested_reading():
    """The headline negative result: no reading of the printed formula
    reproduces the published Reconciliation 2 column."""
    sets = [p for p in SNOVA_ROUND2_SETS if p.l == 2]
    published = [SPEC_TABLE_9[(p.v, p.o, p.q, p.l)]["Rec2"] for p in sets]
    results = sweep_readings(sets, published, max_degree=36)
    assert results, "the sweep must actually evaluate some readings"
    for name, (vals, bracket) in results.items():
        exact = sum(1 for y, s in zip(vals, published) if math.floor(y) == s)
        assert exact == 0, f"reading {name} unexpectedly reproduces the column"
        if bracket is not None:
            lo, hi = bracket
            assert not (lo <= 0.0 < hi), f"reading {name} admits offset 0"


def test_binding_column_is_non_reproducible_for_exactly_one_parameter_set():
    """(24, 5, 16, 4) has its claimed security set by Forgery 2, which rests on
    the same non-reproducible multi-degree machinery."""
    rows = {r["params"].label: r for r in security_summary()}
    non_reproducible = {
        label for label, r in rows.items() if r["published_col"] == "Forgery2"
    }
    assert non_reproducible == {"(24, 5, 16, 4)"}
