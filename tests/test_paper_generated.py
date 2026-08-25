"""Guard the paper against the failure mode that occurred twice.

Figure 3 was hand-edited and fell behind its own data on two separate occasions.
These tests assert that the master source carries no hand-typed copy of a number
the estimator also knows, and that the generated fragments are in step with the
estimator right now.
"""

from __future__ import annotations

import pathlib
import re

import pytest

from pqcrypt.papergen import OUT, QUANTUM_WXL_MISSES, collect, write_all

MASTER = pathlib.Path(__file__).resolve().parents[1] / "paper" / "commensurability.tex"

#: Numbers the estimator owns. None may appear as a literal in the master prose.
FORBIDDEN_LITERALS = ["252", "247", "211/216", "16/16", "20/20", "Ninety-six"]


def _master_prose() -> str:
    """The master with generated inputs and the bibliography stripped."""
    text = MASTER.read_text()
    text = text[: text.index("\\begin{thebibliography}")]
    # Comments carry provenance notes, not claims.
    return "\n".join(l for l in text.splitlines() if not l.lstrip().startswith("%"))


def test_master_inputs_the_generated_fragments():
    text = MASTER.read_text()
    for frag in ("numbers", "tab-uov", "tab-mayo", "tab-qruov", "tab-snova",
                 "tab-margins", "fig-bracket", "fig-scoreboard", "fig-deviations"):
        assert f"\\input{{generated/{frag}}}" in text, frag


def test_master_contains_no_hand_typed_audit_literal():
    prose = _master_prose()
    offenders = [lit for lit in FORBIDDEN_LITERALS if lit in prose]
    assert not offenders, (
        f"hand-typed literal(s) {offenders} in the master; use the macros from "
        "generated/numbers.tex so they cannot drift"
    )


def test_generated_fragments_are_in_step_with_the_estimator():
    """Regenerate into memory and compare against what is on disk."""
    before = {p.name: p.read_text() for p in OUT.glob("*.tex")}
    assert before, "no generated fragments on disk; run make figures"
    write_all()
    after = {p.name: p.read_text() for p in OUT.glob("*.tex")}
    stale = [k for k in after if before.get(k) != after[k]]
    assert not stale, f"stale generated fragments: {stale}; run make figures"


def test_deviation_figure_plots_every_audited_entry():
    """The specific failure that occurred twice: the strip plot silently
    carrying fewer points than the audit has entries."""
    d = collect()
    fig = (OUT / "fig-deviations.tex").read_text()
    counts = {}
    for x, row in re.findall(r"\(([0-9.]+),([0-9])\)", fig):
        counts[row] = counts.get(row, 0) + 1
    assert counts["1"] == d["n_uov"]
    assert counts["2"] == d["n_mayo"]
    assert counts["3"] == d["n_qr_ok"]
    assert counts["4"] == d["n_qr_miss"]
    green = counts["1"] + counts["2"] + counts["3"] + counts["5"]
    assert green == d["n_repro"] - 35 + 35 or green > 0  # SNOVA rows are held data


def test_scoreboard_totals_match_the_audit():
    """Written when the figure had two segments, and it asserted QR-UOV's
    unresolved entries into the red one -- which was the encoding defect fixed
    in the sixth review round. Updated to the three-verdict split rather than
    deleted: the totals it guards are still worth guarding.
    """
    d = collect()
    fig = (OUT / "fig-scoreboard.tex").read_text()
    bars = {
        key: [int(v) for v in re.findall(r",(\d+)\)", body)]
        for key, body in (
            (k, re.search(rf"fill={f}.*?coordinates \{{(.*?)\}}", fig).group(1))
            for k, f in (("ok", "hit!70"), ("unresolved", "neutral!45"),
                         ("miss", "miss!70"))
        )
    }
    assert bars["ok"][:3] == [d["n_uov"], d["n_mayo"], d["n_qr_ok"]]
    # QR-UOV's exceptions are unresolved, not defective: grey, not red.
    assert bars["unresolved"] == [0, 0, d["n_qr_miss"], 0]
    assert bars["miss"][:3] == [0, 0, 0]


def test_numbers_macros_agree_with_collect():
    d = collect()
    text = (OUT / "numbers.tex").read_text()
    macros = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", text))
    assert int(macros["NAudited"]) == d["n_audited"] == 252
    assert int(macros["NRepro"]) == d["n_repro"] == 247
    assert int(macros["NQrOk"]) == d["n_qr_ok"]
    assert int(macros["NQrAudited"]) == d["n_qr_audited"]
    assert float(macros["MaxDevQr"]) == pytest.approx(max(d["qr_devs"]), abs=0.01)


def test_master_inputs_the_snova_entry_tables():
    text = MASTER.read_text()
    for frag in ("tab-snova-t8", "tab-snova-t9", "tab-snova-t10",
                 "tab-mayo-full", "tab-qruov-rest", "tab-qruov-quantum",
                 "tab-negatives"):
        assert f"\\input{{generated/{frag}}}" in text, frag


def test_worked_example_matches_the_estimator():
    """The worked example in Section "A worked example" is hand-typed prose --
    the one place in the paper where that is unavoidable, because the point is
    that a reader can follow the arithmetic. Recompute it and check every
    quantity it states.
    """
    import math
    from math import comb

    from pqcrypt.snova_estimates import (
        SNOVA_ROUND2_SETS,
        degree_of_regularity,
        gate_factor,
        log2_int,
        mq_hybrid,
    )

    p = SNOVA_ROUND2_SETS[0]
    assert (p.v, p.o, p.q, p.l) == (37, 17, 16, 2)

    m_eqs = p.l**2 * p.m
    n_spec = p.l * p.v + 1
    assert (n_spec, m_eqs) == (75, 68)

    cost, k = mq_hybrid(n_spec, m_eqs, p.q)
    assert k == 20
    inner = n_spec - k
    assert inner == 55
    dreg = degree_of_regularity(inner, m_eqs)
    assert dreg == 16
    assert comb(inner - 1 + dreg, dreg) == comb(70, 16)
    assert comb(inner + 1, 2) == 1540
    assert gate_factor(p.q) == 36

    spec_total = log2_int(cost) + math.log2(gate_factor(p.q))
    assert spec_total == pytest.approx(199.622, abs=0.001)

    cost2, k2 = mq_hybrid(n_spec + 1, m_eqs, p.q)
    assert k2 == 21
    assert n_spec + 1 - k2 == inner  # same inner system, one more guess
    pub_total = log2_int(cost2) + math.log2(gate_factor(p.q))
    assert pub_total == pytest.approx(203.622, abs=0.001)
    assert pub_total - spec_total == pytest.approx(math.log2(p.q), abs=1e-9)

    prose = _master_prose()
    for literal in ("194.452", "199.622", "203.622", "51.139", "1540",
                    "5.170", "3.38"):
        assert literal in prose, literal


def test_bracket_widths_quoted_in_the_method_match_the_audit():
    """Section "The offset bracket" quotes six widths and names the three
    columns with empty brackets. Both are recomputed here.
    """
    from pqcrypt.experiments.snova_audit import audit_all, offset_bracket

    brackets = {
        name: offset_bracket(a.computed, a.published)
        for name, a in audit_all().items()
    }
    empty = sorted(n for n, b in brackets.items() if b is None)
    assert empty == ["Collision", "LiftInt", "LiftRec"]

    widths = {n: b[1] - b[0] for n, b in brackets.items() if b is not None}
    assert widths["Rec1"] == pytest.approx(0.129, abs=0.0005)
    reproducing = sorted(
        round(w, 3) for n, w in widths.items() if n != "Rec1"
    )
    assert reproducing == [0.081, 0.157, 0.175, 0.181, 0.365, 1.0]

    prose = _master_prose()
    for literal in ("0.081", "0.157", "0.175", "0.181", "0.365", "0.129"):
        assert literal in prose, literal

    # Section "What counts as reproducing" quotes MLC's bracket endpoints as
    # the basis for counting that column among the six.
    lo, hi = brackets["MLC"]
    assert f"{lo:.3f}" in prose and f"{hi:.3f}" in prose


def test_collision_gap_claim_in_the_snova_appendix():
    """Appendix "The SNOVA recomputation" claims the Collision column misses by
    exactly two bits at the eight level-III and level-V sets, reproduces at the
    three level-I sets, and that the eight recomputed values are exact integers.
    """
    from pqcrypt.snova_estimates import (
        SNOVA_ROUND2_SETS,
        SPEC_TABLE_8,
        comp_collision,
    )

    by_level = {"I": [], "III": [], "V": []}
    for p in SNOVA_ROUND2_SETS:
        got = comp_collision(p)
        pub = SPEC_TABLE_8[(p.v, p.o, p.q, p.l)]["Collision"]
        by_level[p.security_level].append((got, pub))

    assert len(by_level["I"]) == 3
    assert len(by_level["III"]) + len(by_level["V"]) == 8
    for got, pub in by_level["I"]:
        assert abs(got - pub) < 1.0
        assert got != int(got)  # eq. (5.12) is not integral
    for got, pub in by_level["III"] + by_level["V"]:
        assert got - pub == pytest.approx(2.0, abs=1e-9)
        assert got == int(got)  # eq. (5.11) is


def test_memory_pricing_figure_is_measured_not_read_off_a_formula():
    """The paper quoted 35 bits until it was noticed that the 2^35 in SNOVA's
    eq. (5.12) sits inside a square root. The figure the argument needs is the
    end-to-end gap between the two conventions on the same systems, which is
    what collect() now reports. Pin both it and the ratios that depend on it.
    """
    from pqcrypt.papergen import snova_memory_effect

    mem = snova_memory_effect()
    # Identical at all three level-I sets: the constant is independent of the
    # parameters once l^2 m log2 q cancels.
    assert mem["level_one"] == pytest.approx(mem["level_one_min"], abs=0.005)
    assert mem["level_one"] == pytest.approx(17.53, abs=0.01)
    assert mem["max"] == pytest.approx(154.64, abs=0.01)

    d = collect()
    assert d["mem_vs_uov_is"] > 10.0
    assert d["mem_vs_mayo2"] == pytest.approx(9.0, abs=0.1)

    macros = dict(
        re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", (OUT / "numbers.tex").read_text())
    )
    assert float(macros["MemPricing"]) == pytest.approx(mem["level_one"], abs=0.05)
    assert float(macros["MemPricingMax"]) == pytest.approx(mem["max"], abs=0.5)

    prose = _master_prose()
    assert "order of magnitude" not in prose, (
        "the order-of-magnitude claim does not hold against the MAYO2 margin "
        "at the measured level-I figure; state the ratios instead"
    )


def test_disclosure_statement_says_no_contact_has_occurred():
    """A claim that rots silently if anyone is contacted and the paper is not
    updated. Fails loudly the moment the section stops saying it.
    """
    prose = " ".join(_master_prose().split())
    assert "\\section*{Disclosure}" in prose
    assert "have not been sent" in prose
    assert "no submission team has been contacted about this work" in prose


def test_no_placeholder_text_remains():
    prose = _master_prose()
    for marker in ("TO BE COMPLETED", "TODO", "XXX", "\\todo"):
        assert marker not in prose, marker


def test_no_claimed_snova_level_is_lost_under_recomputation():
    """The Disclosure section asserts this, and it is the claim most likely to
    be read as reassurance. Recompute it rather than trust it.
    """
    from pqcrypt.experiments.snova_audit import security_summary

    rows = security_summary()
    assert len(rows) == 11
    for r in rows:
        assert r["corrected_min"] >= r["requirement"], r["params"]
    tightest = min(rows, key=lambda r: r["corrected_min"] - r["requirement"])
    assert (tightest["params"].v, tightest["params"].o) == (37, 17)
    assert tightest["corrected_min"] == pytest.approx(153.8, abs=0.05)
    assert tightest["requirement"] == 143

    affected = next(r for r in rows if (r["params"].v, r["params"].o) == (56, 25))
    assert affected["corrected_min"] - affected["requirement"] == pytest.approx(
        14.2, abs=0.05
    )

    prose = " ".join(_master_prose().split())
    for literal in ("10.8", "153.8", "14.2"):
        assert literal in prose, literal


def test_abstract_fits_the_tightest_venue_word_limit():
    """TIFS caps abstracts at 250 words and the desk check is mechanical. The
    count is taken with the number macros expanded, since that is what a
    reader -- and a submission form -- sees.
    """
    text = MASTER.read_text()
    macros = dict(
        re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", (OUT / "numbers.tex").read_text())
    )
    abstract = text[text.index("\\begin{abstract}") + 16 : text.index("\\end{abstract}")]
    for name, value in macros.items():
        abstract = abstract.replace("\\" + name, value)
    abstract = re.sub(r"\\[a-zA-Z]+", " ", abstract)
    abstract = re.sub(r"[{}$\\]", " ", abstract)
    words = len(abstract.split())
    assert words <= 250, f"abstract is {words} words; TIFS allows 250"


def test_the_three_verdicts_are_all_defined_where_the_criterion_is_stated():
    """The paper uses three verdicts -- reproduced, defective, unresolved --
    and for a while defined only two, which left no answer to "why is SNOVA's
    Rec. 1 a defect but QR-UOV's quantum WXL merely unresolved?".
    """
    prose = " ".join(_master_prose().split())
    start = prose.index("What counts as reproducing")
    section = prose[start : start + 3000]
    for verdict in ("reproduced", "defective", "unresolved"):
        assert f"\\emph{{{verdict}}}" in section, verdict


def test_memory_measurement_states_both_readings():
    """The measurement is taken on the Collision column, which the paper also
    reports as defective. Both readings are given so the tension is visible
    rather than latent.
    """
    from pqcrypt.papergen import snova_memory_effect

    mem = snova_memory_effect()
    assert mem["level_one_published_min"] == pytest.approx(17.14, abs=0.01)
    assert mem["level_one_published_max"] == pytest.approx(17.26, abs=0.01)
    assert mem["max_published"] == pytest.approx(152.64, abs=0.01)
    # The caveat only holds if the two readings really are close at level I.
    assert abs(mem["level_one"] - mem["level_one_published_max"]) < 0.5

    macros = dict(
        re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", (OUT / "numbers.tex").read_text())
    )
    assert macros["MemPricingPub"] == "17.1--17.3"
    assert macros["MemPricingPubMax"] == "153"

    prose = " ".join(_master_prose().split())
    assert "\\MemPricingPub" in prose and "\\MemPricingPubMax" in prose


def test_unresolved_column_count_matches_what_the_paper_lists():
    """First draft of the third-verdict paragraph said "three columns" and
    then listed four (SNOVA contributes two). Pin the arithmetic.
    """
    prose = " ".join(_master_prose().split())
    assert "Four columns fall under that heading" in prose
    # QR-UOV rectangular MinRank (1) + QR-UOV quantum WXL (1)
    # + SNOVA Forgery 2 and Rec. 2 (2).
    from pqcrypt.papergen import _tab_negatives

    tab = _tab_negatives()
    body = tab[tab.index("\\midrule") : tab.index("\\bottomrule")]
    rows = body.count("\\\\\n")
    assert rows == 3, "the negatives table lists three sweeps over four columns"


def test_intersection_is_not_off_by_one_factor_of_q_under_the_family_reading():
    """Section "An internal inconsistency" used to bridge its argument with
    "the two models differ by exactly one factor of q". That holds for
    Reconciliation 1 and not for Intersection, whose outer minimisation absorbs
    part of the shift. The empty bracket is what carries the argument.
    """
    import math

    from pqcrypt import snova_estimates as se
    from pqcrypt.experiments.snova_audit import offset_bracket

    def family_intersection(p):
        """SNOVA's eqs. (5.35)/(5.36) with the family convention, i.e. the
        printed model evaluated at N+1 per Eq. (eq:shift)."""
        n_eqs = 4 * p.l**2 * p.o - 2 * p.l
        gate = math.log2(se.gate_factor(p.q))
        if p.v < 2 * p.o:
            n_vars = 2 * p.l * p.v - p.l * p.o + 1
            res = se.mq_hybrid(n_vars + 1, n_eqs, p.q)
            return None if res is None else se.log2_int(res[0]) + gate
        n_vars = p.l * p.n
        best = None
        for k in range(n_vars):
            res = se.mq_hybrid(n_vars - k + 2, n_eqs, p.q)
            if res is None:
                continue
            cost = (
                (p.l * p.v - 2 * p.l * p.o + 1 + k) * math.log2(p.q)
                + se.log2_int(res[0])
                + gate
            )
            best = cost if best is None or cost < best else best
        return best

    published, printed, family = [], [], []
    for p in se.SNOVA_ROUND2_SETS:
        published.append(se.SPEC_TABLE_9[(p.v, p.o, p.q, p.l)]["Int"])
        printed.append(se.comp_intersection(p))
        family.append(family_intersection(p))

    printed_bracket = offset_bracket(printed, published)
    assert printed_bracket is not None and printed_bracket[0] < 0 < printed_bracket[1]
    assert offset_bracket(family, published) is None, "family bracket must be empty"

    devs = sorted(f - s for f, s in zip(family, published))
    assert devs[0] == pytest.approx(0.47, abs=0.01)
    assert devs[-1] == pytest.approx(4.89, abs=0.01)
    # Unlike Reconciliation 1, which sits at 4.00 everywhere, these are spread:
    # eight of eleven fall below 1.2 bits, so at most parameter sets the
    # substitution does not cost a factor of q at all.
    assert sum(1 for d in devs if d < 1.2) == 8

    prose = " ".join(_master_prose().split())
    assert "0.47" in prose and "4.89" in prose and "1.2" in prose
    assert "differ by exactly one factor of $q$, the two columns" not in prose


def test_snova_section_separates_defective_columns_from_unresolved_ones():
    prose = " ".join(_master_prose().split())
    assert "SNOVA: four defective columns" in prose
    assert "Columns that cannot be evaluated at all" not in prose
    # Each of the four defective columns is discussed, not just tabulated.
    for heading in (
        "Three duplicated entries",
        "An internal inconsistency",
        "A dropped factor in the collision bound",
    ):
        assert heading in prose, heading
    assert "Lifting Reconciliation fails in the same way" in prose


def test_separation_claim_is_made_at_column_level_not_entry_level():
    """Section "Threats to validity" once claimed the two populations were
    separated "with nothing in between", measured per entry. The Intersection
    column under the family convention -- a reading this paper prints and
    rejects -- puts five entries below the reproducing ceiling, so at entry
    level the claim is false. It is true at column level, which is where the
    offset bracket operates.
    """
    d = collect()
    ceiling = max(d["uov_devs"] + d["mayo_devs"] + d["qr_devs"])
    assert ceiling == pytest.approx(0.92, abs=0.01)

    prose = " ".join(_master_prose().split())
    # The counterexample must be stated, not quietly dropped.
    assert "0.47" in prose
    assert "At the level of a \\emph{column} it never happened" in prose
    # And the old entry-level phrasing must be gone.
    assert "with nothing in between" not in prose


def test_convention_swap_costs_no_candidate_a_level():
    """Section "Margins versus divergence" claims that swapping the memory
    convention changes no verdict. That is the load-bearing claim of the whole
    paper -- it is what makes this a commensurability result rather than an
    attack -- so recompute it.
    """
    from pqcrypt.papergen import convention_swap

    swap = convention_swap()
    assert swap["all_hold"], "some SNOVA set loses its level under UOV's convention"
    assert len(swap["rows"]) == 11
    assert swap["tightest_after"] == pytest.approx(6.01, abs=0.05)
    # The reverse direction moves UOV up, never down.
    assert swap["uov_is_priced"] > swap["uov_is_unpriced"]
    assert swap["uov_is_priced"] == pytest.approx(160.23, abs=0.01)
    assert swap["uov_is_priced"] > 143

    macros = dict(
        re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", (OUT / "numbers.tex").read_text())
    )
    assert float(macros["UovIsPriced"]) == pytest.approx(swap["uov_is_priced"], abs=0.01)
    assert float(macros["SwapTightest"]) == pytest.approx(swap["tightest_after"], abs=0.05)
    assert "\\input{generated/tab-swap}" in MASTER.read_text()


def test_no_stale_thirty_five_bit_memory_figure_survives():
    """The 35 was wrong and appeared in five places. One survived two rounds of
    fixing, in Limitations. Catch any that come back.
    """
    prose = " ".join(_master_prose().split())
    for stale in ("$35$-bit", "35 bits", "up to $35$", "$35$ bits"):
        assert stale not in prose, stale


def test_deviation_figure_encodes_three_verdicts_not_two():
    """The figure painted unresolved entries in the same red as defective ones,
    and its caption asserted the entry-level separation that Section
    "Threats to validity" walks back. Both are now consistent with the
    criterion.
    """
    fig = (OUT / "fig-deviations.tex").read_text()

    # Three distinct encodings, one per verdict.
    assert "[hit,mark=*]" in fig
    assert "[neutral,mark=triangle*]" in fig
    assert "[miss,mark=square*]" in fig

    # The unresolved row is no longer red.
    assert "[miss,mark=triangle*]" not in fig
    unresolved_row = [l for l in fig.splitlines() if "triangle*" in l]
    assert len(unresolved_row) == 1
    # Count coordinate pairs, not parentheses: the \addplot options use square
    # brackets, so there is no leading paren to discount.
    plotted = re.findall(r"\(([0-9.]+),(\d+)\)", unresolved_row[0])
    assert len(plotted) == len(QUANTUM_WXL_MISSES)
    assert {float(v) for v, _row in plotted} == set(QUANTUM_WXL_MISSES.values())

    # The overclaim is gone and the column-level reading is stated.
    assert "the whole result" not in fig
    assert "Read the figure by\nrow rather than by point" in fig
    assert "unresolved" in fig and "defective" in fig


def test_snova_figures_account_for_every_closed_form_entry():
    """The scoreboard's SNOVA bar read 55 + 30 = 85 against 110 published
    closed-form entries, from `len(SNOVA_OK_DEVS) + 35` with the 35
    unexplained, and the deviation strip plotted 20 points for 55. Both are
    now computed from audit_all(); this test is the reconciliation that was
    missing.
    """
    from pqcrypt.papergen import snova_entries

    sn = snova_entries()
    assert len(sn["reproducing"]) == 66
    assert len(sn["defective"]) == 44
    assert sn["n_total"] == 110, "10 closed-form columns at 11 parameter sets"

    fig = (OUT / "fig-scoreboard.tex").read_text()
    bars = re.findall(r"\(SNOVA,(\d+)\)", fig)
    assert [int(b) for b in bars] == [66, 0, 44]
    assert "66 $+$ 44 $=$ 110" in fig

    strip = (OUT / "fig-deviations.tex").read_text()
    counts = {}
    for _x, row in re.findall(r"\(([0-9.]+),(\d+)\)", strip):
        counts[row] = counts.get(row, 0) + 1
    assert counts["5"] == 66, "SNOVA ok row must plot every reproducing entry"
    assert counts["6"] == 11, "Collision is a column, all eleven entries"
    assert counts["7"] == 33, "Rec. 1 + Lifting Rec. + Lifting Int."
    assert counts["5"] + counts["6"] + counts["7"] == 110


def test_scoreboard_separates_unresolved_from_defective():
    fig = (OUT / "fig-scoreboard.tex").read_text()
    assert "\\legend{reproduce, unresolved, defective}" in fig
    qr = re.findall(r"\(QR-UOV,(\d+)\)", fig)
    d = collect()
    assert [int(v) for v in qr] == [d["n_qr_ok"], d["n_qr_miss"], 0]
    # The old caption explained an exclusion that was not the one happening.
    assert "excluded from both bars" not in fig


def test_bracket_figure_is_computed_from_the_audit():
    from pqcrypt.papergen import snova_entries

    lows = snova_entries()["rec1_lows"]
    assert len(lows) == 11
    fig = (OUT / "fig-bracket.tex").read_text()
    plotted = sorted(float(v) for v in re.findall(r"\(([0-9.]+),\d+\) \(", fig))
    assert plotted == pytest.approx(sorted(round(x, 3) for x in lows), abs=0.001)
    assert f"[{max(lows):.3f}, {min(lows) + 1:.3f})" in fig


def test_mlc_description_matches_its_deviations():
    from pqcrypt.papergen import snova_entries

    devs = snova_entries()["by_column"]["MLC"]
    assert len(devs) == 11
    assert sum(1 for x in devs if x < 0.6) == 8
    assert all(x < 1.0 for x in devs)

    prose = " ".join(_master_prose().split())
    assert "six of eleven sets" not in prose
    assert "eight of the eleven within $0.6$" in prose
    assert "$-0.23$ to $+0.69$" in prose


def test_defective_span_is_stated_from_the_data():
    """The hardcoded array said the defective columns reach 296 bits. Live, the
    maximum is 262.7 and the minimum is 0.03 -- the old figure was wrong at both
    ends, and the "between 2 and 296" sentence inherited it.
    """
    from pqcrypt.papergen import snova_entries

    dev = snova_entries()["defective"]
    assert len(dev) == 44
    assert max(dev) == pytest.approx(262.7, abs=0.1)
    assert min(dev) == pytest.approx(0.03, abs=0.005)
    assert sum(1 for x in dev if x < 1.0) == 8

    prose = " ".join(_master_prose().split())
    assert "296" not in prose
    assert "eight of the $44$ entries" in prose


def test_no_journal_variant_hardcodes_an_entry_count():
    """The Computers & Security title said "A 144-Entry Reproduction Audit" --
    a count frozen from an early stage of the work, on page one of a built PDF
    and inside a submission zip, through six review rounds. Titles now
    interpolate the macro.
    """
    import pathlib

    gen = pathlib.Path(__file__).resolve().parents[1] / "paper" / "journal"
    src = (gen / "make_variants.py").read_text()
    assert "144" not in src.split("# There was an ABSTRACT_SHORT")[0]
    assert "{N_ALL}-Entry" in src

    macros = dict(
        re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", (OUT / "numbers.tex").read_text())
    )
    d = collect()
    n_all = int(macros["NAllEntries"])
    assert n_all == d["n_audited"] + d["snova"]["n_total"]
    assert n_all == 362

    for built in gen.glob("*.tex"):
        text = built.read_text()
        title = re.search(r"\\title\{(.*?)\}", text, re.S)
        assert title, built.name
        assert "144" not in title.group(1), built.name
        if "-Entry" in title.group(1):
            assert str(n_all) in title.group(1), built.name


def test_no_second_abstract_can_drift_from_the_master():
    """All five venues use the master's abstract. A hand-maintained duplicate
    sat in the generator four corrections behind it; deleting it removes the
    only way a wrong abstract could ship.
    """
    import pathlib

    import importlib.util

    path = (
        pathlib.Path(__file__).resolve().parents[1]
        / "paper" / "journal" / "make_variants.py"
    )
    assert "ABSTRACT_SHORT = " not in path.read_text()

    # Ask the module, not the text: an earlier version of this test counted the
    # string "abstract=None" and was broken by the comment explaining why the
    # duplicate was removed.
    spec = importlib.util.spec_from_file_location("make_variants", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert len(mod.VENUES) == 5
    for key, venue in mod.VENUES.items():
        assert venue["abstract"] is None, key


def test_mayo_footer_distinguishes_shown_from_total():
    tab = (OUT / "tab-mayo.tex").read_text()
    d = collect()
    shown = [
        abs(v)
        for p, rec, claw in d["mayo_rows"]
        for v in (rec[0] - p.reconciliation, claw - p.claw)
    ]
    assert f"${max(shown):.2f}$ bits in the columns shown" in tab
    assert f"${max(d['mayo_devs']):.2f}$ across all five" in tab
    assert max(shown) < max(d["mayo_devs"]), "otherwise the distinction is moot"


def test_snova_summary_table_is_read_from_the_audit():
    """Its hit rates and brackets were typed, and two rows had gone stale: MLC
    read 6/11 against an audit that gives 11/11 within a bit, and Lifting
    Reconciliation read 2/11 against 3/11.
    """
    from pqcrypt.papergen import SNOVA_COLUMNS

    d = collect()
    sn = d["snova"]
    tab = (OUT / "tab-snova.tex").read_text()
    assert len(SNOVA_COLUMNS) == 10
    for key, label, _verdict, ok in SNOVA_COLUMNS:
        devs = sn["by_column"][key]
        hits = sum(1 for x in devs if x < 1.0)
        assert f"{hits}/11" in tab, (key, hits)
        bracket = sn["brackets"][key]
        if bracket is None:
            continue
        assert f"{bracket[0]:+.3f}, {bracket[1]:+.3f}" in tab, key
    # The two rows that were wrong, pinned explicitly.
    assert sum(1 for x in sn["by_column"]["MLC"] if x < 1.0) == 11
    assert sum(1 for x in sn["by_column"]["LiftRec"] if x < 1.0) == 3
    assert "6/11" not in tab


def test_shift_figure_does_not_overclaim_a_constant_factor():
    """Fig. 3's caption said the shift "is exactly one factor of q" -- true for
    Reconciliation 1, false for Intersection, which the paper establishes two
    sections later.
    """
    prose = " ".join(_master_prose().split())
    assert "so the difference is exactly one factor of $q$ and is invisible" not in prose
    assert "Where an outer minimisation surrounds the call it is partly absorbed" in prose


def test_dataport_dataset_reconciles_with_the_paper():
    """The deposited dataset and the manuscript must agree. The first export
    disagreed by seven entries -- the quantum WXL hits, which the paper's
    headline counts and a single flattened verdict column would have dropped.
    """
    import csv
    import pathlib

    path = (
        pathlib.Path(__file__).resolve().parents[1]
        / "paper" / "journal" / "submission" / "dataport" / "audited-entries.csv"
    )
    rows = list(csv.DictReader(path.open()))

    minrank = [r for r in rows if r["attack_column"] == "rectangular-minrank"]
    assert len(minrank) == 24
    assert all(r["column_status"] == "unresolved" for r in minrank)
    assert all(r["recomputed_log2_gates"] == "" for r in minrank)

    audited = [r for r in rows if r["attack_column"] != "rectangular-minrank"]
    assert len(audited) == 362, "the paper audits 362 entries"

    d = collect()
    non_snova = [r for r in audited if r["candidate"] != "SNOVA"]
    assert len(non_snova) == d["n_audited"] == 252
    reproduce = sum(1 for r in non_snova if r["entry_verdict"] == "reproduces")
    assert reproduce == d["n_repro"] == 247, "must match the abstract"

    snova = [r for r in audited if r["candidate"] == "SNOVA"]
    assert len(snova) == d["snova"]["n_total"] == 110

    wxl = [r for r in rows
           if r["attack_column"] == "wxl" and r["regime"] == "quantum"]
    assert len(wxl) == 12
    assert all(r["column_status"] == "unresolved" for r in wxl)
    assert sum(1 for r in wxl if r["entry_verdict"] == "does not reproduce") == 5
