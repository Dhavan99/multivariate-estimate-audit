# Recomputing four NIST multivariate signature candidates

Every multivariate candidate in NIST's additional-signature process publishes
attack complexities in log<sub>2</sub>(gates) against the same thresholds —
2<sup>143</sup>, 2<sup>207</sup>, 2<sup>272</sup> — and those figures are read
across candidates as though they were commensurable. This repository records
what happens when each candidate's own cost formulas are reimplemented from its
specification text and its published tables are recomputed.

It is the data and code behind the article; the article itself lives elsewhere.

## What it found

| Candidate | Evaluable entries | Reproduce |
|---|---:|---:|
| UOV | 16 | 16 |
| MAYO | 20 | 20 |
| QR-UOV | 216 | 211 |
| SNOVA | 110 | 74 |

386 published entries, 362 of them evaluable. UOV and MAYO reproduce
completely, including every internal optimisation parameter they publish.
Counting by column rather than by entry — the article's criterion, since a
column is what a formula produces — six of SNOVA's ten closed-form columns
reproduce and four do not. It is the sole outlier: 247 of the 252 evaluable
entries outside SNOVA reproduce.

No candidate is shown to be insecure. Swapping the memory convention between
candidates changes no verdict for any parameter set, while moving every
published figure by more than the margins on which two candidates' level-I
claims turn. That gap is the point of the article.

One diagnostic is worth naming here. For each column the estimator computes the
interval of constant offsets in log<sub>2</sub> consistent with *every*
parameter set at once. A bracket containing zero means the column reproduces; an
empty one means no single constant explains it, so the discrepancy is not a
convention difference. SNOVA's Reconciliation 1 bracket is [3.897, 4.025] — it
contains log<sub>2</sub> 16 and not zero, which is to say the published figures
carry exactly one extra factor of q.

## Reproducing it

The estimator is the Python standard library and nothing else. No numpy, no
computer-algebra system, no network access, nothing to pin.

    make verify     # regenerate the CSVs and diff them against what is committed
    make test       # the suite pinning the cost formulas (needs pytest)
    make figures    # regenerate the article's tables and figures under generated/

`make verify` is the one that matters: it rebuilds all three CSVs in a temporary
directory and compares them byte for byte with the committed files. If it
passes, nothing here was transcribed by hand.

`make figures` is the other half of that claim. It writes the article's tables
and figures as LaTeX fragments, from this estimator, so what the article prints
can be checked against what the code computes.

Both take a few minutes: the QR-UOV sweeps search a large parameter space, and
the estimator is deliberately unoptimised so that it reads like the formulas it
transcribes.

The test suite here covers the cost formulas themselves — the reading of each
specification, the offset brackets, the internal optimisation parameters. The
tests that pin the article's *prose* against these numbers live with the article,
since they have nothing to read here.

## What is in it

    data/audited-entries.csv        386 rows, one per published entry
    data/snova-offset-brackets.csv   10 rows, the diagnostic above, per column
    data/convention-effects.csv       6 rows, the quantities the argument rests on
    data/COLUMNS.md                  column-by-column documentation, and how the
                                     per-entry and per-column readings differ
    src/pqcrypt/                     the estimator that produces all of it
    tests/                           the suite pinning the cost formulas

Read `data/COLUMNS.md` before drawing totals from `audited-entries.csv`. Two
fields carry different verdicts on purpose: `entry_verdict` compares one
published number against one recomputed number, while `column_status` records
whether the column's formula could be pinned down at all. Flattening them gives
counts that disagree with the article.

## Provenance and scope

The published values are the integers the specifications print; every other
column is computed here. Source specifications are the Round-2 submission
documents as published on NIST's Post-Quantum Cryptography project pages.
Round-3 documents were not public when this audit ran, so nothing here speaks to
them.

Four SNOVA columns are reported as failures of the audit rather than findings
against the candidate: two rest on a multi-graded Hilbert series the
specification does not state in a form we could pin down, and are absent from
the CSV entirely. Where a printed formula admits more than one reading, each
reading is implemented as a named variant and all are evaluated. No formula is
quietly repaired until it reproduces its table — that would destroy the
measurement, since the question is precisely whether the printed formula yields
the printed number.

## Citing it

See `CITATION.cff`. Cite the concept DOI so the citation follows later versions.

## Licence

MIT for the code, CC BY 4.0 for the data and documentation; see `LICENSE`. The
`published_log2_gates` column quotes the four specification documents, which are
the work of their submission teams and are reproduced here, in the quantity the
audit needs, in order to audit them.
