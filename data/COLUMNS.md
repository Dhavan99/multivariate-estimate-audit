# Recomputation of the published security estimates of four NIST multivariate signature candidates

This dataset is the audit behind the paper *Commensurability of Security Claims
in the NIST Post-Quantum Signature Process*. It records, for every complexity
figure published in the Round-2 specifications of UOV, MAYO, QR-UOV and SNOVA,
the value the specification prints and the value obtained by reimplementing that
specification's own cost formula from its text.

Nothing here was transcribed by hand from the paper. The files are written by
`pqcrypt.dataport` from the same estimator the paper's tables and figures come
from, so the deposited data cannot disagree with the manuscript.

## Files

### `audited-entries.csv` — 386 rows, one per published entry

| Column | Meaning |
|---|---|
| `candidate` | UOV, MAYO, QR-UOV or SNOVA |
| `parameter_set` | the set's name, or `(q, v, m, ell)` / `(v, o, q, l)` tuple |
| `security_level` | NIST level claimed, where the specification states one per set |
| `source_table` | the table in that specification the figure appears in |
| `attack_column` | which attack the figure costs |
| `regime` | `classical` or `quantum` |
| `published_log2_gates` | the integer the specification prints |
| `recomputed_log2_gates` | our value from that specification's printed formula |
| `deviation_bits` | recomputed − published; positive means we compute a higher cost |
| `entry_verdict` | this entry: `reproduces` (within 1 bit), `does not reproduce`, or `not evaluated` |
| `column_status` | this entry's column: `resolved` or `unresolved` |

**The two verdict fields are separate on purpose,** and the difference is worth
understanding before using the file.

`column_status` is `unresolved` where the specification defers to external
material we could not obtain, so a failure to reproduce could as easily be a gap
in our reconstruction as an error in the table. Two columns are in that state:
QR-UOV's rectangular MinRank (24 entries, classical and quantum) and its quantum
WXL (12 entries). We make no claim against the specification for either.

`entry_verdict` is the plain per-entry comparison, independent of that. Inside
the unresolved quantum WXL column, 7 of the 12 entries do reproduce under our
best reading of where the Grover factor applies and 5 do not; the file records
that rather than flattening the column to a single verdict. Rectangular MinRank
entries are `not evaluated`, with empty `recomputed_log2_gates` — we implemented
the support-minors model but obtained values 5 to 78 bits below the published
column under all sixteen readings we swept, which is not a result we are willing
to report as a recomputation.

This is why two different totals are both correct:

- **247 of 252** non-SNOVA entries reproduce — the paper's headline, counting
  per entry, which includes the 7 quantum WXL hits.
- **6 of 10** SNOVA closed-form columns reproduce — the paper's criterion,
  which takes the verdict on the column.

Filter on `column_status = resolved` for the second reading, and ignore it for
the first.

Counting the file: 386 rows = 362 entries the paper audits + 24 rectangular
MinRank entries, which are published but not evaluable and are excluded from
every total the paper states.

SNOVA's Forgery 2 and Reconciliation 2 columns are absent from the file
entirely: they rest on a multi-graded Hilbert series the specification does not
state in a form we could pin down, so there is no recomputed value to report.

### `snova-offset-brackets.csv` — 10 rows, one per SNOVA closed-form column

The offset bracket is the paper's diagnostic instrument: the interval of
constant additive offsets in log2 consistent with *every* parameter set in a
column. A bracket containing zero means the column is reproduced; one excluding
zero but containing log2 q means the published figures carry exactly one extra
factor of q; an empty bracket means no single constant explains the column, so
the discrepancy is not a convention difference.

### `convention-effects.csv` — 6 rows

The measured quantities the commensurability argument rests on: how far apart
the candidates' cost conventions are, against the margins by which two of them
claim NIST security level I.

## Provenance and reproduction

Source specifications: the Round-2 submission documents of the four candidates,
as published on NIST's Post-Quantum Cryptography project pages. Round-3
documents had not been published when this audit was performed; when they
appear, every figure here must be re-checked against them.

The code that produces these files, together with a test suite pinning every
numerical claim, is in this repository. To regenerate and check them against
what is committed:

    make data       # rewrite the three CSVs from the estimator
    make verify     # rebuild them in a temporary directory and diff

The full audit runs in a few minutes on one core in pure Python, with no
proprietary software and no computer-algebra system.

## Units and conventions

All costs are log2 of a gate count, matching the specifications. NIST's Round-2
call sets the thresholds at 2^143, 2^207 and 2^272 gates for levels I, III and V.
A deviation under 1 bit is treated as reproducing, since the published tables are
integer-valued and 1 bit is their rounding.

## Licence

CC BY 4.0. The published figures themselves are quoted from public specification
documents for the purpose of audit.
