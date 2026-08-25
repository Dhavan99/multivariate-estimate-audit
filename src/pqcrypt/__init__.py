"""Recomputation of the published security estimates of four NIST multivariate
signature candidates.

Modules:
    family_estimates   -- UOV, MAYO and QR-UOV cost formulas, as printed
    snova_estimates    -- SNOVA cost formulas, as printed
    snova_multidegree  -- the multi-graded series SNOVA's Forgery 2 and
                          Reconciliation 2 columns rest on
    experiments.snova_audit -- column-by-column comparison and offset brackets
    dataport           -- writes the three CSVs under data/
    papergen           -- writes the article's tables and figures under generated/

Everything here is the Python standard library. No numpy, no computer-algebra
system, no network access.
"""

__version__ = "1.0.0"
