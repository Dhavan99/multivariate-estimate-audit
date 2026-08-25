"""Make the estimator importable, and keep the generators' output in the repo.

`dataport` and `papergen` default to the paths they use in the repository that
holds the article. Here there is no such tree, so point them at `data/` and
`generated/` before either module is imported. Set the variables yourself to
override.
"""

import os
import pathlib
import sys

_ROOT = pathlib.Path(__file__).resolve().parent

# Run from a bare checkout with nothing installed: `python3 -m pytest` should
# work without a venv, an editable install or a PYTHONPATH the caller has to
# know about.
sys.path.insert(0, str(_ROOT / "src"))

os.environ.setdefault("PQCRYPT_DATAPORT_OUT", str(_ROOT / "data"))
os.environ.setdefault("PQCRYPT_PAPERGEN_OUT", str(_ROOT / "generated"))
