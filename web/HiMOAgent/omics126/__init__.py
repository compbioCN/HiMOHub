"""Disease- and organ-matched observations from separate spatial RNA and proteomics studies.

No gene completion, alias inference, pathway substitution or network access.
"""

from copy import deepcopy
from pathlib import Path
import json

_ROWS = json.loads(Path(__file__).with_name("evidence126.json").read_text(encoding="utf-8"))


def query(gene=None):
    """Return independent copies, filtered by exact symbol. Omit the symbol for all four rows."""
    if gene is None:
        return deepcopy(_ROWS)
    if not isinstance(gene, str):
        return []
    key = gene.strip().upper()
    return [deepcopy(row) for row in _ROWS if row["gene"] == key]
