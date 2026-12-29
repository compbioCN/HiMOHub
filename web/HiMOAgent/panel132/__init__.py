"""Exploratory validation gene-program panel and cross-tissue tissue proteomics.

This collection is separate from the nine pre-existing S100 compartment tests.
A matched row denotes quantified tissue protein and a spatial transcript estimate.
It does not imply either test is significant or that samples can be paired.
"""

import json
from pathlib import Path
from copy import deepcopy

_ROWS = json.loads(Path(__file__).with_name("evidence132.json").read_text(encoding="utf-8"))


def query(gene=None):
    """Match one HGNC symbol exactly, ignoring case and surrounding spaces. Omit it for all rows."""
    if gene is None:
        return deepcopy(_ROWS)
    if not isinstance(gene, str):
        return []
    key = gene.strip().upper()
    return [deepcopy(r) for r in _ROWS if r["gene"] == key]
