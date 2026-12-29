"""RNA evidence for seven exact disease/site combinations. Read-only and offline.

Each named-profile donor result is the original whole-profile model. Bulk RNA
and array entries report finite columns by arm, never differential statistics.
"""

from functools import lru_cache
from pathlib import Path
from urllib.parse import urlencode
import base64
import gzip
import json
import math
import re
import struct
import numpy as np
from .catalog296 import SITES

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parents[1] / "HiMOHub_step67/donors"
SCORES = ("effect", "lo", "hi", "p", "q")
DISEASES = {
    "RA": ("01.01", "rheumatoid arthritis", "类风湿关节炎"),
    "Perio": ("08.01", "periodontitis", "牙周炎"),
    "Asthma": ("03.01", "哮喘"),
    "AtD": ("06.02", "atopic dermatitis", "特应性皮炎"),
    "SjD": ("01.04", "Sjögren disease", "Sjögren syndrome", "Sjogren syndrome", "干燥综合征"),
    "UC": ("02.02", "ulcerative colitis", "溃疡性结肠炎"),
    "PsO": ("06.01", "psoriasis", "银屑病"),
}
TISSUES = {
    "Synovium": ("synovial tissue", "synovial membrane", "滑膜"),
    "Gingiva": ("gingival tissue", "牙龈"),
    "Airway epithelium": ("airway epithelial cells", "气道上皮"),
    "Skin": ("皮肤",),
    "Salivary gland": ("salivary glands", "salivary", "唾液腺"),
    "Colon": ("结肠",),
}
CONTROLS = {
    "OA": ("osteoarthritis", "骨关节炎"),
    "healthy": ("healthy control", "healthy controls", "健康对照"),
    "study": ("study controls", "study control", "研究对照"),
    "any": ("all", "全部"),
}


def _normalize(value, names):
    if not isinstance(value, str):
        return None
    token = " ".join(value.split()).casefold()
    return next(
        (key for key, words in names.items() if any(token == v.casefold() for v in (key, *words))),
        None,
    )


@lru_cache(maxsize=1)
def _catalog():
    with gzip.open(ROOT / "public296.json.gz", "rt", encoding="utf-8") as f:
        data = json.load(f)
    symbols = {s: i for i, s in enumerate(data["symbols"])}
    for row in data["matrices"]:
        buf = base64.b64decode(row["coverage"], validate=True)
        if len(buf) != 2 * len(symbols):
            raise ValueError("Unaligned RNA coverage table.")
        row["coverage"] = buf
    return symbols, data["donors"], data["matrices"]


@lru_cache(maxsize=1)
def _index():
    keys = json.loads((DATA / "keys.json").read_bytes())
    for spec in _catalog()[1]:
        if keys[spec["position"]] != spec["key"]:
            raise ValueError("Inconsistent donor model order.")
    genes = json.loads((DATA / "genes.json").read_bytes())
    return (
        genes,
        *(
            np.load(DATA / (p + ".npy"), mmap_mode="r", allow_pickle=False)
            for p in ("offset", "index", "values")
        ),
    )


def _donor(spec, gene):
    row = spec.copy()
    pos = row.pop("position")
    symbols, offset, models, values = _index()
    row.update(dict.fromkeys(SCORES))
    row.update(status="untested", gene=gene)
    if gene in symbols:
        j = symbols[gene]
        low, high = map(int, offset[j : j + 2])
        i = low + int(np.searchsorted(models[low:high], pos))
        if i < high and int(models[i]) == pos:
            scores = [v if math.isfinite(v) else None for v in values[i].tolist()]
            if (
                len(scores) != 5
                or scores[0] is None
                or any(v is not None and not 0 <= v <= 1 for v in scores[-2:])
            ):
                raise ValueError("Inconsistent donor result.")
            row.update(zip(SCORES, scores))
            row.update(status="tested", url=row["url"] + "&" + urlencode({"gene": gene}))
    return row


def _matrix(spec, gene, pos):
    row = spec.copy()
    buf = row.pop("coverage")
    row.update(dict.fromkeys(SCORES))
    row.update(gene=gene, status="unmapped", n1=None, n2=None)
    params = dict(
        idx=row["idx"],
        key=row["key"],
        selected=row["key"],
        mode="contrast",
        field=row["field"],
        a=row["case"],
        b=row["ref"],
    )
    if row["kind"] == "array":
        params["level"] = "gene"
    if pos is not None:
        n1, n2 = struct.unpack_from("BB", buf, pos * 2)
        if (n1, n2) != (255, 255):
            if n1 > row["columns1"] or n2 > row["columns2"]:
                raise ValueError("Unexpected measurement count.")
            row.update(n1=n1, n2=n2, status="measured" if min(n1, n2) > 0 else "no_values")
            # Search the full comparison, preserving the multiple-testing family.
            params["find74"] = gene
    row["url"] = "/assay?" + urlencode(params)
    return row


def lookup(gene, disease, tissue, control="any"):
    """Return verified comparisons and observed coverage. No automatic scope expansion.

    source_count and projects cover rows tested or measured on both sides within
    this subset. Source group IDs and accessions are not people. A donor row
    marked untested still has model arm sizes, but never a gene-specific result.
    """
    if not isinstance(gene, str) or not re.fullmatch(
        "[A-Za-z0-9_][A-Za-z0-9_.-]{0,59}", gene.strip()
    ):
        raise ValueError("Provide one exact gene symbol.")
    gene = gene.strip().upper()
    disease = _normalize(disease, DISEASES)
    tissue = _normalize(tissue, TISSUES)
    control = _normalize(control, CONTROLS)
    out = dict(
        gene=gene,
        disease=disease,
        tissue=tissue,
        control=control,
        status="unsupported",
        scope="reviewed_subset",
        source_count=0,
        projects=[],
        rows=[],
        donor_sources=0,
        matrix_studies=0,
    )
    if not disease or not tissue or not control or tissue != SITES[disease]:
        return out
    symbols, donors, matrices = _catalog()
    matches = (
        lambda m: m["disease"] == disease
        and m["site"] == tissue
        and control in ("any", m["control"])
    )
    rows = [_donor(s, gene) for s in donors if matches(s)]
    rows.extend(_matrix(s, gene, symbols.get(gene)) for s in matrices if matches(s))
    seen = [r for r in rows if r["status"] in ("tested", "measured")]
    donor_sources = {r["source"] for r in seen if r["kind"] == "donor"}
    matrix_studies = {r["study"] for r in seen if r["kind"] != "donor"}
    out.update(
        rows=rows,
        source_count=len(donor_sources | matrix_studies),
        projects=sorted({r["project"] for r in seen}),
        donor_sources=len(donor_sources),
        matrix_studies=len(matrix_studies),
        status="ok" if seen else "not_measured" if rows else "no_comparison",
    )
    return out


def matrix(js):
    """Restore the requested gene on local result tables as well as large remote tables."""
    before = "rows:z.rows,lookup:active74,context:"
    after = "rows:z.rows,lookup:active74,query:sampled?'':initial,context:"
    if js.count(after) == 1 and not js.count(before):
        return js
    if js.count(before) != 1:
        raise ValueError("Expected one S278 matrix comparison renderer.")
    return js.replace(before, after)
