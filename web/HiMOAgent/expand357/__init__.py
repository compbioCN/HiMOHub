"""Separate S357 scope: 8 donor models in 6 additional disease/site combinations.
Public frozen metadata and memory-mapped S67 results. No query or response cache.
"""

from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import re
from urllib.parse import urlencode

if __package__ and "." in __package__:
    from .. import rnacatalog296 as RNA
else:
    import rnacatalog296 as RNA

_D = Path(__file__).resolve().parent
_MODEL_HASH = "942c8b9ffcbcbee6f3beea509b4ed03011f7270c6f88c943c54a06cac007492f"
_HASHES = {
    "keys.json": "5060e3650af03284b88b1503684783c2d5ef27751ef9d05c026dec8e66abb453",
    "genes.json": "af8ffaf1f11be8ef98e23dfeacbee2f023da9baa0d7bac7d2b26225f54befe95",
    "offset.npy": "a49dee55987299c02896792013591c63b5d50ae5792c843b95bec4620e7d381c",
    "catalog.json": "12310f92733d9fb74112368f794a26d842ca21960dc96f4103e994815b68a2d4",
}
SCOPE = "reviewed_donor_models_357"
DISEASES = {
    "COPD": (
        "03.02",
        "chronic obstructive pulmonary disease",
        "慢阻肺",
        "慢性阻塞性肺疾病",
        "慢性阻塞性肺病",
    ),
    "CD": ("02.01", "Crohn disease", "Crohn's disease", "Crohn’s disease", "克罗恩病"),
    "Perio": ("08.01", "periodontitis", "牙周炎"),
    "HS": ("06.06", "hidradenitis suppurativa", "化脓性汗腺炎"),
    "Sepsis": ("09.01", "脓毒症", "脓毒血症"),
}
TISSUES = {
    "Lung": ("肺", "肺组织", "lung tissue"),
    "Ileum": ("回肠", "末端回肠", "回肠末端", "terminal ileum"),
    "Blood": ("血液", "血", "外周血", "peripheral blood"),
    "Skin": ("皮肤",),
    "Periodontal tissue": ("Periodontium", "Periodontal tissues", "牙周组织", "牙周"),
}


def _read(file, digest):
    data = file.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError("Changed study release. Verify S357 before use.")
    return data


@lru_cache(maxsize=1)
def _models():
    rows = json.loads(_read(_D / "models357.json", _MODEL_HASH))
    for name, digest in _HASHES.items():
        _read(RNA.DATA / name, digest)
    keys = json.loads((RNA.DATA / "keys.json").read_bytes())
    if (
        len(rows) != 8
        or len({r["source"] for r in rows}) != 8
        or any(
            keys[r["position"]] != r["key"]
            or r["site"] == RNA.SITES.get(r["disease"])
            or r["level"] != "all"
            or r["n1"] + r["n2"] != r["donors"]
            for r in rows
        )
    ):
        raise ValueError("Unexpected donor scope.")
    return tuple(rows)


def options():
    """Fresh mapping of supported disease codes to canonical tissue names."""
    return {
        dx: list(dict.fromkeys(r["site"] for r in _models() if r["disease"] == dx))
        for dx in DISEASES
    }


def query(gene, disease, tissue, control="any"):
    """Exact selection returning individual studies. No pooled effect or independence claim.

    n1/n2 are fitted donors. test_n1/test_n2, effect, interval, P and q all require
    an actual gene test. Only reviewed whole-profile comparisons are eligible.
    """
    if (
        not isinstance(gene, str)
        or len(gene) > 100
        or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_.-]{0,59}", gene.strip())
    ):
        raise ValueError("Provide one exact gene symbol.")
    gene = gene.strip().upper()
    disease = RNA._normalize(disease, DISEASES)
    tissue = RNA._normalize(tissue, TISSUES)
    control = RNA._normalize(control, {k: RNA.CONTROLS[k] for k in ("any", "study", "healthy")})
    out = dict(
        scope=SCOPE,
        gene=gene,
        disease=disease,
        tissue=tissue,
        control=control,
        status="unsupported",
        indexed=None,
        rows=[],
        projects=[],
        source_count=0,
        donor_sources=0,
        matrix_studies=0,
        tested_rows=0,
        untested_rows=0,
        tested_donor_sources=0,
        tested_matrix_studies=0,
    )
    if not control or tissue not in options().get(disease, []):
        return out
    known = gene in RNA._index()[0]
    rows = []
    for spec in _models():
        if (
            spec["disease"] != disease
            or spec["site"] != tissue
            or control not in ("any", spec["control"])
        ):
            continue
        row = RNA._donor(spec, gene)
        if row["status"] == "tested":
            if any(row[k] is None for k in RNA.SCORES) or not (
                row["lo"] <= row["effect"] <= row["hi"] and 0 <= row["p"] <= row["q"] <= 1
            ):
                raise ValueError("Invalid S67 estimate.")
            direction = "higher" if row["effect"] > 0 else "lower" if row["effect"] < 0 else "zero"
            row.update(test_n1=row["n1"], test_n2=row["n2"], reason=None, direction=direction)
        else:
            # Exact225 needs the symbol even on empty result tables.
            row.update(
                test_n1=None,
                test_n2=None,
                direction=None,
                reason="not_in_model" if known else "outside_gene_index",
                url=row["model_url"] + "&" + urlencode({"gene": gene}),
            )
        row.update(
            effect_status=row["status"],
            test_unit="donors",
            bh_tests=row["genes"],
            scope=SCOPE,
            feature=None,
            gene_row=None,
            mean1=None,
            mean2=None,
        )
        rows.append(row)
    tested = [r for r in rows if r["status"] == "tested"]
    n = len(tested)
    out.update(
        status="ok" if n else "not_measured" if rows else "no_comparison",
        indexed=known,
        rows=rows,
        projects=sorted(r["project"] for r in tested),
        source_count=n,
        donor_sources=n,
        tested_rows=n,
        untested_rows=len(rows) - n,
        tested_donor_sources=n,
    )
    return out


lookup = query
