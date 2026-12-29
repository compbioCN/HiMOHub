"""Eight clinically reviewed, cell-specific single-cell fits. Offline reads only."""

import csv
from functools import lru_cache
from hashlib import sha256
import io
import json
from pathlib import Path
import re
from urllib.parse import urlencode

if __package__ and "." in __package__:
    from .. import rnacatalog296 as RNA
else:
    import rnacatalog296 as RNA


_ROOT = Path(__file__).resolve().parent
_APPROVED = _ROOT.parent / "coverage342/models.tsv"
_MODEL_HASH = "3b60d0ad08a4b27559435677de8ac96aad26b152967c659baaa9860b693681ed"
_HASHES = {
    "keys.json": "5060e3650af03284b88b1503684783c2d5ef27751ef9d05c026dec8e66abb453",
    "genes.json": "af8ffaf1f11be8ef98e23dfeacbee2f023da9baa0d7bac7d2b26225f54befe95",
    "offset.npy": "a49dee55987299c02896792013591c63b5d50ae5792c843b95bec4620e7d381c",
    "catalog.json": "12310f92733d9fb74112368f794a26d842ca21960dc96f4103e994815b68a2d4",
}
_DISEASES = {
    "PsO": ("psoriasis", "银屑病", "06.01"),
    "SSc": ("systemic sclerosis", "系统性硬化症", "系统性硬化病", "01.05"),
}
_CELLS = {
    "PsO": {
        "T": ("T cells", "T cell", "T细胞", "T 细胞"),
        "DC": ("Dendritic cells", "Dendritic cell", "树突状细胞"),
    },
    "SSc": {
        "Fibroblast": ("Fibroblasts", "成纤维细胞"),
        "PI16": (
            "PI16+ adventitial-like fibroblasts",
            "PI16+ fibroblasts",
            "PI16+ 外膜样成纤维细胞",
        ),
    },
}
_KEYS = {
    "T": "T",
    "DC": "DC",
    "Fibroblast": "Fibroblast",
    "PI16": "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10",
}
_PREPARATION = {
    72: "Skin immune cell isolation at baseline",
    248: "Skin biopsies at baseline",
    75: "Skin, including two sorted preparations from one control donor",
    250: "Whole forearm skin in two batches, both containing cases and controls",
}
_CLINICAL = {
    "PsO": dict(
        control="nonlesional",
        exposure="Baseline before index risankizumab",
        case_definition="Lesional psoriasis skin at baseline",
        control_definition="Non-lesional skin from the same donor at baseline",
    ),
    "SSc": dict(
        control="healthy",
        exposure="Treatment status not established",
        case_definition="Skin from donors with systemic sclerosis",
        control_definition="Skin from healthy donors",
    ),
}


def _choice(raw, choices):
    if not isinstance(raw, str) or len(raw) > 100:
        raise ValueError("Select a reviewed disease and population.")
    value = " ".join(raw.split()).casefold()
    for key, words in choices.items():
        if any(value == word.casefold() for word in (key, *words)):
            return key
    raise ValueError("Select a reviewed disease and population.")


def _verified(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError("Study evidence release changed. Re-audit the model manifest.")
    return data


@lru_cache(maxsize=1)
def _models():
    # Only public model definitions are cached. No queries, chat or responses.
    manifest = _verified(_APPROVED, _MODEL_HASH)
    for name, digest in _HASHES.items():
        _verified(RNA.DATA / name, digest)
    positions = {k: j for j, k in enumerate(json.loads((RNA.DATA / "keys.json").read_bytes()))}
    records = []
    for r in csv.DictReader(io.StringIO(manifest.decode("utf-8")), delimiter="\t"):
        if r["use"] != "separate_study_records":
            continue
        dx, i, key = r["disease"], int(r["study_id"]), r["model"]
        cell = _choice(r["population"], _CELLS[dx])
        if r["clusters"] != _KEYS[cell] or key not in positions:
            raise ValueError("Unexpected study population or model.")
        project = r["project"].split("/", 1)[1]
        paired = r["design"] == "paired"
        n1, n2 = int(r["fitted_1"]), int(r["fitted_2"])
        p1, p2 = int(r["profiles_1"]), int(r["profiles_2"])
        row = dict(
            kind="donor",
            id=i,
            study=r["project"],
            project=project,
            source=r["registered_source"],
            disease=dx,
            key=key,
            cell=cell,
            population=r["population"],
            level=r["level"],
            clusters=r["clusters"],
            mode=r["modality"],
            tissue=r["tissue"],
            unit="donor",
            case=r["group_1"],
            ref=r["group_2"],
            paired=paired,
            design=r["design"],
            n1=n1,
            n2=n2,
            donors=int(r["distinct_donors"]),
            profiles=p1 + p2,
            profiles_1=p1,
            profiles_2=p2,
            genes=int(r["tested_genes"]),
            position=positions[key],
            scale="log2 fold change",
            method="Donor pseudobulk, limma-voom",
            adjustment=r["adjustment"],
            correction="BH within model",
            ci_level=0.95,
            preparation=_PREPARATION[i],
            scope=r["scope"],
            caveat=r["caveat"],
            url=r["path"],
            model_url=r["path"],
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + project,
            **_CLINICAL[dx],
        )
        records.append(row)
    expected = {
        (dx, cell, i)
        for dx, ids in [("PsO", (72, 248)), ("SSc", (75, 250))]
        for cell in _CELLS[dx]
        for i in ids
    }
    if len(records) != 8 or {(r["disease"], r["cell"], r["id"]) for r in records} != expected:
        raise ValueError("Incomplete study evidence release.")
    return tuple(
        sorted(
            records,
            key=lambda r: (r["disease"], list(_CELLS[r["disease"]]).index(r["cell"]), r["id"]),
        )
    )


def options():
    """Return a fresh dictionary of disease and population codes with display names."""
    return {
        disease: {cell: names[0] for cell, names in groups.items()}
        for disease, groups in _CELLS.items()
    }


def query(disease, gene, population=None):
    """Return original results separately within the reviewed diagnosis and population.

    n1 and n2 always denote the fitted model sizes. For an untested gene,
    test_n1, test_n2 and all five statistics are null. Scope is never broadened.
    """
    disease = _choice(disease, _DISEASES)
    if population is not None:
        population = _choice(population, _CELLS[disease])
    if (
        not isinstance(gene, str)
        or len(gene) > 100
        or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9._-]{0,59}", gene.strip())
    ):
        raise ValueError("Enter a single gene symbol.")
    gene = gene.strip().upper()
    models = _models()
    known = gene in RNA._index()[0]
    rows = []
    for spec in models:
        if spec["disease"] != disease or (population is not None and spec["cell"] != population):
            continue
        row = RNA._donor(spec, gene)
        tested = row["status"] == "tested"
        if tested:
            if any(row[k] is None for k in RNA.SCORES) or not (
                row["lo"] <= row["effect"] <= row["hi"] and 0 <= row["p"] <= row["q"] <= 1
            ):
                raise ValueError("Invalid indexed study evidence.")
        else:
            # Exact225 needs the symbol even for an empty result. Without it the
            # study page defaults to the top-ranked, unrelated gene.
            row["url"] = row["model_url"] + "&" + urlencode({"gene": gene})
        row.update(
            effect_status=row["status"],
            reason=None if tested else ("not_in_model" if known else "outside_gene_index"),
            test_n1=row["n1"] if tested else None,
            test_n2=row["n2"] if tested else None,
            test_unit="donors",
            bh_tests=row["genes"],
        )
        rows.append(row)
    count = sum(row["status"] == "tested" for row in rows)
    return dict(
        disease=disease,
        gene=gene,
        population=population,
        indexed=known,
        tissue="skin",
        scope=rows[0]["scope"],
        caveat=rows[0]["caveat"],
        rows=rows,
        tested=count,
        untested=len(rows) - count,
        **_CLINICAL[disease],
    )
