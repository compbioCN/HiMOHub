"""Read-only API for the CosMx fluorescence maps and Supplementary Fig. 28."""

import csv
from functools import lru_cache
import json
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
METHODS = {
    "map": (
        "Each point is a segmented cell centroid in local image pixels. X increases right and Y down. "
        "Colors show log₂(1 + mean fluorescence) standardized separately within each channel and field "
        "using the population SD. Supplementary Fig. 28E used psoriasis field 109 with limits of ±2 SD."
    ),
    "neighborhood": (
        "Supplementary Fig. 28F–I compared neighboring marker intensity around cells in the "
        "upper and lower CD45 quartiles. Near and far are high-minus-low differences in mean "
        "log₂(1 + fluorescence) at neighbor ranks 1–6 and 19–24. The distance contrast is near minus far. "
        "Euclidean ranks exclude the anchor and never cross fields."
    ),
    "units": (
        "Fields receive equal weight within each specimen. Paired lesional and nonlesional specimens "
        "receive equal weight within each psoriasis participant. Study means give equal weight to each "
        "analysis unit, including all groups in that study."
    ),
    "test": (
        "The 95% confidence interval and two-sided one-sample t test apply to the study mean of the "
        "near-minus-far contrasts against zero. Benjamini–Hochberg adjustment covers the six study and "
        "marker combinations. These tests do not compare clinical groups."
    ),
    "colocalization": (
        "Exploratory same-cell co-localization uses Spearman’s ρ across segmented cells and "
        "the count at or above both field-specific 75th percentiles. Expected overlap under "
        "independence is the product of the two high counts divided by field size. The study ρ "
        "is a mean of field correlations. These measures are separate from the published tests."
    ),
    "limits": (
        "These fluorescence channels describe relative signal. Neighbor ranks vary in physical distance. "
        "Same-cell overlap cannot establish molecular interaction, subcellular overlap or RNA–protein "
        "co-expression. IFN and S100 proteins were not measured in this analysis."
    ),
}
TEXT = {"project", "id", "group", "target", "group_code", "filename", "url"}
INTEGERS = {
    "record",
    "fov",
    "cells",
    "n",
    "fields",
    "high",
    "low",
    "target_high",
    "both",
    "specimens",
}


def _rows(name):
    with (HERE / "download" / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            yield {
                k: s if k in TEXT else int(s) if k in INTEGERS else float(s) for k, s in row.items()
            }


@lru_cache(maxsize=1)
def _data():
    meta = json.loads((HERE / "projects.json").read_text(encoding="utf-8"))
    studies = {r["project"]: r for r in meta["projects"]}
    lookup = {
        (r["project"], r["target"]): dict(
            summary=r, units=[], analysis_units=[], fields=[], by_id={}
        )
        for r in _rows("summary")
    }
    for table, name in (("specimens", "units"), ("units", "analysis_units"), ("fields", "fields")):
        for row in _rows(table):
            dataset = lookup[(row["project"], row["target"])]
            if name == "fields":
                dataset["by_id"][row["id"]] = row
                row = {k: row[k] for k in ("id", "record", "group", "fov", "cells")}
            dataset[name].append(row)
    return meta, studies, lookup


def _points(field, target):
    # ZIP keys are always selected from the internal field index.
    with ZipFile(HERE / "maps.zip") as maps:
        data = json.loads(maps.read(field["id"]))
    if target == "PanCK":
        return [
            [x, y, a, k, za, zk, (b & 1) | ((b & 4) >> 1)] for x, y, a, _, k, za, _, zk, b in data
        ]
    return [[x, y, a, t, za, zt, b & 3] for x, y, a, t, _, za, zt, _, b in data]


def api(q):
    """q has flat string values. Reject cross-study and unsupported field/target combinations."""
    meta, studies, lookup = _data()
    view = q.get("view") or "field"
    if view == "meta":
        return dict(**meta, methods=METHODS)
    if view != "field":
        raise ValueError("Choose a spatial protein field or metadata.")
    project = (q.get("project") or "GSE314158").removeprefix("GEO/")
    if project not in studies:
        raise ValueError("Unknown spatial protein study.")
    study = studies[project]
    target = q.get("target") or study["targets"][0]
    if target not in study["targets"]:
        raise ValueError("This marker is unavailable for the selected study.")
    details = lookup[(project, target)]
    field_id = q.get("field") or study["default_field"]
    if field_id not in details["by_id"]:
        raise ValueError("Choose a field from the selected study.")
    field = details["by_id"][field_id]
    return dict(
        **meta,
        project=project,
        target=target,
        methods=METHODS,
        fields=details["fields"],
        field=field,
        units=details["units"],
        analysis_units=details["analysis_units"],
        summary=details["summary"],
        points=_points(field, target),
    )
