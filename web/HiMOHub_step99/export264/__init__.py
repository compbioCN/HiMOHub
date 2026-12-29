"""Source-checked bulk/microarray saved-result ZIP. No mutation of any public response."""

from pathlib import Path
from urllib.parse import urlencode, quote
from links258 import CARDS
from .archive264 import stream, PART_SIZE

SOURCES = {
    "profile": "Full source file, row inventory and column count match.",
    "profile_other_columns": "Source file and row inventory match. Saved and matrix column counts differ.",
    "model": "The expression model uses the same matrix key.",
    "legacy_linked": "Source file and archived comparison link agree. The model may use a subset.",
    "legacy_file": "Unambiguous source file, without a matrix comparison link. The model may use a subset.",
    "legacy_study": "Study level only. No verified source matrix.",
}
FIELDS = {
    "profiles": ("feature", "gene", "samples", "mean", "median", "sd", "iqr", "p"),
    "bulk": ("gene", "effect", "lo", "hi", "p", "q", "case_mean", "reference_mean"),
    "legacy": ("gene", "feature", "effect", "lo", "hi", "p", "q", "q_recomputed"),
}


def prepare(bulk, assays, d):
    idx = str(d.get("idx", ""))
    result = d.get("result", "")
    current = d.get("key", "")
    q = d.get("q", "").strip()
    if len(q) > 80:
        raise ValueError("Search up to 80 characters.")
    card = CARDS.get(idx)
    if not card or result not in card["saved"] or current not in card["matrices"]:
        raise ValueError("Choose a saved result and an expression matrix from the same study.")
    desc = assays.keys.get(result)
    rec = bulk.index((bulk.W / "index.json").stat().st_mtime_ns).get(idx)
    if (
        not rec
        or not desc
        or desc["project"] != card["project"]
        or rec["project"] != card["project"]
        or [t["key"] for t in rec["matrices"]] != card["matrices"]
        or desc["key"] != result
        or tuple(desc["fields"]) != FIELDS.get(desc["source"])
    ):
        raise ValueError("The saved table does not match this study.")
    src = card["links"][result]
    origin = src["matrix"]
    selected = next(r for r in rec["matrices"] if r["key"] == current)
    source = next((r for r in rec["matrices"] if r["key"] == origin), None)
    if (origin and not source) or src["evidence"] not in SOURCES:
        raise ValueError("The source could not be verified.")
    n = desc["rows"]
    fields = list(FIELDS[desc["source"]])
    key = desc["key"]
    base = "/assay?" + urlencode({"idx": idx, "key": key})
    path = (
        base
        + "#result?"
        + urlencode({"result": key, **({"feature": q} if q else {})}, quote_via=quote)
    )
    partner = desc.get("ref")
    meta = {
        "study": rec["project"],
        "study_index": int(idx),
        "result_id": key,
        "result_name": desc["name"],
        "result_kind": desc["source"],
        "reopen_filtered_result": path,
        "download_full_npz": "/api/omdownload?" + urlencode({"key": key}),
        "query": q,
        "search_fields": [name for name in fields if name in ("gene", "feature")],
        "filter": "Case-insensitive literal substring in any listed field. Outer whitespace is ignored. An empty query returns all rows.",
        "scope": "All matching rows in saved order across every page. Reopen starts on the first page.",
        "total_result_rows": n,
        "source_matrix_id": origin or None,
        "source_relation": src["evidence"],
        "source_evidence": SOURCES[src["evidence"]],
        "source_platform": src.get("platform") or None,
        "source_matrix_label": source["label"].strip() if source else None,
        "source_matrix_columns": source["n"] if source else None,
        "source_matrix_path": "/assay?" + urlencode({"idx": idx, "key": origin})
        if origin
        else None,
        "viewed_matrix_id": current,
        "viewed_matrix_columns": selected["n"],
        "viewed_matrix_is_source": (current == origin) if source else None,
        "viewed_matrix_path": "/assay?" + urlencode({"idx": idx, "key": current}),
        "assay": desc["assay"],
        "tissue_or_context": desc.get("site"),
        "analysis_unit": desc["unit"],
        "saved_profile_columns": desc.get("samples"),
        "recorded_group_1": desc.get("case") if partner else None,
        "recorded_reference": partner if partner else None,
        "reported_n_only": desc.get("case") if not partner else None,
        "denominator": (
            "Saved sample columns. Per-feature non-missing counts appear in samples. Repeated samples may share donors."
            if desc["source"] == "profiles"
            else "Recorded model counts use the analysis unit. Do not sum across groups or substitute matrix columns."
            if partner
            else "Only one count is reported. The stored zero reference field does not provide a separate reference count."
        ),
        "analysis_scale": desc.get("scale"),
        "method": desc.get("method"),
        "statistics": (
            "Descriptive summary. No group comparison."
            if desc["source"] == "profiles"
            else "Filtering preserves the original statistics. No P values or multiple-testing corrections are recomputed."
        ),
        "duplicates": "Repeated features remain separate. result_row is the one-based position in the full saved result, not a matrix row.",
        "missing": "An empty numeric field denotes a missing or non-finite value. Blank metadata means unavailable or not applicable.",
        "paths": "Open relative paths on the same HiMOHub installation.",
        "format": "UTF-8 TSV with BOM. Import gene and feature columns as text. Ordered result parts hold up to "
        + str(PART_SIZE)
        + " records each.",
        "text_encoding": "TSV text uses backslash escapes for backslash, tab, CR, LF and control characters. Remove one initial apostrophe before unescaping. It protects spreadsheet formulas and literal leading apostrophes. JSON preserves the submitted filter.",
    }
    return meta, fields, assays.file(key)


def install(bulk, assays):
    if getattr(bulk, "export264", False):
        return
    if not getattr(bulk, "links258", False):
        raise RuntimeError("Load links258 before export264.")
    orig = bulk.download

    def download(d):
        if d.get("view") != "review264":
            return orig(d)
        meta, columns, path = prepare(bulk, assays, d)
        return (
            "HiMOHub-" + str(meta["study_index"]) + "-" + meta["result_id"] + "-review.zip",
            "application/zip",
            stream(meta, columns, path),
        )

    bulk.download = download
    bulk.export264 = True


def build(out, src=None):
    from .ui264 import js

    root = Path(out)
    root.mkdir(exist_ok=True, parents=True)
    base = (
        Path(src)
        if src
        else Path(__file__).resolve().parents[2] / "HiMOHub_step258/public/assay14.js"
    )
    (root / "assay14.js").write_text(js(base.read_text()))
