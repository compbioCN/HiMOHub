"""Provenance for existing public study comparisons and archived enrichment tables."""

from pathlib import Path
import json
from urllib.parse import urlencode, quote
import numpy as np
from links258 import CARDS
from export264 import SOURCES
from .archive267 import stream
from . import large267

D = Path(__file__).resolve().parent
FAMILY = json.loads((D / "basis.json").read_text())
EVIDENCE = {
    **SOURCES,
    "computed": "Comparison indexed directly to this source matrix. Model counts reflect its selected subset.",
    "imported": "Deposited comparison only. Individual expression columns and group counts are unavailable.",
}


def encode(p):
    return urlencode({k: v for k, v in p.items() if v != ""}, quote_via=quote)


def limits(bulk, d):
    idx = str(d.get("idx", ""))
    view = d.get("section")
    key = d.get("key", "")
    de = d.get("de", "")
    card = CARDS.get(idx)
    if (
        not card
        or de not in card["comparisons"]
        or view not in ("de", "pathways")
        or de not in FAMILY
    ):
        raise ValueError("Choose a saved comparison from this study.")
    if key not in card["matrices"] if card["matrices"] else bool(key):
        raise ValueError("Choose the expression matrix shown with the comparison.")
    lib = d.get("library", "")
    rank = d.get("rank", "")
    term = d.get("term", "").strip()
    if len(term) > 256 or any(c in term for c in "\r\n"):
        raise ValueError("Search up to 256 characters on one line.")
    if (
        (view == "de" and (lib or rank))
        or rank not in ("", "ora")
        or (lib and lib not in {t[0] for t in bulk.defs()})
    ):
        raise ValueError("Choose a recorded pathway library and order.")
    opts = dict(view=view, idx=idx, key=key, de=de, term=term, library=lib, rank=rank)
    project, active, meta = bulk.resolve(opts)
    pair = next((p for p in project["comparisons"] if p["key"] == de), None)
    if (
        not pair
        or key != active
        or project["project"] != card["project"]
        or card["matrices"] != [m["key"] for m in project["matrices"]]
        or pair["rows"] != FAMILY[de]["rows"]
        or pair["enrichment"] != FAMILY[de]["sets"]
    ):
        raise ValueError("The comparison is unavailable for this study.")
    if (
        view == "pathways"
        and not key
        and not any(p.get("enrichment") for p in project["comparisons"])
    ):
        raise ValueError("This study has no archived enrichment results.")
    return card, project, pair, meta, opts


def extract(bulk, d):
    card, project, pair, current, p = limits(bulk, d)
    idx, key, de, view = p["idx"], p["key"], p["de"], p["view"]
    path = view == "pathways"
    src = card["links"][de]
    origin = src["matrix"]
    evidence = src["evidence"]
    matrix = next((r for r in project["matrices"] if origin and r["key"] == origin), None)
    if origin and not matrix:
        raise ValueError("The comparison source was not verified.")
    filter267 = {
        "section": view,
        "de": de,
        "term": p["term"],
        "library": p["library"],
        "rank": p["rank"],
    }
    reopen = "/assay?" + encode({"idx": idx, "key": key}) + "#review267?" + encode(filter267)
    columns, left, right, values, sort, info = (
        large267.fast(bulk, pair)
        if not path and de == large267.ID
        else bulk.tab(project, key, current, p)
    )
    support = FAMILY[de]
    if info.get("key") != de or len(values) != support["sets" if path else "rows"]:
        raise ValueError("The saved comparison changed.")
    order = np.argsort(sort, kind="stable")
    q = p["term"].upper()
    if q:
        order = np.array(
            [j for j in order if q in left[j].upper() or q in right[j].upper()], dtype=int
        )
    if p["library"]:
        order = order[left[order] == p["library"]]
    if path:
        raw = np.load(bulk.W / "tests" / (de + ".npy"), allow_pickle=False, mmap_mode="r")
        # A pathway definition is an indexed row. Names need not be unique.
        identifiers = raw[:, 0].astype(int) + 1
        labels = bulk.defs()
        if any(
            x < 1 or x > len(labels) or labels[x - 1][:2] != [left[i], right[i]]
            for i, x in enumerate(identifiers)
        ):
            raise ValueError("A pathway does not match the recorded definition.")
        del raw

    def rows():
        for j in order:
            row = [str(left[j]), str(right[j]), *values[j].tolist(), int(j) + 1]
            if path:
                row.append(int(identifiers[j]))
            yield row

    ref = pair.get("ref")
    case = pair.get("case")
    known = type(case) is int and case > 0
    both = known and type(ref) is int and ref > 0
    details = {
        "study": project["project"],
        "study_index": int(idx),
        "assay": project["assay"],
        "comparison_id": de,
        "comparison": pair["name"],
        "table": "Study enrichment" if path else "Study comparisons",
        "reopen_filtered_result": reopen,
        "original_filtered_tsv": "/api/bk31/download?" + encode(p),
        "query": p["term"],
        "search_fields": list(columns[:2]),
        "library_filter": p["library"] or None,
        "filter": "Case-insensitive literal substring in either search field after trimming the query. Blank selects all rows. The library filter, if present, is exact.",
        "order": (
            ("ORA P" if p["rank"] == "ora" else "Rank P") + " ascending"
            if path
            else ("P ascending" if support["finite_p"] else "Absolute difference descending")
        )
        + ". Ties keep source order.",
        "matched_rows": len(order),
        "total_result_rows": len(values),
        "scope": "All matching rows across pages. The link opens the first page of this selection.",
        "source_matrix_id": origin or None,
        "source_relation": evidence,
        "source_evidence": EVIDENCE[evidence],
        "source_platform": src.get("platform") or None,
        "source_matrix_label": matrix["label"].strip() if matrix else None,
        "source_matrix_columns": matrix["n"] if matrix else None,
        "source_matrix_path": "/assay?" + encode({"idx": idx, "key": origin}) if origin else None,
        "viewed_matrix_id": key or None,
        "viewed_matrix_columns": current.get("n") if key else None,
        "viewed_matrix_is_source": key == origin if matrix else None,
        "analysis_unit": pair["unit"],
        "recorded_group_1": case if both else None,
        "recorded_reference": ref if both else None,
        "reported_n_only": case if known and not both else None,
        "denominator": (
            "Model counts use the reported unit. Paired groups may overlap. Do not sum counts or substitute matrix columns."
            if both
            else "One count is reported. No separate reference count is available."
            if known
            else "The deposited comparison lacks group counts."
        ),
        "analysis_scale": pair["scale"],
        "method": pair["method"],
        "comparison_rows": support["rows"],
        "rows_with_p": support["finite_p"],
        "rows_with_fdr": support["finite_q"],
        "fdr_source": (
            "The displayed FDR is the archived q field, not the separate within-contrast q_recomputed field."
            if evidence.startswith("legacy_")
            else "BH over the complete set of tested rows in this recorded comparison."
            if evidence == "computed"
            else "The archived q column. The original adjustment scope cannot be inferred from the displayed rows."
        )
        if support["finite_q"]
        else "No FDR was deposited.",
        "statistics": "All recorded P values and FDRs are retained without refitting or correction after filtering.",
        "duplicates": "Repeated labels are separate records. result_row is the one-based row in the stored result before sorting, pagination and filtering. It is not an expression-matrix row.",
        "missing": "Empty numeric cells indicate missing or non-finite values. Empty metadata means unavailable or not applicable.",
        "paths": "Relative links reopen on the same HiMOHub installation.",
        "format": "UTF-8 TSV with BOM. Import identifiers as text. Original fields precede appended row identifiers.",
        "text_encoding": "TSV text escapes backslash, tab, CR, LF and control characters. Remove one leading apostrophe before unescaping. It protects formulas and literal leading apostrophes. JSON preserves the query.",
    }
    if support.get("changed"):
        details.update(
            current_gene_labels_changed=support["changed"],
            updated_eligible_gene_count=support["updated_unique_genes"],
            current_gene_analysis_path=support.get("current_url"),
            annotation_scope="The archived comparison had no mapped gene background. Current gene labels are for identification only. A current gene analysis uses updated annotations and separate tests.",
            current_arm_match=(
                "Same selected sample columns and grouping. Current gene-level tests are separate from the stored feature-level comparison."
                if support.get("current_url")
                else "The published comparison was tissue-specific. Named groups in the current interface combine tissues. No automatic link is supplied."
            ),
        )
    if path:
        details.update(
            tested_sets=support["sets"],
            tested_by_library=support["libraries"],
            correction=(
                "Rank and ORA P values were BH-adjusted separately across every eligible set in all libraries for this comparison, before any display filter."
                if support["sets"]
                else "No eligible pathway results were archived."
            ),
            genes_in_background=support["eligible_genes"] if support["verified"] else None,
            genes_with_fdr=support["eligible_with_fdr"] if support["verified"] else None,
            ora_hits_in_background=support["hits"] if support["verified"] else None,
            background=(
                "The archived calculation retained nonempty, unique gene symbols with finite effect and P. Each tested set contained at least five background genes and left at least four outside."
                if support["verified"]
                else "The exact background could not be reproduced from the accessible inputs."
            ),
            rank_test="Competitive signed rank test based on signed negative log10(P).",
            ora_test="Upper-tail hypergeometric test. Hits use recorded gene FDR < 0.05, combining both directions.",
            definition="definition_row is the one-based gene set identifier in the archived study library catalog. result_row identifies the original enrichment table row.",
        )
    details["columns"] = [*columns, "result_row"] + (["definition_row"] if path else [])
    return details, rows()


def install(bulk):
    if getattr(bulk, "compare267", False):
        return
    if not getattr(bulk, "export264", False):
        raise RuntimeError("Load export264 before compare267.")
    prior = bulk.download

    def download(d):
        if d.get("view") != "review267":
            return prior(d)
        info, rows = extract(bulk, d)
        name = (
            "HiMOHub-"
            + str(info["study_index"])
            + "-"
            + info["comparison_id"]
            + "-"
            + d["section"]
            + "-review.zip"
        )
        return name, "application/zip", stream(info, rows)

    bulk.download = download
    bulk.compare267 = True


def build(out, src=None):
    from .ui267 import js

    target = Path(out)
    target.mkdir(parents=True, exist_ok=True)
    base = Path(src) if src else D.parents[1] / "HiMOHub_step258/public/bk31.js"
    (target / "bk31.js").write_text(js(base.read_text()))
