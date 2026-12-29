"""Reconcile public study summaries with current grouping. Never change source rows or models."""

import json
import gzip
from pathlib import Path

D = Path(__file__).resolve().parent
_REVISED = {62, 77, 80, 99, 118, 125, 129, 145, 173, 179, 186, 228, 232, 233, 234, 236}
_ROUTE = "/api/browse30/catalog"


def _counts(studies, original, registry):
    updates = []
    changed = set()
    for i, (s, o, r) in enumerate(zip(studies, original, registry, strict=True)):
        if s["id"] != i or o["id"] != i or o["n"] != s["n"]:
            raise ValueError("Unexpected study order or profile count")
        # A sole donor code is not a grouping factor. Fall back to the original
        # count, never to the number of samples, units or GEO accessions.
        before = o["donors"], o["linked"]
        field = r["fields"].get("donor")
        current = (len(field["labels"]), sum(field["totals"])) if field else before
        codes, linked = current
        if (
            codes != s["donors"]
            or not (0 <= codes <= linked <= s["n"])
            or bool(codes) != bool(linked)
        ):
            raise ValueError(f"Unexpected donor coverage, project {i}")
        source = "atlas" if codes else "none"
        if current != before:
            if (
                not field
                or "checked against design" not in field.get("source", "")
                or codes <= before[0]
                or linked <= before[1]
            ):
                raise ValueError(f"Unrecognized donor revision, project {i}")
            # study model recover.py uses the explicit GEO donor field for 77
            # and study-specific subject codes in sample titles for the rest.
            source = "geo_donor_field" if i == 77 else "geo_subject_codes"
            changed.add(i)
        updates.append(
            dict(
                donors=codes,
                linked=linked,
                original_donors=before[0],
                original_linked=before[1],
                donor_source=source,
            )
        )
    if len(updates) != 260 or changed != _REVISED or sum(o["n"] for o in original) != 23031807:
        raise ValueError("Re-audit study coverage for the new release")
    return updates


def install(b, public_cat, service42, release69):
    """Run once after drilldown and all analysis overlays, before serving requests."""
    from web69 import object_data, encode

    if getattr(release69, "_info208", False):
        return
    updates = _counts(public_cat["studies"], b.sc._STUDIES, service42.registry)

    def apply(studies):
        return [dict(s, **u) for s, u in zip(studies, updates, strict=True)]

    # Refresh the exact catalogue already served by web69, including its
    # content-derived URL and ETag. Leave b.S / b.C and other fields intact.
    catalog = json.loads(release69.public[_ROUTE][0])
    if any(s["id"] != i for i, s in enumerate(catalog["studies"])):
        raise ValueError("Snapshot order")
    catalog["studies"] = apply(catalog["studies"])
    raw, _, etag = object_data(encode(catalog))
    previous = b.sc.query

    def query(args):
        out = previous(args)
        if args.get("view", "info") != "info" or not out.get("ready"):
            return out
        i = out["id"]
        return dict(out, **updates[i])

    public_cat["studies"] = apply(public_cat["studies"])
    release69.public[_ROUTE] = (raw, gzip.compress(raw, compresslevel=9, mtime=0), etag)
    b.sc.query = query
    release69._info208 = True


def server_patch(src, once):
    return once(
        src,
        "def tsv(rows):",
        "import info208\ninfo208.install(b,public_cat,service42,release69)\ndef tsv(rows):",
    )


def _once(src, old, new):
    if src.count(old) != 1:
        raise ValueError("Unexpected study entry point " + old)
    return src.replace(old, new)


def metadata(src):
    # The aggregate in metadata is the current group code total, not the
    # count of individuals validated for a specific analysis.
    src = _once(
        src, "'Donor IDs in atlas':'Atlas donors'", "'Donor IDs in atlas':'Study donor codes'"
    )
    return _once(
        src,
        "d.counts.map(([k,v]) => field(k,fmt(v)))",
        'd.counts.map(([k,v]) => field(k==="Donor IDs in atlas"?"Study donor codes":k,fmt(v)))',
    )


def main(src):
    src = _once(
        src,
        "async function studyOverview30(root,id,f){",
        (D / "scope208.js").read_text() + "\nasync function studyOverview30(root,id,f){",
    )
    src = _once(
        src,
        " pages30($('#grp'),v.groups,",
        " donorScope208($('#grp'),id)\n pages30($('#grp'),v.groups,",
    )
    src = _once(
        src,
        "donors:'Donor codes'},{},'Study_groups_'",
        "donors:'Original donor codes'},{},'Study_groups_'",
    )
    src = _once(
        src,
        "   return donors17($('#strata42'),id,tab,par)",
        "   donorScope208($('#strata42'),id)\n   return donors17($('#strata42'),id,tab,par)",
    )
    return _once(
        src,
        "  if(tab==='pairs')return donors17(root,id,tab,par)",
        "  if(tab==='pairs')return donorPairs208(root,id,tab,par)",
    )
