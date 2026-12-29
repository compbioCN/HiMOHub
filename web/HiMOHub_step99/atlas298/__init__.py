"""Verify a public whole-section review against S253/S260/S265/S287 records."""

from urllib.parse import urlencode

import across253
import limits287
import sections260
import withdraw265

_REQUIRED = {"kind", "id", "gene", "a", "b", "floor", "condition", "table283", "row283"}
_ALLOWED = _REQUIRED | {"from265", "ref283"}


def _validate(sp, chart):
    if (
        type(chart) is not dict
        or not _REQUIRED <= chart.keys() <= _ALLOWED
        or any(type(v) is not str or len(v) >= 120 for v in chart.values())
        or chart["kind"] != "review"
        or chart["table283"] not in ("all", "changed")
    ):
        raise ValueError("Choose a whole-section review.")
    first = chart.get("from265", "")
    if (
        first
        and (first not in sections260.FLOORS or first == chart["floor"])
        or not first
        and chart["table283"] == "changed"
    ):
        raise ValueError("Choose two different available comparison minima.")
    view = {k: chart[k] for k in ("id", "gene", "a", "b", "floor", "condition")}
    view["kind"] = "sections"
    panel, pool = sections260.validated(sp, view)
    # Reject cross-panel input before querying expression. Exact canonical
    # spelling is necessary for the S283 link to reopen the same review.
    matched = {m["id"]: m for m in pool if across253.INDEX[m["id"]] == panel}
    gene = view["gene"]
    if gene != str(sp.features(panel)[0][sp.lookup(panel, gene)]):
        raise ValueError("Choose the measured gene symbol in the section viewer.")
    row = matched.get(chart["row283"])
    ref = chart.get("ref283", "")
    if (
        not row
        or view["condition"]
        and row["condition"] != view["condition"]
        or ref
        and ref not in matched
    ):
        raise ValueError("Choose a displayed section and a matching scale source.")
    return view, ref, first


def _url(view, row, table, ref, first):
    params = dict(
        id=view["id"],
        view="expression",
        gene=view["gene"],
        across=view["a"] + "," + view["b"],
        floor=view["floor"],
    )
    if view["condition"]:
        params["condition"] = view["condition"]
    if first:
        params.update(from265=first, focus260="changes")
    params.update(table283=table, row283=row)
    if ref:
        params["ref283"] = ref
    return "/spatial?" + urlencode(params)


def _stats(sp, view, row):
    s = limits287.summary(
        sp,
        dict(
            view="map",
            layer="gene",
            summary287="scale",
            anchor287=view["id"],
            id=row["id"],
            gene=view["gene"],
        ),
    )
    n, positive = s["n"], s["detected"]
    # Unassigned positions remain in the whole-section signal, but do not
    # belong to any top-reference group.
    if (
        n != row["n"]
        or sum(row["counts"]) + row["unassigned"] != n
        or not 0 <= positive - sum(row["positive"]) <= row["unassigned"]
        or positive
        and not 0 < s["scale"] <= s["max"]
        or not positive
        and s["max"] != 0
    ):
        raise ValueError("The section and scale records disagree.")
    return dict(
        id=row["id"],
        condition=row["condition"],
        positions=n,
        positive=positive,
        positive_p98=s["scale"] if positive else None,
        peak=s["max"],
    )


def verify(sp, chart):
    """Read only public selectors. Return new JSON-safe records or raise ValueError.

    `id` is the comparison anchor. `row283` is the current section. `ref283`
    optionally sets the color scale, even if outside the condition or minimum.
    The output contains no unverified rendering choices or client measurements.
    """
    view, ref, first = _validate(sp, chart)
    table, row = chart["table283"], chart["row283"]
    panel = across253.summarize(sp, view)
    indices = [panel["names"].index(view[k]) for k in ("a", "b")]
    if any(not any(q["counts"][i] for q in panel["rows"]) for i in indices):
        raise ValueError("Choose two represented top references.")
    measured = {q["id"]: q for q in panel["rows"] if q["means"]}
    if row not in measured or ref and ref not in measured:
        raise ValueError("Choose a measured section.")
    selected = measured[row]
    condition = view["condition"]
    filtering = [q for q in panel["rows"] if not condition or q["condition"] == condition]
    i, j = indices
    floor = int(view["floor"])
    before = int(first) if first else None
    minimum = min(selected["counts"][i], selected["counts"][j])
    eligible = minimum >= floor
    previous = minimum >= before if first else None
    changed = previous is not None and previous != eligible
    if first:
        changes = withdraw265.row_changes(panel, view, first, view["floor"])
        if changed != any(entry["section"] == row for entry in changes["changed"]):
            raise ValueError("Section eligibility does not match the threshold change.")
        n_previous = changes["before"]["eligible"]
        n_eligible = changes["after"]["eligible"]
    else:
        n_previous = None
        n_eligible = sections260.metric(filtering, i, j, floor)[0]["eligible"]
    if table == "changed" and not changed:
        raise ValueError("The section does not appear in the changes table.")
    status = (
        ("Added" if eligible else "Removed")
        if changed
        else ("Included" if eligible else "Below min.")
    )
    required = max(floor, before) if changed else floor

    def groups(q):
        return [
            dict(
                top_reference=panel["names"][k],
                n=q["counts"][k],
                positive=q["positive"][k],
                mean=q["means"][k],
            )
            for k in indices
        ]

    # S253 has already released this gate. Bound scale reads separately and
    # reuse a single lookup when the section is its own explicit reference.
    with across253.gate:
        current = _stats(sp, view, selected)
        locked = None
        if ref:
            locked = dict(current) if ref == row else _stats(sp, view, measured[ref])
            if not locked["positive"]:
                raise ValueError("A locked color scale requires positive positions.")
    source = locked or current
    cut = source["positive_p98"]
    scope = None
    if locked:
        counts = measured[ref]["counts"]
        scope = (
            "outside filter"
            if condition and locked["condition"] != condition
            else "below minimum"
            if min(counts[i], counts[j]) < floor
            else "included"
        )
    sampled = current["positions"] > 35000
    return dict(
        project=panel["project"],
        tissue=panel["tissue"],
        platform=panel["platform"],
        panel_genes=panel["panel_size"],
        position_unit=panel["unit"],
        gene=panel["gene"],
        measure="log1p per 10,000",
        current=current,
        reference=locked,
        scale=dict(
            mode="locked" if locked else "section" if cut else "none",
            source=source["id"] if cut else None,
            upper_limit=cut,
            reference_status=scope,
            statistic="P98 of positive values over all retained positions in the scale source",
        ),
        rendering=dict(
            positions_shown=min(35000, current["positions"]),
            sampled=sampled,
            method="random without replacement" if sampled else "all retained positions",
            seed=17 if sampled else None,
        ),
        comparison=dict(
            anchor=panel["id"],
            table=table,
            condition_filter=condition or None,
            groups=groups(selected),
            reference_groups=groups(measured[ref]) if ref else None,
            minimum_per_side=floor,
            previous_minimum_per_side=before,
            status=status,
            eligible=eligible,
            previous_eligible=previous,
            n_sections=len(filtering),
            n_eligible=n_eligible,
            n_previous=n_previous,
            shortfall_minimum=required,
            shortfalls=[max(0, required - selected["counts"][k]) for k in indices],
            delta=selected["means"][i] - selected["means"][j] if eligible else None,
        ),
        review_url=_url(view, row, table, ref, first),
    )
