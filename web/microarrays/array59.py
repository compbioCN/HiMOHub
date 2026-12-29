"""HiMOHub expression features, gene comparisons and donor-aware single-target plots."""

from pathlib import Path
from functools import lru_cache
from itertools import combinations
from collections import Counter
import json, gzip, csv
import numpy as np

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
ARRAYS = json.loads((BASE / "arrays.json").read_text())
with (BASE / "maps/rescued.tsv").open() as f:
    MAPPINGS = {row["key"]: row for row in csv.DictReader(f, delimiter="\t")}
SPECIAL = "m1431_61768d71e580"


def read(path):
    return json.loads(path.read_text())


@lru_cache(maxsize=12)
def genes(k):
    with gzip.open(DATA / (k + ".genes.gz"), "rt") as f:
        names, ids = zip(*(line.rstrip("\n").split("\t", 1) for line in f))
    return names, ids


def aggregate(k):
    names, ids = genes(k)
    x = np.load(DATA / (k + ".npy"), mmap_mode="r", allow_pickle=False)
    if x.shape != (len(names), ARRAYS[k]["n"]):
        raise ValueError("Gene matrix is not aligned.")
    return x, ids.__getitem__, names.__getitem__, ARRAYS[k]["units"]


def unit(k, meta):
    if meta["paired"]:
        return "pairs"
    if k == SPECIAL:
        return "arrays"
    return "measurements" if meta["missingDonor"] else "donors"


def box_tests(svc, k, m, field, values):
    """Use the selected matrix design, omitting blank labels and matching repeated donors."""
    from review48 import display

    r = svc.INDEX.get(k)
    result = dict(method="", pairs=[], note="", reason="", adjustment="Holm", excluded=0)
    if not r or field not in r["fields"] or field not in m["fields"]:
        result["reason"] = "No verified comparison is available for this grouping."
        return result
    if r["n"] != len(values):
        raise ValueError("Sample count mismatch.")
    vals = np.array(values, dtype=float)[None, :]
    arms = {a: ix for a, ix in r["fields"][field].items() if display(a) in m["fields"][field]}
    used = set()
    for a, ids in arms.items():
        if any(m["samples"][i - 1].get(field) != display(a) for i in ids):
            raise ValueError("Group assignment mismatch.")
        used.update(ids)
    result["excluded"] = len(values) - len(used)
    if len(arms) > 11:
        result["reason"] = "Choose a grouping with at most eleven levels."
        return result
    tests = result["pairs"]
    notes = []
    if result["excluded"]:
        notes.append("Unlinked samples are excluded from tests.")
    skip = 0
    for a, b in combinations(arms, 2):
        try:
            one, two, meta = svc.design(r, dict(field=field, a=a, b=b))
            row = svc.differential(vals, one, two, meta["paired"], None)[0][0]
        except ValueError:
            skip += 1
            continue
        if meta["collapsed"]:
            notes.append("Repeated measurements are averaged per donor and group.")
        if meta["paired"]:
            notes.append("Paired tests use complete donor pairs.")
        elif meta["missingDonor"]:
            notes.append("Measurements without donor IDs are treated as independent.")
        tests.append(
            dict(
                a=display(a),
                b=display(b),
                n1=int(row[1]),
                n2=int(row[2]),
                p=float(row[7]),
                paired=meta["paired"],
                unit=unit(k, meta),
                method="Paired t test" if meta["paired"] else "Welch t test",
            )
        )
    if not tests:
        result["reason"] = (
            "A test requires two eligible groups, at least three observations per group or three complete pairs, and a nonzero standard error."
        )
    else:
        methods = {t["method"] for t in tests}
        result["method"] = tests[0]["method"] if len(methods) == 1 else "Pairwise t tests"
        peak = 0.0
        for j, t in enumerate(sorted(tests, key=lambda t: t["p"])):
            peak = max(peak, (len(tests) - j) * t["p"])
            t["q"] = min(1.0, peak)
        if skip:
            notes.append("Ineligible pairs were omitted.")
    result["note"] = " ".join(dict.fromkeys(notes))
    return result


def design(svc, k, r, d):
    one, two, meta = svc.design(r, d)
    if (
        k == SPECIAL
        and d.get("field") == svc.MANUAL
        and any(17 <= j < 23 for u in one + two for j in u)
    ):
        raise ValueError(
            "Select whole-tissue arrays only. Each fibroblast arm contains just two arrays."
        )
    return one, two, meta


def level(d, k):
    val = d.get("level", "gene" if ARRAYS[k]["mapped_genes"] else "probe")
    if val not in ("gene", "probe") or (val == "gene" and not ARRAYS[k]["mapped_genes"]):
        raise ValueError("Select an available analysis level.")
    return val


def comparison(svc, k, r, d, download):
    view = d.get("view")
    if view not in ("compare", "enrich", "correlation") or download and view != "compare":
        raise ValueError("Unknown expression comparison.")
    one, two, s = design(svc, k, r, d)
    mode = level(d, k)
    is_gene = mode == "gene"
    x, feature, gene, scale = aggregate(k) if is_gene else svc.open_matrix(k, r)
    if view == "correlation":
        labels = gene if is_gene else feature
        return dict(**svc.correlation(d, x, one, two, labels), unit=scale)
    subset = np.asarray(svc.columns(d["rows"], len(x), 250)) - 1 if d.get("rows") else None
    # Restrict the display only after controlling FDR over the full measurement family.
    out, order = svc.differential(x, one, two, s["paired"], None)
    total = len(out)
    s.update(unit=unit(k, s), method="Paired t test" if s["paired"] else "Welch t test")
    if subset is not None:
        order = order[np.isin(out[order, 0], subset)]
        if not len(order):
            raise ValueError("No selected row was testable.")
    if download:
        header = [
            "compare_by",
            "group1",
            "group2",
            "scale",
            "test",
            "row",
            "feature",
            "gene",
            "n1",
            "n2",
            "mean1",
            "mean2",
            "difference",
            "ci_low",
            "ci_high",
            "p",
            "bh_q",
            "analysis_level",
            "bh_tests",
        ]

        def records():
            for row in svc.display_rows(out, order, feature, gene):
                yield [
                    s["field"],
                    s["first"],
                    s["second"],
                    scale,
                    s["method"],
                    *row.values(),
                    mode,
                    total,
                ]

        return (
            "HiMOHub_" + k + "_" + mode + "_comparison.tsv",
            "text/tab-separated-values; charset=utf-8",
            svc.bulk.export(header, records()),
        )
    ora, mapped = (
        svc.enrich(out, gene, d.get("library", "bp")) if is_gene and subset is None else (None, 0)
    )
    if view == "enrich":
        return ora
    shown = (
        order
        if len(order) <= 25000
        else np.r_[order[:3000], order[np.linspace(3000, total - 1, 5000, dtype=int)]]
    )
    return dict(
        summary=s,
        unit=scale,
        total=total,
        requested=len(x),
        hits=int((out[:, 8] < 0.05).sum()),
        nominal=int((out[:, 7] < 0.05).sum()),
        minQ=float(out[:, 8].min()),
        minP=float(out[:, 7].min()),
        selection=len(order),
        level=mode,
        tally=svc.threshold63.register(
            out, shown, key=k, params=d, feature=feature, gene=gene, level=mode, source_n=len(x)
        ),
        rows=list(svc.display_rows(out, shown, feature, gene)),
        ora=ora,
        mapped=mapped,
    )


def install(cached):
    if getattr(cached, "arrays59", False):
        return
    svc = cached.svc
    bulk = svc.bulk
    for k, patch in read(BASE / "metadata/overlay.json").items():
        r = svc.INDEX[k]
        assert (r["idx"], r["n"]) == (patch["idx"], patch["n"])
        for arms in patch["fields"].values():
            ix = sum(arms.values(), [])
            assert len(ix) == len(set(ix)) and min(ix) > 0 and max(ix) <= r["n"]
        r.update(patch)
    previous = cached.run

    def run(d, download):
        k = d.get("key")
        if k not in ARRAYS:
            return previous(d, download)
        k, r = svc.source(d)
        a = ARRAYS[k]
        if d.get("view", "groups") == "groups" and not download:
            groups = previous(d, False)
            return dict(
                groups,
                array=True,
                genes=a["mapped_genes"],
                features=a["features"],
                model=a["model"],
            )
        return comparison(svc, k, r, d, download)

    cached.run = run
    old_resolve = bulk.resolve

    def resolve(d):
        reg, k, m = old_resolve(d)
        if k not in ARRAYS:
            return reg, k, m
        a = ARRAYS[k]
        if a["idx"] != int(m["idx"]) or a["n"] != m["n"]:
            raise ValueError("Array metadata mismatch.")
        m.update(
            mapped_genes=a["mapped_genes"],
            mapped=a["mapped_probes"],
            units=a["units"],
            gene_level=bool(a["mapped_genes"]),
            model_matrix=a["model"],
            multi_probe_genes=a["multi_probe_genes"],
        )
        if a.get("recomputed"):
            m["scores"] = read(DATA / (k + ".score.json"))
        if a["mapped_genes"]:
            m.update(example=a["example"])
            if a["mapped_probes"] * 10 < a["features"]:
                m["array_note"] = (
                    "Fewer than 10% of the source features map to a gene. Gene tests cover this subset only."
                )
        else:
            reason = MAPPINGS.get(k, {}).get("reason") or "No unambiguous gene mapping"
            m.update(
                array_note=reason[:1].upper() + reason[1:] + ". Results use source features.",
                scores=[],
            )
        if a["revised"]:
            ref = MAPPINGS[k]["lookup"]
            if not m["platform"]:
                m["platform"] = ref if ref.startswith("GPL") else "Source annotations"
            m["source"] = (
                "Gene mapping based on "
                + ref
                + ". Multiple probes per gene use the median within each sample."
            )
        if k == SPECIAL:
            qc = read(DATA / (k + ".qc.json"))
            for sample, xy in zip(m["samples"], qc.pop("pc")):
                sample["pc"] = xy
            m.update(qc, transformed=True)
        matrices = []
        for t in reg["matrices"]:
            info = ARRAYS[t["key"]]
            matrices.append(
                dict(t, **{key: info[key] for key in ("mapped_genes", "units", "scores")})
            )
        return dict(reg, matrices=matrices, assay="Microarray"), k, m

    bulk.resolve = resolve
    original = bulk.matrix

    @lru_cache(14)
    def symbols(k):
        with gzip.open(DATA / (k + ".symbols.gz"), "rt") as f:
            return tuple(line.rstrip("\n") for line in f)

    def matrix(k):
        x, ids, g = original(k)
        if k in ARRAYS and ARRAYS[k]["revised"]:
            g = symbols(k)
            if len(g) != len(ids):
                raise ValueError("Probe alignment error.")
        return x, ids, g

    bulk.matrix = matrix
    old_values = bulk.values

    def values(k, m, raw=False):
        if k != SPECIAL:
            return old_values(k, m, raw)
        x, ids, g = matrix(k)
        return (x if raw else np.log2(1.0 + np.asarray(x, dtype=float))), ids, g

    bulk.values = values
    bulk.qc_path = lambda k, suffix: (DATA if k == SPECIAL else bulk.D) / (k + suffix)
    bulk.score_path = lambda k: (DATA if ARRAYS.get(k, {}).get("recomputed") else bulk.D) / (
        k + ".score.npy"
    )
    old_trace = bulk.trace

    def trace(k, m, d):
        z = old_trace(k, m, d)
        field = d.get("field")
        if field and len(z["series"]) == 1:
            if field not in m["fields"]:
                raise ValueError("Unknown grouping.")
            z["stats"] = box_tests(svc, k, m, field, z["series"][0])
        return z

    bulk.trace = trace
    old_download = bulk.download

    def download(d):
        view = d.get("view", "matrix")
        if view not in ("genes", "annotation"):
            return old_download(d)
        _, k, m = resolve(d)
        if k not in ARRAYS or not m["gene_level"]:
            raise ValueError("Gene mappings are unavailable.")
        names, labels = genes(k)
        if view == "genes":
            x = aggregate(k)[0]
            cols = ["Gene", "Source IDs"] + [v["id"] for v in m["samples"]]
            rows = ([g, probe] + list(map(bulk.tag, v)) for g, probe, v in zip(names, labels, x))
        else:
            _, ids, gs = matrix(k)
            counts = Counter(gs)
            location = {name: i + 1 for i, name in enumerate(names)}
            cols = ["Source row", "Source ID", "Gene", "Gene row", "Features per gene", "Platform"]
            rows = (
                [j, sym, g, location.get(g), counts[g] if g else None, m["platform"]]
                for j, (sym, g) in enumerate(zip(ids, gs), 1)
            )
        return (
            f"HiMOHub-{k}-{view}.tsv",
            "text/tab-separated-values; charset=utf-8",
            bulk.export(cols, rows),
        )

    bulk.download = download
    cached.arrays59 = True
