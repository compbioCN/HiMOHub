"""Study-local membership and group denominators for the reference atlas named population.
Build offline. Only aggregated measurements and anonymized labels reach the portal."""

from pathlib import Path
import csv, json, re, collections
import numpy as np
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "cellular_landscape"))
from perstudy import service as sc

D = Path(__file__).resolve().parents[1]
S = D.parent / "backend/sc30"
R = D / "recovery"
OUT = D / "clinical/index"
levels = ("lineage", "subtype", "local")


def counts(group, cell, n, k):
    return np.bincount(
        group.astype("i8") * (k + 1) + cell.astype("i8") + 1, minlength=(n + 1) * (k + 1)
    ).reshape(n + 1, k + 1)[1:, 1:]


def build():
    OUT.mkdir(parents=True, exist_ok=True)
    models = json.loads((D.parent / "cellular_landscape/differential/catalog.json").read_text())[
        "projects"
    ]
    addition = D / "clinical/additional.json"
    if addition.exists():
        models.update(
            {
                str(p["id"]): models[str(p["id"])] | p
                for p in json.loads(addition.read_text())["projects"]
            }
        )
    rec = json.loads((R / "groups.json").read_text()) if (R / "groups.json").exists() else {}
    refs = json.loads((S / "qc/labels.json").read_text())
    decoded = {
        "case": "Case",
        "control": "Study control",
        "disease_reference": "Disease reference",
        "same_donor_reference": "Within-donor reference",
        "at_risk": "At risk",
        "adjacent_cancer_reference": "Cancer-adjacent reference",
    }
    names = {
        "arm": "Study arm",
        "reference": "Reference class",
        "disease": "Diagnosis",
        "inflammation": "Inflammation",
        "treatment": "Treatment",
        "tissue": "Tissue",
        "modality": "Assay",
        "donor": "Donor code",
        "sex": "Sex",
        "sample": "Sample",
        "unit": "Matrix unit",
        "all": "All profiles",
    }
    bad = {
        "",
        "unassigned",
        "not reported",
        "none",
        "nan",
        "na",
        "n/a",
        "missing",
        "unspecified",
        "unknown",
        "context_only",
        "reference_uncertain",
        "not linked",
        "other / unknown",
        "not classified",
    }
    stats = []
    reg = []
    for i, study in enumerate(sc._STUDIES):
        N = study["n"]
        assert N == models[str(i)]["profiles"]
        layouts = sc.info(i)["fields"]
        fields = {}
        vectors = {}
        values = {}
        with np.load(sc.path(i) / "layout.npz") as f:
            old = {k: f[k] for k in layouts}
        with np.load(S / "qc" / f"{i}.npz") as f:
            donor = f["donor"]
            ref = f["reference"]
        with np.load(S / "clinical_final" / f"{i}.npz") as f:
            sample = f["sample"]
            sex = f["sex"]

        def add(k, y, lab, title=None, source="Study metadata", role="clinical", allow=False):
            if k == "r_diagnosis" and i == 250:
                return
            if k == "r_diagnosis" and i == 253:
                title = "Infection category"
            if i == 204 and k in ["reference", "arm", "disease"]:
                return
            excluded = bad - {"none"} if k in ["r_stimulation", "r_therapy"] else bad
            assert len(y) == N and y.dtype.kind in "iu" and y.min() >= 0 and y.max() < len(lab), (
                i,
                k,
            )
            ct = np.bincount(y, minlength=len(lab))
            keep = [
                j
                for j, l in enumerate(lab)
                if ct[j]
                and str(l).strip().lower() not in excluded
                and (not k.startswith("r_") or j)
            ]
            if len(keep) < 2 and not allow:
                return
            if not keep:
                return
            if k in ["arm", "reference"]:
                keep.sort(key=lambda j: lab[j] != "case")
            labels = [
                decoded.get(lab[j], lab[j]) if k in ["arm", "reference"] else lab[j] for j in keep
            ]
            assert len(set(labels)) == len(labels), (i, k)
            code = np.zeros(len(lab), "i4")
            code[keep] = np.arange(1, len(keep) + 1)
            v = code[y]
            m = len(keep)
            if not allow and any(
                fields[x]["labels"] == labels and np.array_equal(vectors[x], v) for x in fields
            ):
                return
            fields[k] = dict(
                title=title or names[k],
                source=source,
                role=role,
                labels=labels,
                totals=ct[keep].tolist(),
                omitted=N - int(ct[keep].sum()),
            )
            vectors[k] = v
            for level in levels:
                mat = counts(v, old[level], m, len(layouts[level]))
                assert np.array_equal(mat.sum(1), ct[keep]), (i, k, level)
                values[k + "__" + level] = mat.astype("i4")

        add("reference", ref, refs, source="Study-defined reference class")
        for k in ["arm", "disease", "inflammation", "treatment", "tissue", "modality"]:
            lab = [t["label"] for t in layouts[k]]
            # The broad study arm may pool distinct comparators. Keep the more specific reference in that case.
            if k == "arm" and "reference" in fields:
                continue
            add(k, old[k], lab, role={"tissue": "site", "modality": "technical"}.get(k, "clinical"))
        if str(i) in rec and rec[str(i)]:
            with np.load(R / f"{i}.npz", allow_pickle=False) as f:
                for k, meta in rec[str(i)].items():
                    assert re.fullmatch("[a-z0-9_]+", k)
                    role = (
                        "technical"
                        if k == "source"
                        else "site"
                        if k in ("site", "tissue", "location", "region", "anatomy", "layer")
                        else "clinical"
                    )
                    add("r_" + k, f[k], meta["labels"], meta["title"], meta["source"], role)
        add(
            "sample",
            sample,
            [""] + [f"HIM{i:03d}-S{j + 1:05d}" for j in range(int(sample.max()))],
            role="sample",
            source="Study-specific sample codes",
        )
        add("sex", sex, ["", "Female", "Male"], role="demographic")
        add(
            "donor",
            donor,
            [""] + [f"HIM{i:03d}-D{j + 1:05d}" for j in range(int(donor.max()))],
            role="donor",
            source="Study-specific donor codes",
        )
        units = sc._UNITS[i]
        if len(units) > 1:
            add(
                "unit",
                np.repeat(np.arange(len(units)), [n for _, _, n in units]),
                [f"U{j + 1:04d}" for j in range(len(units))],
                role="technical",
                source="Input matrix identifiers",
            )
        add(
            "all",
            np.zeros(N, "i1"),
            ["All profiles"],
            role="single",
            source="Named profiles",
            allow=True,
        )
        assert np.array_equal(values["all__lineage"][0], [t["n"] for t in layouts["lineage"]])

        def order(k):
            d = fields[k]
            pref = {"disease": 0, "r_diagnosis": 1, "reference": 2, "arm": 3}.get(k, 4)
            if k == "reference" and len(d["labels"]) >= 3:
                pref = -1
            if k == "r_subgroup" and i in (11, 30, 31, 32, 41, 249):
                pref = -2
            if k == "r_diagnosis" and i == 253:
                pref = -2
            return (
                {
                    "clinical": 0,
                    "site": 1,
                    "sample": 2,
                    "demographic": 3,
                    "donor": 4,
                    "technical": 5,
                    "single": 6,
                }[d["role"]],
                int(sum(d["totals"]) < N * 0.5),
                pref,
                -sum(d["totals"]),
            )

        fields = {k: fields[k] for k in sorted(fields, key=order)}
        for k in fields:
            if k.startswith("r_") and any(
                t != k and fields[t]["title"] == fields[k]["title"] for t in fields
            ):
                fields[k]["title"] += " (source)"
        keys = list(fields)
        formal = models[str(i)]
        clinical = any(t["role"] == "clinical" for t in fields.values())
        hasprop = any(t["prop_n"] for t in formal["contrasts"])
        official = bool(formal["contrasts"])
        top = keys[0]
        info = fields[top]
        healthy = None
        verified = None
        if "reference" in fields and "Study control" in fields["reference"]["labels"]:
            refcode = fields["reference"]["labels"].index("Study control") + 1
            refmask = vectors["reference"] == refcode
        else:
            refmask = None
        for group, t in fields.items():
            standard = {
                "healthy",
                "healthy donor",
                "healthy control",
                "healthy control subject",
                "healthy controls",
                "skin from healthy donor",
                "blood from healthy donor",
                "none (healthy control)",
                "healthy skin",
            }
            classes = [j + 1 for j, x in enumerate(t["labels"]) if x.strip().lower() in standard]
            if t["role"] != "clinical" or not classes:
                continue
            if not healthy:
                healthy = group
            if (
                refmask is not None
                and np.array_equal(refmask, np.isin(vectors[group], classes))
                and any(c["ref"] == "Study controls" for c in formal["contrasts"])
            ):
                verified = group
                break
        row = dict(
            id=i,
            project=study["project"],
            profiles=N,
            donor_codes=study["donors"],
            donor_contrasts=len(formal["contrasts"]),
            abundance_tests=formal["proportions"],
            gene_models=formal["models"],
            clinical=clinical,
            multiple=len(keys) > 1,
            default_split=top,
            default_groups=len(info["labels"]),
            default_profiles=sum(info["totals"]),
            omitted=info["omitted"],
            healthy_field=healthy,
            matched_healthy_control=verified,
            available=" | ".join(
                k + ": " + str(len(fields[k]["labels"])) for k in keys if k != "all"
            ),
            reason=formal["reason"],
        )
        stats.append(row)
        note = (
            "The four samples in this GEO series are from gingiva with induced gingivitis. No healthy comparator is present."
            if study["project"] == "GEO/GSE266897"
            else ""
        )
        reg.append(
            dict(
                fields=fields,
                default=top,
                clinical=clinical,
                multiple=len(keys) > 1,
                abundance=hasprop,
                healthy=healthy,
                verified=verified,
                note=note,
                reason=formal["reason"],
            )
        )
        np.savez_compressed(OUT / f"{i}.npz", **values, **vectors)
    assert sum(r["profiles"] for r in stats) == 23031807 and len(stats) == 260
    (OUT / "registry.json").write_text(json.dumps(reg, ensure_ascii=False))
    with (D / "audit/coverage.tsv").open("w") as f:
        w = csv.DictWriter(f, list(stats[0]), delimiter="\t")
        w.writeheader()
        w.writerows(stats)
    totals = {
        k: sum(bool(r[k]) for r in stats)
        for k in ["multiple", "clinical", "donor_contrasts", "abundance_tests"]
    }
    print(totals, collections.Counter(x["default_split"] for x in stats))
    print(
        "Tests",
        sum(r["abundance_tests"] for r in stats),
        "donor contrasts",
        sum(r["donor_contrasts"] for r in stats),
    )
    print("153", stats[153])


if __name__ == "__main__":
    build()
