"""Restricted, study-specific joins. No free text or original donor names exported."""

import sys, json, csv, re, collections
from pathlib import Path
import numpy as np

D = Path(__file__).resolve().parent
H = D.parents[1]
A = H / "reference_atlas"
P = H / "cellular_landscape"
B = H / "clinical_groups"
sys.path[:0] = [
    str(B / "recovery"),
    str(B / "clinical"),
    str(P / "differential"),
    str(H / "program_discovery/discovery"),
]
from audit import allunits, get_geo, link, meta, info, table
from groups42 import counts, levels

index = D / "index"
reg = json.loads((B / "clinical/index/registry.json").read_text())
cat = json.loads((H / "backend/index/catalog.json").read_text())
desc = json.loads((H / "matrix_catalog/meta/metadata44.json").read_text())
named = np.load(A / "release/analysis_rows.npy", mmap_mode="r")
assert len(named) == 23031807


def verify(i):
    rows = np.load(P / f"perstudy/data/{i}/cell.npz")["row"]
    assert len(rows) == info(i)["n"]
    used = 0
    for u in allunits[i]:
        j = int(u["local"])
        n = int(u["keep"])
        assert j == used
        assert np.array_equal(named[int(u["a"]) : int(u["b"])], rows[j : j + n])
        used += n
    assert used == len(rows)


def save(name, rows):
    with (D / name).open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def chars(r):
    a = {}
    for s in json.loads(r["characteristics_json"]):
        k, sep, v = s.partition(":")
        if sep:
            assert a.setdefault(k.lower(), v.strip()) == v.strip()
    return a


def gsm(i, u, g):
    if i not in (109, 129, 166):
        return link(u, g)
    stem = meta(u)["name"].split("_", 1)[1].split("_filtered")[0].split("_raw")[0]
    opts = [
        r
        for (p, _), r in g.items()
        if p == u["project"]
        and (
            r["title"] == stem + "_CD14+_blood_monocytes_rna"
            if i == 109
            else r["title"] == stem + "_GEX"
            if i == 129
            else r["title"].startswith(stem + ", ") and r["title"].endswith("(scRNA-seq)")
        )
    ]
    assert len(opts) == 1, (i, stem)
    return opts[0]


# Pattern, expected distinct donor labels, expected number of units per person, supporting design fragment.
donor_rules = {
    62: (r"((?:Control|Patient) \d+), Kidney", 15, 1, "ANCA-associated"),
    77: (r"", 7, None, "sepsis patients"),
    80: (r"((?:COPD|Donor) \d+) (?:Peripheral|Proximal) LungRep \d+", 9, None, "human adult lung"),
    99: (
        r"((?:Healthy|Atherosclerosis)[1-4])",
        8,
        1,
        "4 healthy and 4 atherosclerosis individuals",
    ),
    118: (
        r".*blood of ((?:psoriasis patient|healthy control) [1-3])",
        6,
        1,
        "psoriasis patients (n=3)",
    ),
    125: (r"Peripheral_Monocytes_((?:HC|UC|CD)\d\d)", 20, 1, "8 healthy controls"),
    129: (r"((?:Healthy|MS)_\d+)_GEX", 16, 1, "each of 16 donors"),
    145: (
        r"PBMC, ([a-zA-Z]+)-(?:sepsis|HC)",
        6,
        1,
        "3 patients with sepsis and 3 healthy control volunteers",
    ),
    173: (
        r"((?:Atopic dermatitis|Prurigo nodularis|Heathy control), patient \d+)",
        16,
        1,
        "6 from PN and 5 from AD",
    ),
    179: (r"((?:HS|NST)\w*?\d)B?_CD3Neg", 10, 2, "matched patient blood"),
    186: (r"Patient (\d) (?:AC|PA) scRNA-seq", 3, 2, "patient-matched"),
    228: (r"PBMC from ((?:PV patient|healthy control) \d)", 8, 1, "five patients"),
    232: (r"((?:MS|HC)\d)", 7, 1, "(MS) (n=4)"),
    233: (r"((?:COPD|CTL)\d+),scRNAseq", 18, 1, "11 patients"),
    234: (r".*, ([AB]\d)", 6, 1, "three patients with acute cholangitis"),
    236: (r"#(\d) .*", 6, None, "6 pediatric IBD patients"),
}
new_ids = [46, 109, 112, 129, 130, 133, 143, 145, 166, 179, 185, 197, 232, 233]


def recover():
    index.mkdir(exist_ok=True)
    source = []
    g = get_geo()
    for i in sorted(set(new_ids) | set(donor_rules)):
        verify(i)
        us = allunits[i]
        rs = [
            gsm(i, u, g)
            or (dict(title="", sample_id="", characteristics_json="[]") if i == 130 else None)
            for u in us
        ]
        r = reg[i]
        N = info(i)["n"]
        assert all(rs) and len(set(t["sample_id"] for t in rs)) == len(us)
        with np.load(B / f"clinical/index/{i}.npz") as f:
            data = {k: f[k] for k in f}
        title = [t["title"] for t in rs]
        ch = [chars(t) for t in rs]
        desc0 = desc[str(cat["studies"][i]["idx"])]
        design = desc0["design"] + " " + desc0["summary"]
        sizes = [int(u["keep"]) for u in us]
        with np.load(P / f"perstudy/data/{i}/layout.npz") as f:
            layout = {k: f[k] for k in levels}
        fields = r["fields"]

        def add(k, name, labels, attr, role="clinical"):
            unique = list(dict.fromkeys(q for q in labels if q))
            assert len(unique) > 1
            v = np.repeat([unique.index(q) + 1 if q else 0 for q in labels], sizes).astype("i4")
            data[k] = v
            totals = np.bincount(v, minlength=len(unique) + 1)[1:].tolist()
            fields[k] = dict(
                title=name,
                labels=unique,
                totals=totals,
                omitted=N - sum(totals),
                role=role,
                source="GEO · " + attr,
            )
            for lev in levels:
                z = counts(v, layout[lev], len(unique), len(info(i)["fields"][lev]))
                assert np.array_equal(z.sum(1), totals)
                data[k + "__" + lev] = z.astype("i4")
            if role == "clinical" and not r["clinical"]:
                r.update(default=k, clinical=True, multiple=True)
                tmp = {k: fields[k], **fields}
                fields.clear()
                fields.update(tmp)
                if any(q.lower() in ("healthy control", "healthy donor") for q in unique):
                    r["healthy"] = k

        if i == 46:
            tags = [set(re.findall(r"(Lean|Ob|DM)_\d+", t)) for t in title]
            assert all(len(x) == 1 for x in tags) and "three metabolic groups" in design
            add(
                "dx46",
                "Metabolic group",
                [
                    {"Lean": "Lean", "Ob": "Obesity", "DM": "Obesity with type 2 diabetes"}[
                        next(iter(t))
                    ]
                    for t in tags
                ],
                "same-group pools and individual donors, metabolic groups in design",
            )
        if i in (109, 129, 166):
            if i == 129:
                assert all(q["tissue"] == "peripheral blood mononuclear cells" for q in ch)
            lab = [a["diagnosis" if i == 109 else "disease"] for a in ch]
            add(
                "dx46",
                "Diagnosis",
                ["No disease reported" if q == "None" else q for q in lab],
                "matrix code matched to RNA sample title and diagnosis",
            )
        if i == 112:
            assert (
                "LC and YQ are healthy controls" in design
                and "WY, WXJ, LZG, MY, HYX and QQS" in design
            )
            assert set(title) == set("LC YQ WY WXJ LZG MY HYX QQS".split())
            add(
                "dx46",
                "Diagnosis",
                ["Healthy control" if t in ("LC", "YQ") else "Periodontitis" for t in title],
                "named sample groups in design",
            )
            r["note"] = (
                "The design names eight samples but reports six patients. Donor assignments are unresolved."
            )
        if i == 130:
            add(
                "dx46",
                "Lung status",
                [
                    "Fibrotic recipient"
                    if ", fibrotic, recipient" in t
                    else "Control donor"
                    if ", control, donor" in t
                    else ""
                    for t in title
                ],
                "lung sample titles only",
            )
            add(
                "ileum46",
                "Ileal status",
                [
                    "Crohn’s disease"
                    if "Crohn's disease" in t
                    else "Control ileum"
                    if "control ileum" in t
                    else ""
                    for t in title
                ],
                "ileal sample titles only",
            )
            r["fields"]["ileum46"] = fields["ileum46"]
        if i == 133:
            add(
                "dx46",
                "Subject status",
                [
                    "Atopic dermatitis"
                    if "atopic dermatitis" in a["subject status"]
                    else "Asymptomatic COVID-19 convalescent"
                    if "asymptomatic COVID-19" in a["subject status"]
                    else ""
                    for a in ch
                ],
                "subject status",
            )
        if i in [143, 145, 232, 233]:
            decode = {
                143: {"ASTHMA": "Asthma", "COPD": "COPD"},
                145: {"sepsis": "Sepsis", "HC": "Healthy control"},
                232: {"MS": "Multiple sclerosis", "HC": "Healthy control"},
                233: {"COPD": "COPD", "CTL": "Study control"},
            }[i]
            assert set(fields["r_source"]["labels"]) == set(decode), (i, fields["r_source"])
            add(
                "dx46",
                "Diagnosis",
                [
                    decode[fields["r_source"]["labels"][v - 1]]
                    for v in data["r_source"][np.cumsum(sizes) - 1]
                ],
                "sample title codes and study design" + (" · pooled samples" if i == 143 else ""),
            )
        if i == 179:
            add(
                "dx46",
                "Diagnosis",
                [
                    "Hidradenitis suppurativa"
                    if "HS" in a["tissue"]
                    else "Healthy donor"
                    if "healthy donor" in a["tissue"]
                    else ""
                    for a in ch
                ],
                "clinical status in tissue field",
            )
        if i in (185, 197):
            add(
                "symptom46",
                "Chief complaint",
                [" ".join(a["chief complaint"].split()) for a in ch],
                "chief complaint",
            )
        if i == 77:
            add(
                "visit46",
                "Sepsis time point",
                [m[0] if (m := re.search(r"T[06]$", t)) else "" for t in title],
                "sample name",
            )
        if i in donor_rules:
            pat, n, rep, check = donor_rules[i]
            assert check in design, (i, design)
            codes = (
                [re.fullmatch(pat, t)[1] for t in title]
                if i != 77
                else [
                    re.fullmatch(r"(?:Tissue )?donor (\d+)", a.get("donor", a.get("donor id", "")))[
                        1
                    ]
                    for a in ch
                ]
            )
            seen = collections.Counter(codes)
            assert len(seen) == n and (rep is None or set(seen.values()) == {rep}), (
                i,
                n,
                len(seen),
            )
            if i == 77:
                assert sorted(seen.values()) == [1, 1, 2, 2, 2, 2, 2]
            if i == 236:
                assert sorted(seen.values()) == [1, 2, 2, 2, 2, 2]
                for code in codes:
                    matching = [a for a, e in zip(ch, codes) if e == code]
                    assert len({a["diagnosis"] for a in matching}) == 1
                    assert len({a["endoscopic inflammation status"] for a in matching}) == len(
                        matching
                    )
                r["note"] = (
                    "Paired colon biopsies can come from different segments. The contrast includes sampling location as well as inflammation."
                )
            if i == 80:
                assert len(set(zip(codes, title))) == len(title)
            old = data.get("donor")
            aliases = {}
            if old is not None:
                for t, j in zip(codes, np.cumsum(sizes) - 1):
                    if old[j]:
                        assert aliases.setdefault(t, int(old[j])) == old[j]
                assert len(aliases) == len(set(aliases.values())) == int(old.max())
            for t in codes:
                aliases.setdefault(t, len(aliases) + 1)
            labs = [f"HIM{i:03d}-D{aliases[t]:05d}" for t in codes]
            # Preserve existing donor numbers when extending a partial assignment.
            add(
                "donor",
                "Donor code",
                labs,
                "donor field or study-specific subject codes checked against design",
                "donor",
            )
            if old is not None:
                a = np.array(r["fields"]["donor"]["labels"])[data["donor"] - 1]
                assert all(
                    (a[old == j] == f"HIM{i:03d}-D{j:05d}").all() for j in np.unique(old) if j
                )
            if i not in [186, 236]:
                for d in np.unique(data["donor"]):
                    k = r["default"]
                    if i == 77:
                        k = "r_diagnosis"
                    assert len(np.unique(data[k][data["donor"] == d])) == 1, (i, k, d)
            if i == 179:
                assert all(
                    {a["tissue"].split()[0] for a, e in zip(ch, codes) if e == code}
                    == {"skin", "blood"}
                    for code in codes
                )
        for j, (u, x) in enumerate(zip(us, rs)):
            source.append(
                dict(
                    id=i,
                    project=u["project"],
                    unit=u["unit"],
                    gsm=x["sample_id"],
                    profiles=u["keep"],
                    clinical=fields[r["default"]]["labels"][data[r["default"]][int(u["local"])] - 1]
                    if data[r["default"]][int(u["local"])]
                    else "",
                    alias=fields["donor"]["labels"][data["donor"][int(u["local"])] - 1]
                    if i in donor_rules
                    else "",
                )
            )
        print(
            i,
            N,
            r["default"],
            fields[r["default"]]["totals"],
            len(fields.get("donor", {}).get("labels", [])),
        )
        np.savez_compressed(index / f"{i}.npz", **data)
    save("sources.tsv", source)
    (index / "labels.json").write_text(json.dumps(reg, ensure_ascii=False))


if __name__ == "__main__":
    recover()
