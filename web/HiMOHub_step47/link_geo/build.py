"""Recover GEO sample groups for five local assay matrices, fail on identity drift."""

import csv, json, re, gzip
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np

HERE = Path(__file__).resolve().parent
MX = HERE.parents[1] / "HiMOHub_step30/multi31"
keys = "1787_scce5faab1 1842_s6876903bc 1940_s1d1044a58 2160_095f8def 2160_d25913d4".split()
F = {
    r["name"]: r["path"]
    for r in csv.DictReader((MX / "src.tsv").open(), delimiter="\t")
    if r["idx"] in {"1787", "1842", "1940", "2160"}
}
records = {}
audit = []


def fields(line):
    return next(csv.reader([line], delimiter="\t"))


for k in keys:
    directory = MX / "mat" / k
    info = json.loads((directory / "info.json").read_text())
    idx, n, labels = info["idx"], info["n"], info["labels"]
    gse = info["project"].split("/")[-1]
    source = gse + "_series_matrix.txt.gz"
    assert len(set(labels)) == n == len(labels)
    metadata = defaultdict(list)
    with gzip.open(F[source], "rt", encoding="utf-8-sig") as fp:
        for line in fp:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith(("!Sample_", "!Series_overall_design")):
                key, *row = fields(line)
                metadata[key].append(row)
        gsm = metadata["!Sample_geo_accession"][0]
        assert fields(next(fp))[1:] == gsm and len(set(gsm)) == len(gsm)
        if idx != 2160:
            assert source == info["origin"] and labels == gsm
    X = np.load(directory / "matrix.npy", mmap_mode="r")
    assert X.shape == (info["m"], n)
    with (
        gzip.open(F[info["origin"]], "rt", encoding="utf-8-sig") as fp,
        (directory / "names.txt").open() as ft,
    ):
        if idx != 2160:
            for line in fp:
                if line.startswith("!series_matrix_table_begin"):
                    break
        assert fields(next(fp))[1:] == labels
        for row in range(16):
            feature, *values = fields(next(fp))
            assert feature == next(ft).strip()
            np.testing.assert_allclose(
                X[row],
                [float(v) if v not in ("", "null", "NA") else np.nan for v in values],
                equal_nan=True,
            )
    names = metadata["!Sample_title"][0]
    design = metadata["!Series_overall_design"][0][0]
    samples = [
        dict(x.split(": ", 1) for x in col if ": " in x)
        for col in zip(*(metadata["!Sample_characteristics_ch1"] + metadata["!Sample_description"]))
    ]
    assert len(samples) == len(gsm)
    rec = records[k] = dict(
        kind="mx",
        idx=idx,
        n=n,
        fields={},
        donors=[],
        context={},
        source=gse + " · GEO sample characteristics",
    )

    def add(c, label, i, context):
        rec["fields"].setdefault(c, {}).setdefault(label, []).append(i)
        rec["context"][c] = context

    if idx == 1787:
        assert len(set(name.split(" ")[0] for name in names)) == 47
        assert Counter(name.split("_")[0] for name in names) == {"non-IBD": 24, "CD": 12, "UC": 11}
        assert "24 non-IBD, 12 CD, 11 UC" in design
        rec["source"] = gse + " · GEO diagnosis codes in sample titles"
        for i, name in enumerate(names, 1):
            dx = {"CD": "Crohn disease", "UC": "Ulcerative colitis", "non-IBD": "Non-IBD"}[
                name.split("_")[0]
            ]
            add("Disease", dx, i, "Serum · normalized SomaScan signal · sample-level comparison")
    elif idx == 1842:
        assert np.nanmin(X[:, :35]) >= 0 and np.nanmax(X[:, :35]) <= 1
        assert np.all(np.nanmin(X[:, 35:], axis=0) < -2) and np.all(
            np.nanmax(X[:, 35:], axis=0) > 2
        )
        codes = {}
        donor_sex = {}
        state = defaultdict(dict)
        for i, (name, s, prep) in enumerate(
            zip(names, samples, metadata["!Sample_data_processing"][0]), 1
        ):
            subject = re.search(r"s(?:CD|HT)\d+", name).group()
            if i <= 35:
                assert "GenomeStudio" in prep and s["subject id"].split(" ")[1] == subject[3:]
                diagnosis = s["subject status"]
                lesion = s["tissue subtype"].lower().split()[1]
                scale = "GenomeStudio"
            else:
                assert "BMIQ" in prep and s["patient"] == subject
                diagnosis = s["condition"]
                lesion = s["status"].lower()
                scale = "BMIQ"
            assert ("crohn" in diagnosis.lower()) == subject.startswith("sCD")
            assert ("healthy" in diagnosis.lower()) == subject.startswith("sHT")
            sex = s.get("Sex", s.get("gender"))
            assert donor_sex.setdefault(subject, sex) == sex
            rec["donors"].append(codes.setdefault(subject, len(codes) + 1))
            unit = "beta values" if i <= 35 else "deposited transformed values"
            add(
                "Disease (" + scale + ")",
                "Crohn disease" if subject.startswith("sCD") else "Healthy",
                i,
                "Colonic biopsies · " + unit + " · mean per donor",
            )
            if subject.startswith("sCD"):
                assert (
                    lesion in ("inflamed", "non-inflamed")
                    and lesion not in state[subject, scale, unit]
                )
                state[subject, scale, unit][lesion] = (i, name)
        for (subject, scale, unit), b in state.items():
            if len(b) == 2:
                for lesion, (i, name) in b.items():
                    assert subject + ("a" if lesion == "inflamed" else "i") in name
                    add(
                        "Inflammation (" + scale + ")",
                        lesion.capitalize(),
                        i,
                        "Paired Crohn biopsies · " + unit,
                    )
    elif idx == 1940:
        assert "97 atopic asthmatic and 97 nonatopic nonasthmatic" in design
        assert len(set(t.split("_")[0] for t in names)) == 194
        rec["donors"] = list(range(1, 195))
        for i, (name, s) in enumerate(zip(names, samples), 1):
            case = s["asthma"] == "TRUE"
            assert case == name.endswith("_Asthmatic") == (s["subtype"] != "non")
            add(
                "Disease",
                "Atopic asthma" if case else "Nonatopic nonasthmatic",
                i,
                "PBMCs · SWAN M-values · asthma and atopy differ together",
            )
            if case:
                add(
                    "Asthma subtype",
                    s["subtype"].replace("_", " "),
                    i,
                    "PBMCs · SWAN M-values · asthma cases",
                )
    else:
        assert (
            len(gsm) == 75 and "15 healthy controls and 10 rheumatoid arthritis patients" in design
        )
        lib = {r["Library name"]: i for i, r in enumerate(samples)}
        assert len(lib) == len(samples)
        rec["source"] = gse + " · GEO library names and subject status"
        for i, label in enumerate(labels, 1):
            if label not in lib:
                rec["donors"].append(0)
                continue
            j = lib[label]
            dx = samples[j]["subject status"]
            assert (dx == "Healthy Control") == ("_HC_" in label)
            assert (dx == "Rheumatoid Arthritis") == ("_RA_" in label)
            assert info["title"].split()[0] in names[j] and dx in names[j]
            # Rep numbers identify healthy and RA participants independently.
            rep = int(re.search(r"Rep(\d+) -", names[j])[1])
            donor = rep if dx == "Healthy Control" else 15 + rep
            assert 1 <= donor <= 25 and j // 3 + 1 == donor
            assert all(
                names[t].split(" - ")[0].strip() == names[j].split(" - ")[0].strip()
                for t in range((donor - 1) * 3, donor * 3)
            )
            rec["donors"].append(donor)
            add("Disease", dx, i, "CD14+ monocytes · " + info["title"] + " · GEO-matched libraries")
        assert len(set(rec["donors"]) - {0}) == sum(map(len, rec["fields"]["Disease"].values()))
        assert len(set(rec["donors"]) - {0}) == {40: 24, 25: 25}[n]
    print(k, {f: {a: len(v) for a, v in groups.items()} for f, groups in rec["fields"].items()})
    for i, l in enumerate(labels, 1):
        j = lib.get(l) if idx == 2160 else i - 1
        audit.append(
            [
                k,
                i,
                l,
                gsm[j] if j != None else "",
                names[j] if j != None else "",
                rec["donors"][i - 1] if rec["donors"] else "",
                " | ".join(
                    f + "=" + label
                    for f, groups in rec["fields"].items()
                    for label, ids in groups.items()
                    if i in ids
                ),
            ]
        )
with (HERE / "linkage.tsv").open("w") as fp:
    out = csv.writer(fp, delimiter="\t")
    out.writerow(["key", "column", "column_label", "gsm", "title", "local_donor", "groups"])
    out.writerows(audit)
(HERE / "overlay.json").write_text(json.dumps(records, ensure_ascii=False, indent=2))
