from inventory import *
from collections import defaultdict

out = {}
ban = {
    1855: "Diagnosis conflicts with the sample source.",
    1960: "Diagnosis is confounded with assay chip.",
    1961: "Diagnosis is confounded with assay chip.",
    1951: "Incompatible cell lines and reference DNA.",
}
select = {
    1844,
    1845,
    1849,
    1850,
    1862,
    1865,
    1875,
    1877,
    1882,
    1883,
    1888,
    1889,
    1890,
    1891,
    1900,
    1913,
    1933,
    1934,
    1942,
    1947,
    1952,
    1955,
    1958,
    1962,
    1963,
    1964,
    1966,
    1967,
    1971,
    1973,
    1978,
    1979,
    1984,
}
other = {1861, 1910, 1920, 1927, 1944, 1949, 1950, 1965, 1968, 1970, 1975, 1985}
labels = {
    1844: "Length of stay",
    1865: "Visit",
    1875: "Response",
    1883: "Response",
    1889: "Severity",
    1947: "Lesion",
    1955: "Asthma",
    1966: "Treatment",
    1973: "Fatigue",
}
terms = {
    1844: ("Long", "Short"),
    1849: ("SLE", "Co-twin"),
    1862: ("Early RA", "Healthy control"),
    1865: ("Follow-up", "Baseline"),
    1875: ("Good response", "No response"),
    1882: ("MS", "Healthy"),
    1890: ("RA", "OA"),
    1955: ("Asthma", "No asthma"),
    1958: ("SLE", "Control"),
    1962: ("NASH", "Healthy obese"),
    1964: ("NASH", "Healthy obese"),
    1979: ("Celiac disease", "Non-celiac control"),
}
for t in mtx.itertuples():
    i = int(t.idx)
    if i not in select | other | set(ban):
        continue
    ids = json.load(open(MX / t.key / "info.json"))["labels"]
    assert len(ids) == len(set(ids)) == int(t.n)
    q = meta[meta.project == t.project].set_index("sample_id").loc[ids]
    q["colnum"] = np.arange(len(ids)) + 1
    f = {}
    context = {}
    pair = {}
    source = f"{t.project} · GEO sample annotations"

    def add(label, a, b, sel1, sel0, comment):
        l1 = list(map(int, sel1))
        l0 = list(map(int, sel0))
        assert set(l1).isdisjoint(l0)
        if min(len(l1), len(l0)) >= 3:
            assert label not in f
            f[label] = {a: l1, b: l0}
            context[label] = comment

    def group(label, a, b, sel1, sel0, comment):
        add(label, a, b, q.colnum[sel1], q.colnum[sel0], comment)

    def extract(k):
        return q.characteristics_json.str.extract('"' + re.escape(k) + ': ([^"]+)"')[0]

    if i in select:
        source += " · curated analysis subsets"
        for g in s[s.project == t.project].itertuples():
            if matfor(g).iloc[0].key != t.key:
                continue
            sub = d[d.contrast == g.contrast]
            if i in [1933, 1942]:
                sub = sub[~sub["sample"].isin(["GSM1291186", "GSM1291195"])]
            if i == 1849:
                sub = sub[sub.pair.ne("14")]
            lab = labels.get(i, "Disease")
            ct = g.tissue
            if i in {1845, 1849, 1850, 1862, 1875, 1882, 1888, 1890, 1958, 1979}:
                lab += " · " + {"Nasal": "Nasal epithelium", "bronch": "Bronchial epithelium"}.get(
                    ct, ct
                )
            if i in {1865, 1933, 1934, 1942, 1966, 1978}:
                lab += " · " + g.contrast.split("_", 2)[-1].replace("_", " ")
            a, b = terms.get(i, (g.case_label, g.ref_label))
            if i == 1865:
                a = g.case_label
            if g.adjust == "pair":
                for r in sub.itertuples():
                    assert r.pair
                    assert pair.setdefault(r.sample, r.pair) == r.pair
                ct += " · matched co-twins" if i == 1849 else " · paired samples"
            if i == 1958:
                ct += " · one assay per donor on mixed chips"
            if i == 1844:
                ct += " · admission"
            if i == 1955:
                ct += " · baseline"
            if i == 1913:
                ct += " · healthy mesenteric fat"
            if i == 1971:
                ct = "Lesional and normal skin"
            if i == 1934:
                ct += " · non-twins"
            if i == 1890:
                ct += " · ambiguous replicate excluded" if "synovium" in ct else ""
            group(
                lab,
                a,
                b,
                q.index.isin(sub.loc[sub.arm == "1", "sample"]),
                q.index.isin(sub.loc[sub.arm == "0", "sample"]),
                ct,
            )
        if i in (1845, 1882, 1890, 1913, 1958, 1962, 1963, 1964, 1966, 1979):
            token = q.donor_id
            if i == 1845:
                token = extract("sample id")
            if i == 1890:
                token = q.title.str.split("_").str[:2].str.join("_")
            if i == 1958:
                token = q.title.str.split(".").str[0]
            if i == 1966:
                token = q.title.str.split("_").str[1] + "_" + q.title.str.split("_").str[-1]
            if i == 1979:
                token = extract("individual identifier")
            used = {j for groups in f.values() for columns in groups.values() for j in columns}
            pair = {ids[j - 1]: token.iloc[j - 1] for j in sorted(used)}
            assert all(v and isinstance(v, str) and "NA" not in v for v in pair.values())
            source += " · within-study participant codes"
            if i == 1845:
                assert len(set(pair.values())) == 24
                context = {l: t + " · one specimen per participant" for l, t in context.items()}

    if i == 1861:
        for treatment in ["BS", "oxBS"]:
            z = extract("treatment of genomic dna") == treatment
            group(
                "Disease · " + treatment,
                "MS",
                "Non-neurological control",
                z & (q.disease_raw == "MS"),
                z & (q.disease_raw == "Non-neurological control"),
                "Sorted neurons · " + treatment,
            )
    if i in [1910, 1968]:
        a, b = ("Asthma", "Control") if i == 1910 else ("TRUE", "FALSE")
        group(
            "Disease",
            "Asthma",
            "Control" if i == 1910 else "No asthma",
            extract("asthma") == a,
            extract("asthma") == b,
            q.source_name.iloc[0],
        )
    if i == 1920:
        for nm in ("GBM", "IDHmut Astro"):
            group(
                "MS status · " + nm,
                "MS",
                "Control",
                q.source_name.eq(nm + "_MS"),
                q.source_name.eq(nm + "_ctl"),
                "FFPE · " + nm,
            )
    if i == 1927:
        pair = q.title.str.extract(r" (\d+)[ab] ")[0].to_dict()
        group(
            "Disease",
            "Ulcerative colitis",
            "Healthy",
            q.source_name.str.startswith("ulcerative"),
            q.source_name.str.startswith("healthy"),
            "Mucosa · discordant twins",
        )
    if i == 1944:
        for tissue in q.source_name.unique():
            z = q.source_name.eq(tissue)
            group(
                "Sex · " + tissue,
                "Female",
                "Male",
                z & q.sex.str.lower().isin(["female", "f"]),
                z & q.sex.str.lower().isin(["male", "m"]),
                tissue,
            )
    if i == 1949:
        group(
            "Disease",
            "Endometriosis",
            "Non-endometriosis",
            q.title.str.startswith("euESCb"),
            q.title.str.startswith("euESCa"),
            "Eutopic stromal cells",
        )
    if i == 1950:
        status = extract("bariatric surgery (1 - before surgery, 2 - after)")
        assert set(status) == {"1", "2", "NA"}
        keep = status.ne("2")
        f["Disease"] = {
            group: q.loc[keep & q.disease_raw.eq(group), "colnum"].tolist()
            for group in ["NASH", "NORMAL", "Healthy Obese", "NAFLD"]
        }
        assert list(map(len, f["Disease"].values())) == [15, 17, 17, 10]
        context["Disease"] = "Liver · post-surgery specimens excluded"
    if i == 1965:
        pair = extract("parient id").to_dict()
        f["Tissue"] = {k: v.colnum.tolist() for k, v in q.groupby(extract("sample type"))}
        context["Tissue"] = "Four matched tissues per participant"
    if i == 1970:
        match = q.title.str.extract(r"^(.*PAIR[0-9]+)_")[0]
        pair = match.to_dict()
        for nm, z in [
            ("RA", q.title.str.startswith("RAstudy")),
            ("Healthy", q.title.str.startswith("PAIR")),
        ]:
            group(
                "ACPA · " + nm,
                "ACPA+ RA" if nm == "RA" else "ACPA+ healthy",
                "ACPA− healthy",
                z & q.title.str.contains("ACPA+", regex=False),
                z & q.title.str.contains("ACPA-", regex=False),
                "Matched PBMC samples · "
                + ("ACPA and diagnosis vary together" if nm == "RA" else "healthy participants"),
            )
    if i == 1975:
        z = extract("tissue").eq("hip")
        group(
            "Disease · hip",
            "RA",
            "OA",
            z & q.title.str.startswith("RA_"),
            z & q.title.str.startswith("OA_"),
            "Hip synoviocytes",
        )
    if i == 1985:
        pair = q.source_name.to_dict()
        group(
            "Disease",
            "Non-inflamed Crohn disease",
            "Non-Crohn control",
            q.title.str.contains("NINF"),
            q.title.str.contains("Non_CD"),
            "Ileal fibroblasts · replicate means per donor",
        )
    tr = {}
    donors = [tr.setdefault(pair[k], len(tr) + 1) if k in pair else 0 for k in ids] if pair else []
    assert not pair or all(isinstance(v, str) and v for v in pair.values())
    if i not in ban:
        assert f, t.key
    out[t.key] = dict(
        kind="mx",
        idx=i,
        n=len(ids),
        fields=f,
        donors=donors,
        context=context,
        source=source,
        reason=ban.get(i, ""),
        manual=False,
    )
    if i in [1849, 1927, 1970]:
        out[t.key]["unit"] = "matched pairs"
    print(t.key, [(name, len(items)) for name, items in f.items()], len(tr))
Path("overlay.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
