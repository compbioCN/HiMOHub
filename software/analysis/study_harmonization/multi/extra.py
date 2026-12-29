from fit import *
import openpyxl, io, tarfile

symbols = {r["Symbol"] for r in read(p2 / "design/gene_reference.tsv")}


def sheet(x):
    w = openpyxl.load_workbook(x, read_only=True, data_only=True).worksheets[0]
    return list(w.values)


def ra():
    n = "OLINKdata.tar"
    with tarfile.open(local(n)) as z:
        q, d = [
            sheet(io.BytesIO(z.extractfile("Olink_396.10_" + s + ".xlsx").read()))
            for s in ("data", "originalsamplekey")
        ]
    assert len(set(q[0])) == len(q[0]) and len(set(r[1] for r in d[1:])) == 34
    sample = {(r[2], r[5]): q[0].index(r[1]) for r in d[1:]}
    keys = {r[2]: r[6:] for r in d[1:]}
    assert len(keys) == 17 and len(sample) == 34 and all(keys[r[2]] == r[6:] for r in d[1:])
    subj = sorted(k for k in keys if keys[k][0] in ("remission", "non-remission"))
    assert len(subj) == 16
    arm = [keys[k][0] == "remission" for k in subj]
    trt = [keys[k][1] == "Adalimumab" for k in subj]
    names = [r[0] for r in q[1:]]
    genes = [
        g.split("_")[0]
        if g.split("_")[0] in symbols and re.fullmatch("[A-Za-z0-9.-]+_OID[0-9]+", g)
        else ""
        for g in names
    ]
    y0, y1 = [
        np.array([[num(r[sample[k, t]]) for k in subj] for r in q[1:]]) for t in ("pre", "post")
    ]
    for tag, Y in [("baseline", y0), ("change", y1 - y0)]:
        fit(
            "RA39610_Olink_" + tag,
            n,
            "01.01",
            "Olink",
            "serum",
            "same_treatment_cohort",
            "NPX" if tag == "baseline" else "NPX_change_difference",
            names,
            Y,
            arm,
            "Remission vs non-remission, adjusted for treatment group. "
            + ("Pre-treatment only." if tag == "baseline" else "Difference in post minus pre NPX.")
            + " 34/58 columns keyed. One borderline pair excluded.",
            subj,
            "subject" if tag == "baseline" else "subject_change",
            [trt],
            genes,
        )


def pxd():
    md = {r[0]: r[1:] for r in sheet(local("2477_2739_Sample_annotation.xlsx"))[1:]}
    assert len(md) == 53
    for prefix in ("2477", "2739"):
        (n,) = [n for n in source if n.startswith(prefix + "_MS")]
        d = sheet(local(n))
        s = {
            re.match(r"Abundance Ratio: \(F\d+, ([^)]+)\)", h)[1]: j
            for j, h in enumerate(d[0])
            if str(h).startswith("Abundance Ratio:")
        }
        if prefix == "2739":
            del s["NewRef1"]
        assert set(s) == {a for a in md if md[a][1] == "P" + prefix}, (
            set(s) - md.keys(),
            md.keys() - set(s),
        )
        lo = [
            r
            for r in d[1:]
            if r[1] == "High" and r[2] == "Master Protein" and "OS=Homo sapiens " in str(r[4])
        ]
        ids = [r[3] for r in lo]
        names = [re.search(r"GN=(\S+)", r[4]) for r in lo]
        genes = [h[1] if h and h[1] in symbols else "" for h in names]
        for label, dd in [
            ("Sepsis_1", "09.01"),
            ("Sepsis_3", "09.01"),
            ("Pancr_1", "02.07"),
            ("Pancr_3", "02.07"),
        ]:
            if prefix == "2477" and "Pancr" in label:
                continue
            keys = sorted(k for k in s if md[k][-1] in (label, "Control"))
            a = [md[k][-1] == label for k in keys]
            sets = sorted(set(md[k][0] for k in keys))
            cov = [[md[k][0] == v for k in keys] for v in sets[1:]]
            y = [[num(r[s[k]]) if len(r) > s[k] else np.nan for k in keys] for r in lo]
            fit(
                "PXD080484_" + prefix + "_" + label,
                n,
                dd,
                "MS_proteome",
                "plasma",
                "shared_controls",
                "log2_reference_ratio",
                ids,
                y,
                a,
                label
                + " vs control, adjusting for multiplex set within MS run "
                + prefix
                + ". Separate strata with shared controls. C06,C07,C09 were rerun. Possible repeated specimens across time labels.",
                keys,
                cov=cov,
                genes=genes,
            )


ra()
pxd()
save("extra")
