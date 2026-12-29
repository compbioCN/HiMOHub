from p_model import *


def celiac():
    k = "PXD069517"
    sample = {v[2].strip(): v[0] for v in excel(select(k, "legend"))[1:]}
    m = {v[0]: v for v in excel(select(k, "Patients"))[1:]}
    assert set(m) == set(sample.values()) and len(m) == len(sample) == 28
    sx = [m[sample["F" + str(i)]][2] for i in range(1, 29)]
    print(sx)
    ids = [sample["F" + str(i)] for i in range(1, 29)]
    arm = [m[v][8] != "none" for v in ids]
    assert all(v.startswith("M" if c else "C") for v, c in zip(ids, arm)) and sum(arm) == 14
    sheet = book(select(k, "28samples")).worksheets[0]
    sheet.reset_dimensions()
    it = sheet.values
    h = next(it)
    assert "q-value" in h[9]
    assert all(h[j] == f"Abundances (Scaled): F{j - 25}: Sample" for j in range(26, 54))
    mat = []
    feats = []
    genes = []
    info = []
    for a in it:
        if (
            a[2] != "Master Protein"
            or not a[5]
            or not a[6]
            or a[9] is None
            or "decoy" in a[6].lower()
        ):
            continue
        if val(a[9]) > 0.01 or not np.isfinite(val(a[9])):
            continue
        numbers = [val(u) for u in a[26:54]]
        if not sum(x > 0 for x in numbers):
            continue
        f = str(a[5]) + "|" + str(a[3])
        hit = re.search(r" GN=([^ ]+)", a[6])
        human = "OX=9606 " in a[6]
        gene = hit[1] if hit and human else ""
        mat.append(numbers)
        feats.append(f)
        genes.append(gene)
        info.append(
            dict(
                feature=f,
                human=int(human),
                symbol=gene,
                source_description=a[6].replace("\t", " ").replace("\n", " "),
            )
        )
    print(k, len(feats), len(set(feats)), collections.Counter(sx))
    write("protein/metaproteins.tsv.gz", info)
    v = np.array(mat, float).T
    v[v <= 0] = np.nan
    assert set(sx) == {"F"}
    fit(
        k,
        k,
        "02.09",
        "fecal_metaproteome",
        "stool",
        "celiac with additional autoimmune diagnosis",
        "celiac without reported comorbidity",
        "log2 scaled abundance",
        np.log2(v),
        feats,
        ids,
        arm,
        unit="patient",
        genes=genes,
        cov=dict(age=[val(m[i][1]) for i in ids]),
        note="All women. Same underlying diagnosis in both groups. Master proteins with source q <=0.01. Gene symbols for human hits only. Heterogeneous comorbidity.",
    )


def oral():
    k = "PXD071843"
    a = excel(select(k, "Annotation"))
    h = a[0]
    ids = [v.replace("Intensity ", "") for v in h[9:24]]
    assert ids == list(h[24:39])
    f = [r[0] for r in a[1:]]
    print(k, len(f), len(set(f)))
    y = norm(np.array([[val(x) for x in r[9:24]] for r in a[1:]]).T)
    for t in ("A", "C"):
        ii = [i for i, z in enumerate(ids) if z.split("_")[0] in [t, "con"]]
        fit(
            k + "_" + t,
            k,
            "08.09",
            "MS_source_codes",
            "source codes only",
            t,
            "con",
            "median centered log2 signal",
            y[ii],
            f,
            [ids[i] for i in ii],
            [ids[i].startswith(t) for i in ii],
            unit="source_column",
            genes=[r[2] or "" for r in a[1:]],
            note="No confirmed code-to-clinical mapping. Excluded from clinical synthesis. Same controls in A and C.",
        )


def ras():
    k = "PXD026401"
    a = list(csv.DictReader(open(select(k, "combined")), delimiter="\t"))
    a = [
        r
        for r in a
        if "Homo sapiens" in r["Organism"] and not r["Protein"].startswith(("rev_", "contam_"))
    ]
    f = [r["Protein"] for r in a]
    print(k, len(f), len(set(f)))
    for arm in ("ulcer", "remission", "recurrence"):
        ids = [v + "_" + str(i + 1) for v in (arm, "control") for i in range(3)]
        y = norm(np.array([[val(r[i + " Total Intensity"]) for r in a] for i in ids]))
        fit(
            k + "_" + arm,
            k,
            "08.05",
            "MS_run",
            "saliva",
            arm,
            "control",
            "median centered log2 signal",
            y,
            f,
            ids,
            [1] * 3 + [0] * 3,
            unit="run",
            genes=[r["Gene Names"] for r in a],
            note="Only three run columns per condition, no donor linkage. Descriptive technical screen. Controls shared. No individual-level inference.",
        )


if __name__ == "__main__":
    for func in (oral, ras, celiac):
        try:
            func()
        except Exception as e:
            import traceback

            traceback.print_exc()
    if store:
        write("protein/extra_units.tsv", refs)
        write("protein/extra.tsv.gz", store)
        write("protein/extra_summary.tsv", ds)
