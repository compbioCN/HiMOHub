from hlib import *
import numpy as np

symbols = {q["Symbol"] for q in read(p2 / "design/gene_reference.tsv")}


def tag(s):
    return hashlib.sha256(s.encode("utf8")).hexdigest()[:16]


def lung():
    ds = "GSE237120"
    mat = local(ds + "_matrix_Log2_Q3_normalized.txt.gz")
    with gzip.open(mat, "rt") as f:
        for r in f:
            if r.startswith("ID_REF"):
                break
        headers = next(f).rstrip("\r\n").split("\t")[1:]
        info = list(csv.reader(f, delimiter="\t"))
    names = [a[0] for a in info]
    values = np.array([a[1:] for a in info], float)
    assert len(set(names)) == len(names) == 18677 and np.isfinite(values).all()
    region = {title + ".dcc": (sid, d) for sid, title, d in geo(ds) if d.get("condition")}
    assert len(set(headers)) == len(headers) == 115 and set(headers) == set(region)
    roi = collections.defaultdict(list)
    mapped = []
    for j, x in enumerate(headers):
        sid, d = region[x]
        pid = re.sub(r"^(COPD\d+)[LR][UL]L$", r"\1", d["patient"])
        assert re.fullmatch(r"(?:COPD|UA)\d+", pid)
        key = tag(ds + "|" + pid)
        roi[key].append((j, d))
        mapped.append([sid, key, d["condition"], d["processing date"], d["tissue.mount"]])
    write("lung_roi_keys.tsv", "gsm subject arm batch mount", mapped)
    summ = []
    columns = []
    for key, rs in sorted(roi.items()):
        (arm,) = set(d["condition"] for j, d in rs)
        assert (
            len(
                {
                    d["%laa950 whole.lung"]
                    for j, d in rs
                    if d.get("%laa950 whole.lung", "") not in ("", "NA")
                }
            )
            <= 1
        )
        assert {d["processing date"] for j, d in rs} <= {"BCM-June", "BCM-August"} and {
            d["tissue.mount"] for j, d in rs
        } <= {"oct", "paraffin"}
        summ.append(
            [
                key,
                arm,
                len(rs),
                len(set(d["patient"] for j, d in rs)),
                np.mean([d["tissue.mount"] == "oct" for j, d in rs]),
                np.mean([d["processing date"] == "BCM-August" for j, d in rs]),
            ]
        )
        columns.append(values[:, [j for j, d in rs]].mean(axis=1))
    y = np.column_stack(columns)
    neg = y[names.index("NegProbe-WTX")]
    count = (y > neg).sum(1)
    keep = (count >= len(summ) * 0.5) & (np.std(y, axis=1) > 0)
    print("lung", collections.Counter(s[1] for s in summ), "passed", sum(keep), flush=True)
    write("lung_subjects.tsv", "subject arm n_roi n_lobes fraction_oct fraction_aug", summ)
    write(
        "lung_filter.tsv.gz",
        "feature n_above_negative included",
        ([n, k, int(x)] for n, k, x in zip(names, count, keep)),
    )
    write(
        str(local("lung.tsv")),
        "feature gene " + " ".join(x[0] for x in summ),
        ([g, g if g in symbols else "", *a] for g, a, t in zip(names, y, keep) if t),
    )


def soma(ds, platform):
    with open(platform + ".soft", encoding="utf8") as f:
        txt = f.readlines()
        anno = {
            r["ID"]: r
            for r in csv.DictReader(
                txt[txt.index("!platform_table_begin\n") + 1 : -1], delimiter="\t"
            )
        }
        assert len(anno) == 1310
    with gzip.open(local(ds + "_series_matrix.txt.gz"), "rt") as f:
        for r in f:
            if r.startswith("!series_matrix_table_begin"):
                break
        tab = csv.reader(f, delimiter="\t")
        samples = next(tab)[1:]
        a = [r for r in tab if r[0].startswith("SL")]
        meas = np.array([r[1:] for r in a], float)
        assert np.isfinite(meas).all() and (meas > 0).all()
        probes = [r[0] for r in a]
        assert len(probes) == len(set(probes)) and set(probes) <= set(anno)
    notes = []
    for k in probes:
        q = anno[k]
        g = q["EntrezGeneSymbol"].strip()
        if g in symbols and re.fullmatch(r"[a-zA-Z0-9._-]+", g):
            gene = g
        else:
            gene = ""
        notes.append([ds, platform, k, gene, g, q["UniProt"], q["Target"]])
    assert len(set(samples)) == len(samples) and set(samples) == {x[0] for x in geo(ds)}
    write(
        str(local(ds + ".tsv")),
        "feature gene " + " ".join(samples),
        ([r[2], r[3], *np.log2(x)] for r, x in zip(notes, meas)),
    )
    if ds == "GSE317366":
        meta = []
        for sid, title, d in geo(ds):
            arm, sub = title.split()[0].split("_")
            meta.append([sid, tag(ds + "|" + sub), arm])
        assert len(set(u[1] for u in meta)) == 47 and collections.Counter(x[2] for x in meta) == {
            "CD": 12,
            "UC": 11,
            "non-IBD": 24,
        }
        write("ibd_specimens.tsv", "gsm subject arm", meta)
    else:
        meta = {}
        for sid, title, d in geo(ds):
            pt = tag(ds + "|" + d["patient_id"])
            arm = d["disease"]
            hospital = d["hospital"]
            if (
                d["Sex"].upper() not in ("M", "F")
                or d["sample quality hemolysis score"] != "0"
                or hospital not in ("NIH", "CCHMC/Grom")
            ):
                continue
            if arm not in ("Active sJIA, no MAS", "Inactive sJIA", "sJIA-LD", "Controls"):
                continue
            key = arm, pt
            candidate = (float(d["age(year)"]), sid, pt, arm, d["Sex"].upper(), hospital)
            if key not in meta or candidate < meta[key]:
                meta[key] = candidate
        write(str(local("sjia.tsv")), "age gsm subject arm sex center", sorted(meta.values()))
        write(
            "sjia_specimens.tsv",
            "gsm subject arm center",
            ([sid, pt, arm, h] for a, sid, pt, arm, s, h in sorted(meta.values())),
        )
        print("sjia", collections.Counter((r[3], r[5]) for r in meta.values()))
    print(ds, len(notes), "mapped", sum(bool(r[3]) for r in notes))
    return notes


def olink():
    baseline = {}
    data = collections.defaultdict(dict)
    defs = collections.defaultdict(set)
    baseline_labels = collections.defaultdict(set)
    with open(local("aifi_altra_sound-life_olink.csv")) as f:
        c = csv.reader(f)
        h = next(c)
        assert (
            h[10] == "olink.NPX_norm"
            and h[12] == "olink.LOD_norm"
            and h[14] == "subject.progressionGroup"
        )
        for r in c:
            if r[25] != "0":
                continue
            key = tag("ALTRA|" + r[15])
            baseline_labels[key].add(r[13])
            if r[13] != "ACPA+ At-risk (ARI)":
                continue
            arm = {"Progression (CONV)": "progressor", "No Progression (NONC)": "nonprogressor"}[
                r[14]
            ]
            if arm == "progressor":
                assert float(r[24]) < 0
            meta = (arm, r[2], r[16], r[20], r[0])
            assert baseline.setdefault(key, meta) == meta
            k = r[6]
            assert key not in data[k]
            data[k][key] = (r[10], r[12])
            defs[k].add((r[4], r[5], r[7]))
    assert all(len(baseline_labels[k]) == 1 for k in baseline)
    ids = sorted(baseline)
    assert len(ids) == 44 and all(
        len({v[0] for v in baseline.values() if v[1] == b}) == 2
        for b in set(v[1] for v in baseline.values())
    )
    ann = []
    mat = []
    mask = np.array([baseline[i][0] == "progressor" for i in ids])
    for k, d in sorted(data.items()):
        if len(defs[k]) != 1 or not all(i in d for i in ids):
            continue
        try:
            a = np.array([d[i] for i in ids], float)
        except ValueError:
            continue
        if not np.isfinite(a).all() or np.std(a[:, 0]) == 0:
            continue
        below = a[:, 0] < a[:, 1]
        panel, assay, uid = next(iter(defs[k]))
        gene = assay if assay in symbols else ""
        ann.append(
            [
                k,
                gene,
                panel,
                assay,
                uid,
                len(ids),
                sum(below),
                sum(below[mask]),
                sum(below[~mask]),
                np.median(a[:, 1]),
            ]
        )
        mat.append([k, gene, *a[:, 0]])
    print("Olink", collections.Counter(baseline[i][0] for i in ids), "passed", len(mat))
    write(
        "olink_annotation.tsv",
        "assay_id gene panel assay uniprot n n_below_lod n_below_progressor n_below_nonprogressor median_lod",
        ann,
    )
    write(
        str(local("olink_specimens.tsv")),
        "subject arm batch age sex",
        ([i, *baseline[i][:4]] for i in ids),
    )
    write(str(local("olink.tsv")), "feature gene " + " ".join(ids), mat)


def oral():
    with open(local("Expriment_design.csv")) as f:
        design = {r["Sample ID"]: (r["Patient"], r["sources"].lower()) for r in csv.DictReader(f)}
    assert len(design) == 9 and set(design.values()) == set(
        itertools.product("123", ["saliva", "gcf", "serum"])
    )
    with open(local("Protein_Report.xls"), encoding="latin1") as f:
        tab = csv.reader(f, delimiter="\t")
        heads = next(itertools.islice(tab, 47, None))
        assert heads[13] == "Total spectrum count" and heads[11] == "Exclusive unique peptide count"
        data = collections.defaultdict(dict)
        labels = {}
        for r in tab:
            if r == ["END OF FILE"]:
                break
            pt, bio = design[r[2]]
            key = r[6]
            assert r[1].lower() == bio and (pt, bio) not in data[key]
            assert labels.setdefault(key, r[5]) == r[5]
            data[key][pt, bio] = int(r[13]), int(r[11])
    out = []
    for k, row in sorted(data.items()):
        m = re.search(r" GN=([^ ]+)", labels[k])
        gene = m.group(1) if m and m.group(1) in symbols and "," not in k else ""
        for b in ["saliva", "gcf", "serum"]:
            have = [row[i, b] for i in "123" if (i, b) in row]
            out.append(
                [
                    k,
                    gene,
                    b,
                    3,
                    len(have),
                    sum(z[0] > 0 for z in have),
                    sum(z[1] >= 2 for z in have),
                ]
            )
    print("PRIDE", len(data), "groups", collections.Counter((x[2], x[6]) for x in out))
    write(
        "oral_ms_detection.tsv",
        "protein_group gene biofluid n_assayed n_listed n_positive_spectra n_at_least_two_exclusive_peptides",
        out,
    )


lung()
ann = soma("GSE197546", "GPL23119") + soma("GSE317366", "GPL33741")
write("somascan_annotation.tsv", "project platform feature gene raw_gene uniprot target", ann)
olink()
oral()
