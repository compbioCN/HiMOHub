from common import *

# Fixed prefix bytes preserve the published IDs across directory renames.
FILE_ID_PREFIX = bytes.fromhex("48694d4f4875625f737465707333347c")

src = Path("sources")
external = []
parts = []
project = {}
items = []
checks = []


def register(g, p, fields, s, sdesc, dx):
    tag = "GEO/GSE" + str(g)
    fid = hashlib.sha256(FILE_ID_PREFIX + p.name.encode("utf-8")).hexdigest()
    checkinputs = [p] + fields
    block = "new_" + tag[4:]
    if tag in remain:
        block = remain[tag]["block_id"]
        fid = next(x["file_id"] for x in files(g) if "series_matrix" in x["name"])
    else:
        external.append(
            dict(
                project=tag,
                disease_ids=dx,
                title=sdesc,
                platform=s[0]["platform"],
                n_samples=len(s),
                file_id=fid,
                url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE" + str(g),
            )
        )
    project[str(g)] = {
        "rows": s,
        "block_id": block,
        "disease_ids": dx,
        "file_id": fid,
        "title": sdesc,
    }
    for path in checkinputs:
        if path.parent == src:
            url = (
                f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{str(g)[:-3]}nnn/GSE{g}/"
                + ("matrix/" if "series_matrix" in path.name else "suppl/")
                + path.name
            )
        else:
            url = str(path)
        parts.append(
            dict(
                project=tag,
                file_id=fid,
                file=path.name,
                sha256=digest(path),
                bytes=path.stat().st_size,
                source=url,
            )
        )


def regmatrix(g, df=None, mode="counts"):
    tag = "GEO/GSE" + str(g)
    p = work / f"{g}.gz"
    s = project[str(g)]["rows"]
    if df is None:
        r = src / f"GSE{g}_series_matrix.txt.gz"
        if not p.exists():
            p.symlink_to(r.resolve())
        with gzip.open(p, "rt") as f:
            for l in f:
                if l.startswith("!series_matrix_table_begin"):
                    break
            cols = next(csv.reader([next(f)], delimiter="\t"))
            vals = np.array(
                [l.rstrip("\r\n").split("\t")[1:] for l in f if not l.startswith("!")], float
            )
        mode = "deposited_signal"
    else:
        features, keys, vals = df
        assert len(features) == len(set(features))
        assert np.isfinite(vals).all() and (vals >= 0).all()
        if mode == "counts":
            assert (vals == np.round(vals)).all()
        if p.is_symlink():
            p.unlink()
        with (
            p.open("wb") as raw,
            gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=2) as z,
        ):
            z.write(("feature\t" + "\t".join(keys) + "\n").encode())
            for k, v in zip(features, vals.astype(int) if mode == "counts" else vals):
                z.write((k + "\t" + "\t".join(map(str, v)) + "\n").encode())
        cols = ["feature"] + keys
    assert len(cols) == len(set(cols))
    assert all(k in {r["sample_id"] for r in s} for k in cols[1:])
    (work / f"{g}.keys").write_text(json.dumps({k: j + 2 for j, k in enumerate(cols[1:])}))
    low = np.nanmin(vals)
    high = np.nanmax(vals)
    checks.append(
        dict(
            project=tag,
            id=g,
            n=len(cols) - 1,
            array=int(df is None),
            sep="tab",
            min=low,
            max=high,
            fraction=float(np.nanmean(np.abs(vals - np.round(vals)) > 1e-5)),
            ncol=len(cols),
            header_missing=0,
            feature="",
            scale=mode,
        )
    )
    items.append(
        dict(
            project=tag,
            file_id=project[str(g)]["file_id"],
            sha256=digest(p),
            filename=r.name if df is None else f"GSE{g}_derived.tsv.gz",
            bytes=p.stat().st_size,
            disposition="public_GEO_matrix"
            if df is None
            else "reconstructed_from_verified_columns",
        )
    )


for g, dx in [
    (25724, "05.03"),
    (25401, "05.04"),
    (55200, "05.04"),
    (76894, "05.03"),
    (299006, "08.10"),
    (20966, "05.03"),
    (156669, "08.07"),
    (125866, "08.07"),
    (64216, "08.07"),
    (274202, "08.07"),
]:
    p = src / f"GSE{g}_series_matrix.txt.gz"
    a = defaultdict(list)
    with gzip.open(p, "rt") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            if row[0].startswith("!series_matrix_table"):
                break
            a[row[0]].append(row[1:])
    s = []
    for i, k in enumerate(a["!Sample_geo_accession"][0]):
        attr = [r[i] for r in a["!Sample_characteristics_ch1"]]
        d = {x.split(": ", 1)[0].lower(): x.split(": ", 1)[-1] for x in attr}
        sex = {"male": "M", "female": "F", "m": "M", "f": "F"}.get(
            d.get("gender", d.get("gender (m/f)", "")).lower(), ""
        )
        t = a["!Sample_title"][0][i]
        donor = t.split(":")[0] if g == 76894 else ""
        age = d.get("age", d.get("age (years)", "")).split(" ")[0]
        s.append(
            dict(
                sample_id=k,
                title=t,
                platform=a["!Sample_platform_id"][0][i],
                source_name=a["!Sample_source_name_ch1"][0][i],
                organism=a["!Sample_organism_ch1"][0][i],
                characteristics_json=json.dumps(attr),
                donor_id=donor,
                age_raw=age,
                sex=sex,
                disease_raw=d.get(
                    "disease state",
                    next((v for k, v in d.items() if k.startswith("diabetes status")), ""),
                ),
            )
        )
    register(
        g,
        p,
        sorted(src.glob("GSE299006_*.txt.gz"))[:-1] if g == 299006 else [],
        s,
        a["!Series_title"][0][0],
        dx,
    )
    if g in (25724, 25401, 55200, 76894):
        regmatrix(g)
    if g == 299006:
        chunks = []
        for code, head in [
            ("HC", "Healthy control"),
            ("A", "Abscess"),
            ("G", "Granuloma"),
            ("C", "Cyst"),
        ]:
            path = src / f"GSE{g}_{code}.txt.gz"
            with gzip.open(path, "rt") as fp:
                reader = csv.reader(fp, delimiter="\t")
                hdr = next(reader)[2:]
                rows = list(reader)
            sig = [v[:2] for v in rows]
            assert not chunks or anchor == sig
            anchor = sig
            keys = [
                next(r["sample_id"] for r in s if r["title"] == head + t[len(code) :]) for t in hdr
            ]
            chunks.append((keys, np.array([v[2:] for v in rows], float)))
        kk = [x[0] for x in anchor]
        cnt = Counter(kk)
        use = [i for i, k in enumerate(kk) if k and cnt[k] == 1]
        regmatrix(
            g,
            (
                [kk[i] for i in use],
                sum((x[0] for x in chunks), []),
                np.hstack([x[1] for x in chunks])[use],
            ),
        )
for g in (271586, 237398, 89843):
    s = samples(g)
    fs = files(g)
    series = next(x for x in fs if "series_matrix" in x["name"])
    fields = [x for x in fs if x != series]
    register(
        g,
        path_for(series["file_id"]),
        [path_for(x["file_id"]) for x in fields],
        s,
        bps["GEO/GSE" + str(g)]["title"],
        remain["GEO/GSE" + str(g)]["disease_ids"],
    )
    if g == 89843:
        with gzip.open(path_for(fields[0]["file_id"]), "rt") as f:
            reader = csv.reader(f, delimiter=" ")
            hdr = next(reader)
            rows = list(reader)
        ids = {x["title"].removeprefix("Blood_Platelets_"): x["sample_id"] for x in s}
        cols = [t for t in hdr if t in ids and re.match("Vumc-(ChronPan|HD|MS)-", t)]
        ix = [hdr.index(x) for x in cols]
        regmatrix(
            g,
            (
                [x[0] for x in rows],
                [ids[x] for x in cols],
                np.array([[x[i] for i in ix] for x in rows], float),
            ),
        )
    else:
        chunks = []
        for a in sorted(fields, key=lambda x: x["name"]):
            sid = a["name"].split("_")[0]
            title = next(r["title"] for r in s if r["sample_id"] == sid)
            if g == 237398:
                assert title == a["name"].split("_")[2]
            with gzip.open(path_for(a["file_id"]), "rt") as fp:
                if g != 237398:
                    next(fp)
                rows = list(csv.reader(fp, delimiter="\t"))
            kk = [r[0] for r in rows]
            assert not chunks or kk == anchor
            anchor = kk
            chunks.append((sid, [r[1] for r in rows]))
        cnt = Counter(kk)
        use = [i for i, k in enumerate(kk) if k and cnt[k] == 1 and not k.startswith("__")]
        regmatrix(
            g,
            (
                [kk[i] for i in use],
                [x[0] for x in chunks],
                np.array([x[1] for x in chunks], float).T[use],
            ),
            mode="FPKM" if g == 271586 else "counts",
        )
write("external.tsv", external)
write("additional_inputs.tsv", parts)
write("additional_sources.tsv", items)
write("new_review.tsv", checks)
(work / "new.json").write_text(json.dumps(project))
write(
    "external_labels.tsv",
    [
        dict(project="GEO/GSE" + g, **r)
        for g, x in project.items()
        if "GEO/GSE" + g not in remain
        for r in x["rows"]
    ],
)
