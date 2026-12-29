from libraries import *
import tempfile, subprocess


def one(f):
    m = mtx[f]
    p = Path(manifest[f]["path"])
    s = manifest[f]["projects"]
    n, nb, nn = map(int, (m["matrix_rows"], m["matrix_cols"], m["entries"]))
    row = dict(
        file_id=f,
        project=s,
        name=p.name,
        status="",
        genes=0,
        barcodes=nb,
        pass_barcodes=0,
        kept_umi=0,
        mt_features=0,
        origin="raw_name"
        if "raw" in p.name.lower()
        else "filtered_name"
        if "filt" in p.name.lower()
        else "unspecified",
        note="",
    )
    try:
        feat = Path(manifest[m["feature_file"]]["path"])
        with (gzip.open if feat.suffix == ".gz" else open)(feat, "rt") as h:
            rows = [line.rstrip("\r\n").replace('"', "").split("\t") for line in h]
        assert len(rows) == n
        names = [x[min(1, len(x) - 1)] for x in rows]
        if sum(x[0].startswith("ENSG") for x in rows) < 500:
            raise ValueError("not_human_reference")
        use = "".join(
            "0"
            if len(x) >= 3 and x[2] not in ("", "Gene Expression")
            else "2"
            if g.upper().startswith("MT-")
            else "1"
            for x, g in zip(rows, names)
        )
        row.update(genes=n - use.count("0"), mt_features=use.count("2"))
        if "2" not in use:
            row["note"] = "no_mito_filter"
        a = subprocess.run(
            [binary, str(p), str(n), str(nb), str(nn)],
            input=use,
            text=True,
            capture_output=True,
            timeout=180,
        )
        if a.returncode:
            raise ValueError(a.stderr[:60] or "signal")
        arr = np.fromstring(a.stdout, sep=" ", dtype=np.int64)
        assert len(arr) == n + 1
        row.update(status="ok", pass_barcodes=int(arr[0]), kept_umi=int(arr[1:].sum()))
        return row, names, use, arr[1:]
    except Exception as e:
        row.update(status="review", note=type(e).__name__ + ":" + str(e)[:90])
        return row, [], "", []


if __name__ == "__main__":
    ids0 = [
        f
        for f, x in mtx.items()
        if index[f]["disposition"] == "screened"
        and x["check_result"] == "dimensions_match"
        and 10000 <= ti(x["matrix_rows"]) <= 150000
        and ti(x["matrix_cols"]) <= 200000
        and ti(x["entries"]) <= 120000000
        and all(
            projects.get(q, {}).get("status") == "not_modeled"
            for q in manifest[f]["projects"].split("|")
        )
    ]
    ids0 = sorted(ids0, key=lambda f: (ti(manifest[f]["expected_bytes"]), f))
    print("requested", len(ids0), flush=True)
    with tempfile.TemporaryDirectory() as d:
        binary = d + "/mtx"
        subprocess.run(["g++", "-O3", "mtx.cpp", "-lz", "-o", binary], check=True)
        cache = {}
        rows = []
        namesets = {}
        vals = []

        def parse(f):
            r, g, use, v = one(f)
            if not g:
                return r, (), v
            unique = Counter(g)
            I = [i for i, z in enumerate(g) if z and use[i] != "0" and unique[z] == 1]
            key0 = tuple(g[i] for i in I)
            key = namesets.setdefault(key0, key0)
            return r, key, v[I]

        with concurrent.futures.ThreadPoolExecutor(9) as pool:
            for i, (r, g, v) in enumerate(pool.map(parse, ids0)):
                rows.append(r)
                vals.append((g, v))
                if i % 25 == 0:
                    print(i, Counter(x["status"] for x in rows), r["note"], flush=True)
        genes = sorted(set(x for row in namesets for x in row))
        ix = {g: j for j, g in enumerate(genes)}
        save("mtx_genes.tsv", (dict(column=i, gene=k) for i, k in enumerate(genes)))
        save("mtx_libraries.tsv", rows)
        Y = np.full((len(rows), len(genes)), -1, np.int64)
        columns = {glist: np.array([ix[g] for g in glist]) for glist in namesets}
        for i, (g, v) in enumerate(vals):
            if g:
                Y[i, columns[g]] = v
        np.savez_compressed("mtx_counts.npz", counts=Y)
        print(len(genes), Counter(x["status"] for x in rows), sum(x["pass_barcodes"] for x in rows))
