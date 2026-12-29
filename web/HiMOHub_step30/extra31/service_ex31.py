"""Read-only project networks. IDs always resolved against a fixed study catalog."""

from pathlib import Path
import csv, io, json, os, numpy as np
from functools import lru_cache
from extra30 import extra_service30 as old
from perstudy import service as sc

H = Path(__file__).resolve().parent
D = H / "data"


def load(p):
    return json.loads(p.read_text())


@lru_cache(maxsize=1)
def sets():
    return load(D / "terms.json")


@lru_cache(maxsize=1)
def factors():
    return load(D / "network.json")


@lru_cache(maxsize=1)
def cellchat():
    db = load(D / "cellchat.json")
    db.update(
        index={g: j for j, g in enumerate(db["genes"])},
        families=sorted(set(p["family"] for p in db["pairs"])),
    )
    return db


@lru_cache(maxsize=260)
def info(i):
    return load(D / str(i) / "tf.json")


@lru_cache(maxsize=60)
def small(i, key):
    with np.load(D / str(i) / (key + ".npz")) as z:
        return {k: z[k] for k in z.files}


@lru_cache(maxsize=6)
def array(i, key):
    with np.load(D / str(i) / (key + ".npz")) as z:
        return {k: z[k] for k in z.files}


def valid(x, allowed, default):
    v = x or default
    if v not in allowed:
        raise ValueError("Selection unavailable.")
    return v


def nums(a):
    return [old.num(v) for v in a]


def canonical(d):
    i = old.index(d.get("id"), range(260), None)
    if i is None:
        raise ValueError("Select a study.")
    view = valid(d.get("view"), ["activity", "chip", "sets", "signals", "map"], "activity")
    study = old.study(i)
    if view == "signals":
        choices = [k for k, v in load(D / str(i) / "lr.json").items() if v["candidates"]]
    elif view == "activity" or view == "map":
        choices = list(study["levels"])
    else:
        families = (
            ["ENCODE", "ChEA"]
            if view == "chip"
            else ["Reactome", "WikiPathways", "BioCarta", "Cell signatures"]
        )
        choices = [
            k for k, v in load(D / str(i) / "ranks.json").items() if any(v[t] for t in families)
        ]
    level = valid(d.get("group"), study["levels"], choices[0] if choices else "lineage")
    meta = study["levels"][level]
    result = dict(
        id=i,
        group=level,
        view=view,
        project=study["project"],
        profiles=study["n"],
        available=choices,
    )
    return i, level, meta, result


def values(i, j):
    o = info(i)
    items = o["factors"]
    idx = old.index(j, [r[0] for r in items], items[0][0])
    pos = [r[0] for r in items].index(idx)
    return idx, np.memmap(
        D / str(i) / "activity.bin", dtype="f2", mode="r", offset=pos * o["n"] * 2, shape=(o["n"],)
    )


def mapdata(i, level, d):
    j, v = values(i, d.get("factor"))
    ix, x, y, grp = sc.preview(i, level)
    order = np.argsort(np.abs(v[ix]), kind="stable")
    return dict(
        name=factors()[j][0],
        index=j,
        x=x[order].astype("d").round(5).tolist(),
        y=y[order].astype("d").round(5).tolist(),
        values=v[ix][order].astype("d").round(5).tolist(),
        n=len(v),
        groups=grp[order].tolist(),
    )


def screen(i, level, meta, d, result):
    view = result["view"]
    a = array(i, level)
    spans = sets()["spans"]
    families = {
        "sets": ["Reactome", "WikiPathways", "BioCarta", "Cell signatures"],
        "activity": ["DoRothEA"],
        "chip": ["ENCODE", "ChEA"],
    }[view]
    family = valid(d.get("family"), families, families[0])
    if not d.get("family") and view != "activity":
        totals = load(D / str(i) / "ranks.json")[level]
        family = next((k for k in families if totals[k]), family)
    start, end = spans[family]
    refs = sets()["terms"]
    group_ids = a["ids"].tolist()
    activity = view == "activity"
    ids = [k for k in range(len(meta["n"])) if meta["n"][k] >= 5] if activity else group_ids
    first = max(ids, key=lambda k: meta["n"][k]) if ids else None
    j = old.index(d.get("label"), ids, first)
    result.update(
        families=families, family=family, groups=old.groups(meta, ids), label=j, rows=[], total=0
    )
    if not ids:
        return result
    k = group_ids.index(j) if j in group_ids else None
    q = d.get("q", "").strip().replace(" ", "_").upper()
    plain = d.get("target", "").strip().upper()
    if plain and plain not in old.GI:
        raise ValueError("Unknown target gene.")
    target = old.GI.get(plain)
    keys = []
    if activity:
        means = small(i, "means")[level]
        loc = {r[0]: t for t, r in enumerate(info(i)["factors"])}
        counts = {r[0]: r[1] for r in info(i)["factors"]}
    direction = valid(d.get("direction"), ["up", "down", "all"], "all")
    result["tests"] = int(np.isfinite(a["p"][k, start:end]).sum()) if k is not None else 0
    for t in range(start, end):
        name, url, targets = refs[t]
        if q and q not in name.upper().replace(" ", "_"):
            continue
        if target is not None and target not in targets:
            continue
        if activity and t - start not in loc:
            continue
        z = old.num(a["z"][k, t]) if k is not None else None
        if not activity and z is None:
            continue
        mean = float(means[loc[t - start], j]) if activity else None
        es = old.num(a["es"][k, t]) if view == "sets" and k is not None else None
        val = mean if activity else z / (np.sqrt(np.pi / 2) * np.log(2)) if view == "sets" else z
        if (direction == "up" and val <= 0) or (direction == "down" and val >= 0):
            continue
        p = old.num(a["p"][k, t]) if z is not None else None
        adj = old.num(a["q"][k, t]) if z is not None else None
        nt = int(a["k"][k, t]) if k is not None else None
        keys.append(
            dict(
                index=t,
                name=name,
                k=nt,
                total=len(targets),
                measured=counts[t - start] if activity else None,
                score=float(val),
                z=z,
                es=es,
                p=p,
                q=adj,
            )
        )
    if not keys:
        return result
    keys.sort(key=lambda r: -abs(r["score"]) if activity else r["p"])
    pick = old.index(d.get("term"), [r["index"] for r in keys], keys[0]["index"])
    section = [pick] + [r["index"] for r in keys if r["index"] != pick]
    if d.get("all") != "1":
        section = section[:16]
    hm = np.full((len(section), len(ids)), np.nan)
    if activity:
        hm = means[[loc[t - start] for t in section]][:, ids]
    else:
        hm = a["z"][:, section].T
        if view == "sets":
            hm = hm / (np.sqrt(np.pi / 2) * np.log(2))
    result.update(
        total=len(keys),
        rows=keys,
        term=pick,
        heat=[dict(index=t, name=refs[t][0], values=nums(v)) for t, v in zip(section, hm)],
    )
    name, url, ts = refs[pick]
    detail = dict(
        name=name, url=url if url.startswith("https://www.gsea-msigdb.org/") else "", total=len(ts)
    )
    if family == "ChEA":
        pmid = next((s for s in name.split() if s.isdigit() and len(s) >= 6), None)
        if pmid:
            detail["url"] = "https://pubmed.ncbi.nlm.nih.gov/" + pmid + "/"
    signs = {}
    available = None
    if activity:
        detail["factor"] = pick - start
        signs = {g: (s, tier) for g, s, tier in factors()[pick - start][1]}
        available = sc._COVER[[u for u, _, _ in sc._UNITS[i]]].all(axis=0)
        detail["mean"] = nums(means[loc[pick - start]])
    if k is not None:
        r = old.ranked(i, level)[0][k]
        r = r[r >= 0]
        idx = {int(g): m + 1 for m, g in enumerate(r)}
    else:
        idx = {}
        r = []
    detail["ranked"] = len(r)
    edge = set()
    if view == "sets":
        running = old.leading(r, ts, a["es"][k, pick])
        detail.update(running)
        edge = set(running["leading"])
    detail["targets"] = [
        dict(
            gene=old.G[g],
            rank=idx.get(g),
            edge=old.G[g] in edge if view == "sets" else None,
            sign=signs.get(g, (None, None))[0],
            tier=signs.get(g, (None, None))[1],
            measured=bool(available[g]) if activity else None,
        )
        for g in sorted(ts, key=lambda g: (idx.get(g, 999999), old.G[g]))
    ]
    result["detail"] = detail
    return result


def donors(i, level, src, tgt, order):
    name = "linked_" + level
    if not (D / str(i) / (name + ".npz")).exists() or not len(order):
        return None
    z = small(i, name)
    s, t = np.where(z["cat"] == src)[0], np.where(z["cat"] == tgt)[0]
    same, ix, iy = np.intersect1d(z["people"][s], z["people"][t], return_indices=True)
    a, b = s[ix], t[iy]
    db = cellchat()

    def array_for(kind):
        grp = np.unpackbits(z[kind][np.r_[a, b]], axis=1)
        out = np.ones((len(same), len(order)), bool)
        for label, part in zip(("ligand", "receptor"), (grp[: len(a)], grp[len(a) :])):
            sub = [[db["index"][g] for g in db["pairs"][t][label]] for t in order]
            g = np.array([j for rows in sub for j in rows])
            starts = np.cumsum([0] + list(map(len, sub[:-1])))
            out &= np.logical_and.reduceat(part[:, g], starts, axis=1)
        return out.sum(axis=0)

    return len(same), array_for("covered"), array_for("seen")


def signals(i, level, meta, d, result):
    db = cellchat()
    pairs = db["pairs"]
    a = array(i, "cci_" + level)
    keep = a["keep"].tolist()
    n = len(keep)
    path = valid(d.get("path"), ["All", *db["pathways"]], "All")
    family = valid(d.get("family"), ["All", *db["families"]], "All")
    text = d.get("q", "").strip().upper()
    strict = d.get("strict") == "1"
    filt = np.asarray(
        [
            (path == "All" or p["path"] == path)
            and (family == "All" or p["family"] == family)
            and (
                not text
                or text in (" ".join(p["ligand"] + p["receptor"] + [p["key"], p["path"]])).upper()
            )
            for p in pairs
        ]
    )
    result.update(
        groups=old.groups(meta, keep),
        families=["All", *db["families"]],
        family=family,
        pathways=["All", *db["pathways"]],
        path=path,
        rows=[],
        total=0,
        strict=strict,
    )
    if n == 0:
        return result
    if filt.all():
        C = a["sig"] if strict else a["count"]
    else:
        mask = filt[a["ids"]]
        if strict:
            mask &= a["q"] < 0.05
        cs = np.r_[0, mask.cumsum(dtype="i4")]
        C = np.diff(cs[a["index"]]).reshape(n, n)
    mat = C.copy()
    if d.get("sender"):
        j = old.index(d.get("sender"), keep, None)
        s = keep.index(j)
    else:
        if n > 1:
            np.fill_diagonal(mat, 0)
        s = int(np.argmax(np.max(mat if mat.max() else C, axis=1)))
    rec = C[s].copy()
    if n > 1:
        rec[s] = -1
    r = keep.index(
        old.index(d.get("receiver"), keep, keep[int((rec if rec.max() > 0 else C[s]).argmax())])
    )
    lo, hi = a["index"][s * n + r : s * n + r + 2]
    tests = a["ids"][lo:hi]
    use = np.where(filt[tests] & ((a["q"][lo:hi] < 0.05) if strict else True))[0] + lo
    order = a["ids"][use]
    assert len(order) == C[s, r]
    result.update(
        sender=keep[s],
        receiver=keep[r],
        matrix=C.tolist(),
        measured=int(a["measured"][s, r]),
        tested=int(a["tested"][s, r]),
        total=len(order),
        edges=int(C.sum()),
        database=len(pairs),
        support=None,
    )
    if not len(order):
        return result
    linked = donors(i, level, keep[s], keep[r], order)
    if linked is not None:
        result["support"] = linked[0]
    rows = []
    for b, t in enumerate(order):
        v = pairs[t]
        lig = float(a["L"][t, s])
        rec = float(a["R"][t, r])
        p = old.num(a["p"][use[b]])
        q = old.num(a["q"][use[b]])
        rows.append(
            dict(
                index=int(t),
                path=v["path"],
                family=v["family"],
                ligand="+".join(v["ligand"]),
                receptor="+".join(v["receptor"]),
                source=lig,
                target=rec,
                score=(lig * rec) ** 0.5,
                p=p,
                q=q,
                eligible=int(linked[1][b]) if linked is not None else None,
                supported=int(linked[2][b]) if linked is not None else None,
                evidence=v["evidence"],
            )
        )
    rows.sort(key=lambda row: (row["q"] if row["q"] is not None else 2, -row["score"]))
    pick = old.index(d.get("pair"), [r["index"] for r in rows], rows[0]["index"])
    result["rows"] = rows
    result["pair"] = pick
    v = pairs[pick]
    result["detail"] = dict(
        **v,
        subunits=[
            dict(
                gene=g,
                role=role,
                n=int(a["sub_n"][db["index"][g], b]),
                detected=int(a["sub_pos"][db["index"][g], b]),
                mean=float(a["sub_mean"][db["index"][g], b]),
                p=old.num(a["sub_p"][db["index"][g], b]),
            )
            for role, b in [("ligand", s), ("receptor", r)]
            for g in v[role]
        ],
    )
    section = [pick] + [row["index"] for row in rows if row["index"] != pick][:13]
    result["heat"] = []
    for t in section:
        wt = np.sqrt(a["L"][t, s] * a["R"][t, :])
        if strict:
            for ix in range(n):
                l, h = a["index"][s * n + ix : s * n + ix + 2]
                jj = int(np.searchsorted(a["ids"][l:h], t)) + l
                if jj == h or a["ids"][jj] != t or not a["q"][jj] < 0.05:
                    wt[ix] = 0
        result["heat"].append(
            dict(
                index=t,
                name="+".join(pairs[t]["ligand"]) + " → " + "+".join(pairs[t]["receptor"]),
                values=nums(wt),
            )
        )
    return result


def query(d):
    if d.get("view") == "status":
        return load(H / "summary.json")
    i, level, meta, result = canonical(d)
    if result["view"] == "map":
        return {**result, **mapdata(i, level, d)}
    if result["view"] == "signals":
        return signals(i, level, meta, d, result)
    return screen(i, level, meta, d, result)


def tsv(rows):
    it = iter(rows)
    head = next(it, None)
    if head is None:
        return
    if isinstance(head, dict):
        header = list(head)

        def encode(row):
            return [row.get(k) for k in header]

        import itertools

        it = itertools.chain((head,), it)
    else:
        header = head

        def encode(row):
            return row

    def cell(t):
        if isinstance(t, str) and t.startswith(("=", "+", "-", "@")):
            return "'" + t
        return "" if t is None else t

    b = io.StringIO()
    wr = csv.writer(b, delimiter="\t", lineterminator="\n")
    wr.writerow(header)
    for row in it:
        wr.writerow([cell(t) for t in encode(row)])
        if b.tell() > 32768:
            yield b.getvalue().encode()
            b.seek(0)
            b.truncate()
    if b.tell():
        yield b.getvalue().encode()


def export_map(i, level, idx):
    j, v = values(i, idx)
    yield ["study_row_1based", "UMAP1", "UMAP2", "group", factors()[j][0] + "_z"]
    labels = old.study(i)["levels"][level]["labels"]
    with np.load(sc.path(i) / "layout.npz") as f:
        x = f["x"]
        y = f["y"]
        k = f[level]
    for a in range(len(v)):
        yield [a + 1, float(x[a]), float(y[a]), labels[k[a]], float(v[a])]


def export_rows(r, kind):
    key = r["view"]
    ids = r["groups"]
    level = r["group"]
    lab = {row["index"]: row["label"] for row in ids}
    if kind == "heat":
        yield ["term"] + [v["label"] for v in ids]
        for m in r.get("heat", []):
            yield [m["name"]] + m["values"]
    elif kind == "matrix":
        if key != "signals":
            raise ValueError("A source-target matrix requires signaling results.")
        yield ["sender"] + [v["label"] for v in ids]
        for group, row in zip(ids, r.get("matrix", [])):
            yield [group["label"]] + row
    elif kind == "genes":
        for t in r.get("detail", {}).get("targets", []):
            yield {
                "study": r["project"],
                "group": lab.get(r.get("label")),
                "collection": r["family"],
                "term": r["detail"]["name"],
                **t,
            }
        for t in r.get("detail", {}).get("subunits", []):
            yield {
                "study": r["project"],
                "source_group": lab.get(r.get("sender")),
                "target_group": lab.get(r.get("receiver")),
                "pair": r["detail"]["key"],
                **t,
            }
    else:
        context = dict(study=r["project"], resolution=level, collection=r["family"])
        if key == "signals":
            context.update(
                sender=lab.get(r.get("sender")),
                receiver=lab.get(r.get("receiver")),
                common_donors=r.get("support"),
            )
        else:
            context["group"] = lab.get(r.get("label"))
        for row in r["rows"]:
            yield {**context, **row}


def report(i):
    with (D / str(i) / "networks.pdf").open("rb") as stream:
        while chunk := stream.read(131072):
            yield chunk


def download(d):
    i, level, m, r = canonical(d)
    if d.get("export") == "pdf":
        if not (D / str(i) / "networks.pdf").is_file():
            raise ValueError("No report for this project.")
        return f"HIM{i:03d}_networks.pdf", "application/pdf", report(i)
    kind = valid(d.get("export"), ["table", "heat", "matrix", "genes", "scores"], "table")
    suffix = ""
    if kind == "scores" or r["view"] == "map":
        idx, _ = values(i, d.get("factor"))
        suffix = "_TF" + str(idx)
        rows = export_map(i, level, d.get("factor"))
    else:
        r = query(dict(d, all="1" if kind == "heat" else "0"))
        if not r["rows"] and kind != "matrix":
            raise ValueError("No results for these selections.")
        if kind == "matrix" and r["view"] != "signals":
            raise ValueError("Select ligand–receptor pathways.")
        rows = export_rows(r, kind)
        suffix = "_" + r["family"].replace(" ", "_").replace("-", "_")
        suffix += (
            ("_" + str(r.get("sender")) + "_" + str(r.get("receiver")))
            if r["view"] == "signals"
            else "_" + str(r.get("label"))
        )
        if kind == "genes":
            suffix += "_" + str(r.get("pair", r.get("term", 0)))
    filename = f"HIM{i:03d}_{level}_{r['view']}_{kind}{suffix}.tsv"
    return filename, "text/tab-separated-values; charset=utf-8", tsv(rows)
