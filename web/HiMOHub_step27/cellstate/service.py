"""Read-only per-project TF and state-axis service. Endpoints only resolve predefined project IDs and path keys."""

import numpy as np
import json, csv, re
from pathlib import Path
from functools import lru_cache

H = Path(__file__).resolve().parent
P = H.parents[1] / "HiMOHub_step14" / "perstudy"
DATA = H / "data"
studies = json.loads((P / "studies.json").read_text())
subtitles = json.loads((P / "subtype_index.json").read_text())["projects"]
genes = (P / "genes.txt").read_text().splitlines()
gi = {v.upper(): j for j, v in enumerate(genes)}
cover = np.load(P / "cover.npy", mmap_mode="r")
units = [[] for _ in studies]
with (P / "units.tsv").open() as f:
    for j, r in enumerate(csv.DictReader(f, delimiter="\t")):
        if int(r["keep"]):
            units[int(r["id"])].append((j, int(r["local"]), int(r["keep"])))


@lru_cache(maxsize=12)
def load_json(path, modified):
    return json.loads(path.read_text())


def read(path):
    return load_json(path, path.stat().st_mtime_ns)


def slices(args, rows):
    try:
        offset = max(0, int(args.get("offset", 0)))
        limit = min(50000, max(1, int(args.get("limit", 350))))
    except (ValueError, TypeError):
        raise ValueError("Expected a row offset and a row limit.")
    return dict(total=len(rows), offset=offset, limit=limit, rows=rows[offset : offset + limit])


def profile(i, order, gene):
    q = gene.strip().upper()
    if q not in gi:
        raise ValueError("Unknown gene symbol")
    g = gi[q]
    v = np.full(len(order), np.nan, dtype="f")
    for j, o, k in units[i]:
        a, b = np.searchsorted(order, [o, o + k])
        if b <= a or not cover[j, g]:
            continue
        d = P / "data" / str(i) / str(j)
        ptr, row, val = (
            np.load(d / (nm + ".npy"), mmap_mode="r") for nm in ["ptr", "row", "value"]
        )
        sl = slice(ptr[g], ptr[g + 1])
        arr = np.zeros(k, "f")
        arr[row[sl]] = val[sl]
        v[a:b] = arr[order[a:b] - o]
    return v


def query(args):
    view = args.get("view", "info")
    if view == "status":
        st = DATA / "status.json"
        if st.exists():
            return dict(
                **read(st),
                donor=read(DATA / "effects.json") if (DATA / "effects.json").exists() else {},
            )
        rows = [(DATA / str(i)) for i in range(len(studies))]
        return dict(
            total=len(rows),
            tf=sum((j / "tf.json").is_file() for j in rows),
            ready=sum((j / "trajectory.json").is_file() for j in rows),
        )
    try:
        i = int(args["id"])
    except (KeyError, ValueError, TypeError):
        raise ValueError("Select a project ID.")
    if i < 0 or i >= len(studies):
        raise ValueError("Project ID out of range.")
    d = DATA / str(i)
    tf = d / "tf.json"
    tr = d / "trajectory.json"
    if not tf.exists():
        return dict(id=i, ready=False, paths=[], tf={"available": False}, reasons=[])
    reg = read(tf)
    traj = (
        read(tr)
        if tr.exists()
        else dict(paths=[], audit=[], reasons=[dict(reason="Analysis in progress", count=1)])
    )
    if view == "info":
        return dict(
            id=i,
            ready=True,
            complete=tr.exists(),
            tf_de=read(d / "effects.json")
            if (d / "effects.json").exists()
            else dict(tests=0, menu=[]),
            tf={k: v for k, v in reg.items() if k not in ("labels", "network")},
            paths=traj["paths"],
            reasons=traj["reasons"],
        )
    if view == "tf_de":
        if not (d / "effects.json").exists():
            return dict(id=i, ready=True, total=0, rows=[], menu=[])
        menu = read(d / "effects.json")["menu"]
        q = args.get("q", "").strip().casefold()
        cid = args.get("cid", "")
        cl = args.get("cluster", "")
        with (d / "effects.tsv").open() as f:
            rows = [
                r
                for r in csv.DictReader(f, delimiter="\t")
                if (not cid or cid == r["cid"])
                and (not cl or cl == r["cluster"])
                and (not q or q in r["tf"].casefold())
            ]
        result = slices(args, rows)
        for r in result["rows"]:
            for k in ("n_case", "n_ref", "profiles", "targets", "regulon", "paired"):
                r[k] = int(r[k])
            for k in ("effect", "lo", "hi", "p", "q", "q_all", "case_mean", "ref_mean"):
                r[k] = float(r[k])
        return dict(id=i, ready=True, menu=menu, **result)
    if view == "annotation":
        gr = args.get("group", "local")
        if gr not in ("lineage", "subtype", "local"):
            raise ValueError("Choose lineage, subtype or local.")
        a = d / "annotation.json"
        if not a.exists():
            return dict(id=i, ready=False, group=gr, rows=[], total=0)
        q = args.get("q", "").strip().casefold()
        rows = read(a)[gr]
        if q:
            rows = [r for r in rows if q in " ".join(str(v) for v in r.values()).casefold()]
        return dict(id=i, ready=True, group=gr, **slices(args, rows))
    if view == "audit":
        return dict(id=i, ready=True, **slices(args, traj["audit"]))
    if view == "tf":
        gr = args.get("group", "lineage")
        if gr not in ("lineage", "subtype", "local"):
            raise ValueError("Choose lineage, subtype or local.")
        if gr not in reg["groups"]:
            return dict(id=i, ready=True, rows=[], total=0, group=gr)
        label = args.get("label", "").strip().casefold()
        q = args.get("q", "").strip().casefold()
        ti = [j for j, r in enumerate(reg["network"]) if not q or q in r["tf"].casefold()]
        li = [
            j
            for j, r in enumerate(reg["labels"][gr])
            if not label or label in r["label"].casefold()
        ]
        with np.load(d / "tf.npz") as f:
            vals = f[gr]
        hits = [(float(vals[a, b]), a, b) for a in ti for b in li if np.isfinite(vals[a, b])]
        hits.sort(key=lambda r: -r[0])
        res = slices(args, hits)
        res["rows"] = [
            dict(**reg["labels"][gr][b], **reg["network"][a], score=round(v, 4))
            for v, a, b in res["rows"]
        ]
        return dict(id=i, ready=True, group=gr, **res)
    if view == "trajectory":
        if not traj["paths"]:
            return dict(id=i, ready=False, reasons=traj["reasons"], paths=[])
        key = args.get("key") or traj["paths"][0]["key"]
        descr = next((t for t in traj["paths"] if t["key"] == key), None)
        if not descr:
            raise ValueError("Choose an available trajectory.")
        z = read(d / (key + ".json"))
        out = dict(id=i, ready=True, **descr, bins=z)
        with np.load(d / (key + ".npz")) as a:
            n = len(a["time"])
            limit = min(n, 12000) if args.get("full") != "1" else n
            take = (
                np.sort(np.random.default_rng(512 + i).choice(n, limit, replace=False))
                if n > limit
                else np.arange(n)
            )
            out["displayed"] = limit
            for k in ("x", "y", "time", "root_score", "end_score"):
                out[k] = np.round(a[k][take].astype("d"), 5).tolist()
            names = [r["label"] for r in subtitles[i]["subtypes"]]
            out["label"] = [names[j] for j in a["labels"][take]]
            if args.get("gene"):
                v = profile(i, a["row"], args["gene"])
                out["gene"] = args["gene"].strip().upper()
                out["expression"] = [
                    round(float(t), 5) if np.isfinite(t) else None for t in v[take]
                ]
                bins = []
                for b, q in zip(z, np.array_split(np.argsort(a["time"], kind="stable"), 10)):
                    y = v[q]
                    ok = np.isfinite(y)
                    bins.append(
                        dict(
                            **b,
                            measured=int(ok.sum()),
                            mean=round(float(y[ok].mean()), 6) if ok.any() else None,
                        )
                    )
                out["bins"] = bins
        return out
    raise ValueError("Unknown view")
