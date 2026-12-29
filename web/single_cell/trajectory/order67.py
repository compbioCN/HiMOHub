"""Serve only the post-merge exploratory graphs and label-complete fixed axes."""

import json
from pathlib import Path
from functools import lru_cache
import numpy as np
import groups67 as groups

HOME = Path(__file__).resolve().parent
EXPLORE = HOME / "paths"
FIXED = HOME / "fixed"


@lru_cache(maxsize=18)
def stored(i, j):
    if not 0 <= i < 260 or j < 0:
        raise ValueError("Invalid project or state axis.")
    menu = json.loads((EXPLORE / f"{i}.json").read_bytes())
    if j >= len(menu):
        raise ValueError("Select an available state axis.")
    with np.load(EXPLORE / f"{i}-{j}.npz") as data:
        return menu[j], {k: data[k] for k in data.files}


def fixed_query(cs, archive, meta, args):
    i = meta["id"]
    if not meta["paths"]:
        return dict(id=i, ready=False, reasons=meta["reasons"], paths=[])
    key = args.get("key") or meta["paths"][0]["key"]
    desc = next((r for r in meta["paths"] if r["key"] == key), None)
    if not desc:
        raise ValueError("Choose an available trajectory.")
    folder = (FIXED if key in meta["local_keys"] else archive) / str(i)
    bins = cs.read(folder / (key + ".json"))
    out = dict(id=i, ready=True, **desc, bins=bins)
    with np.load(folder / (key + ".npz")) as a:
        n = len(a["time"])
        take = np.arange(n)
        if args.get("full") != "1" and n > 12000:
            take = np.sort(np.random.default_rng(512 + i).choice(n, 12000, replace=False))
        out["displayed"] = len(take)
        for k in ("x", "y", "time", "root_score", "end_score"):
            out[k] = np.round(a[k][take].astype("d"), 5).tolist()
        names = groups.rows(i, "subtype")
        ix = groups.mapping(i, "subtype")[a["labels"][take]]
        out["label"] = [names[j]["label"] for j in ix]
        out["colors"] = {names[k]["label"]: names[k]["color"] for k in np.unique(ix)}
        if args.get("gene"):
            v = cs.profile(i, a["row"], args["gene"])
            out["gene"] = args["gene"].strip().upper()
            out["expression"] = [round(float(y), 5) if np.isfinite(y) else None for y in v[take]]
            rows = []
            for b, part in zip(bins, np.array_split(np.argsort(a["time"], kind="stable"), 10)):
                y = v[part]
                ok = np.isfinite(y)
                rows.append(
                    dict(
                        **b,
                        measured=int(ok.sum()),
                        mean=round(float(y[ok].mean()), 6) if ok.any() else None,
                    )
                )
            out["bins"] = rows
    return out


def install(order44, b):
    from cellstate import service as cs
    import version15

    if getattr(order44, "merged67", False):
        return
    summary = json.loads((FIXED / "summary.json").read_bytes())
    archive = HOME.parents[1] / "cellular_landscape/cellstate/data"
    meta = [json.loads((FIXED / str(i) / "trajectory.json").read_bytes()) for i in range(260)]
    for study in b.S:
        i = study["id"]
        study["paths44"] = len(json.loads((EXPLORE / f"{i}.json").read_bytes()))
        study["fixed44"] = len(meta[i]["paths"])
        if study["fixed44"] != summary["counts"][i]:
            raise ValueError("Incomplete trajectory inventory")
    for row in version15.tfa:
        i = int(row["id"])
        row.update(
            n_paths=str(summary["counts"][i]), unique_trajectory_profiles=str(summary["unique"][i])
        )
    original_query, olddir = order44.query, HOME.parents[1] / "matrix_catalog/analysis/paths"

    def query_order(args):
        data = original_query(args)
        if args["view"] != "order_info":
            return data
        before = json.loads((olddir / f"{int(args['id'])}.json").read_bytes())

        def identity(p):
            return p["level"], p["lin"], p["t"], p["m"]

        oldmenus = {identity(p): (j, p) for j, p in enumerate(before)}
        for p in data:
            j, oldpanel = oldmenus.get(identity(p), (None, None))
            p["legacy_panel"] = j
            if oldpanel is not None:
                for root in p["groups"]:
                    root["legacy_indices"] = [
                        r["index"]
                        for r in oldpanel["groups"]
                        if groups.name(r["label"]) == root["label"]
                    ]
        return data

    order44.query = query_order
    order44.BASE = EXPLORE
    order44.stored = stored
    old = cs.query
    status = {k: v for k, v in summary.items() if k not in ("counts", "unique")}

    def query(args):
        view = args.get("view", "info")
        if view == "status":
            return dict(old(args), **status)
        if view not in ("trajectory", "audit", "info"):
            return old(args)
        i = int(args.get("id", -1))
        if not 0 <= i < 260:
            raise ValueError("Invalid project")
        doc = meta[i]
        if view == "info":
            return dict(old(args), paths=doc["paths"], reasons=doc["reasons"])
        if view == "audit":
            return dict(id=i, ready=True, **cs.slices(args, doc["audit"]))
        return fixed_query(cs, archive, doc, args)

    cs.query = query
    order44.merged67 = True
