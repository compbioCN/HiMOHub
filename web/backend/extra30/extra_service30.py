"""Read-only GSEA, TF, LIANA and GSE169360 aggregate lookup. All filesystem keys are validated."""

from pathlib import Path
import numpy as np, json, re
from functools import lru_cache

H = Path(__file__).resolve().parent
D = H / "data5"
P = H.parents[1] / "cellular_landscape"
G = (P / "perstudy/genes.txt").read_text().splitlines()
GI = {s.upper(): j for j, s in enumerate(G)}


def load(p):
    return json.loads(p.read_text())


@lru_cache(maxsize=2)
def book():
    return load(D / "sets.json")


@lru_cache(maxsize=1)
def net():
    return load(D / "network.json")


@lru_cache(maxsize=1)
def pairs():
    return load(D / "pairs.json")


@lru_cache(maxsize=1)
def clinical():
    return load(D / "clinical.json")


@lru_cache(maxsize=260)
def study(i):
    return load(D / str(i) / "info.json")


@lru_cache(maxsize=16)
def ranked(i, level):
    with np.load(D / str(i) / level / "rank.npz") as z:
        return z["rank"], z["tf"]


@lru_cache(maxsize=12)
def lr(i, level):
    with np.load(D / str(i) / level / "cci.npz") as z:
        return z["kept"], z["L"], z["R"], z["count"], z["tested"]


def index(t, a, default):
    if t is None or t == "":
        return default
    if not str(t).isdigit() or len(str(t)) > 8 or int(t) not in a:
        raise ValueError("Unknown selection.")
    return int(t)


def groups(d, ids):
    return [dict(index=int(j), label=d["labels"][j], n=d["n"][j]) for j in ids]


def gsfield(i, group, j):
    return np.load(D / str(i) / group / f"{int(j)}.npy", mmap_mode="r")


def num(x):
    return float(x) if np.isfinite(x) else None


def leading(ranks, term, sign):
    hit = np.where(np.isin(ranks, term))[0]
    k = len(hit)
    n = len(ranks)
    c = np.arange(1, k + 1)
    plus = c / k - (hit + 1 - c) / (n - k)
    minus = (c - 1) / k - (hit + 1 - c) / (n - k)
    if sign >= 0:
        peak = hit[np.argmax(plus)]
        genes = hit[hit <= peak]
    else:
        peak = hit[np.argmin(minus)]
        genes = hit[hit >= peak][::-1]
    return dict(hits=hit.tolist(), peak=int(peak), leading=[G[t] for t in ranks[genes]], total=n)


def nes(es, k, total):
    # Expected absolute Kolmogorov statistic in the continuous asymptotic null.
    z = np.sqrt(k * (1 - k / total))
    return float(es * (z + 0.12 + 0.11 / z) / (np.sqrt(np.pi / 2) * np.log(2)))


def mapset(i, group, set_id):
    import sys

    if str(P) not in sys.path:
        sys.path.append(str(P))
    from perstudy import service as sc

    term = book()["terms"][set_id]
    measured = sc._COVER[[u for u, off, rows in sc._UNITS[i]]].all(axis=0)
    used = [g for g in term[2] if measured[g]]
    if len(used) < 0.8 * len(term[2]):
        raise ValueError(
            f"Only {len(used)} of {len(term[2])} mapped genes were measured throughout this study. A map needs at least 80%."
        )
    if len(used) > 800:
        raise ValueError("Maps support sets with at most 800 jointly measured genes.")
    path = D / str(i)
    cached = set_id < 50 and (path / "hall.json").is_file()
    if cached:
        ids = load(path / "hall.json")
        v = np.load(path / "hall.npy", mmap_mode="r")[ids.index(set_id)]
    else:
        v = sc.score(i, used)
    ix = sc.preview(i, group)[0]
    result = sc.query(dict(id=str(i), view="map", group=group))
    result.update(
        gene=term[0].replace("_", " "),
        values=v[ix].astype("d").round(6).tolist(),
        measured=len(v),
        set=set_id,
        used=len(used),
        total=len(term[2]),
        cached=cached,
    )
    return result


def pairdata(i, group, order, c, a, b):
    idx = c.shape[0] * a + b
    start = int(c.ravel()[:idx].sum())
    if len(order) == 0:
        return None
    ranked = np.load(D / str(i) / group / "pairs.npy", mmap_mode="r")[start : start + int(c[a, b])]
    inds = np.searchsorted(ranked["index"], order)
    out = ranked[inds]
    if not np.array_equal(out["index"], order):
        raise ValueError("Inconsistent interaction index.")
    return out


def gsea(i, group, d, x):
    terms = book()["terms"]
    fams = book()["ranges"]
    fam = x.get("family") or "Hallmark"
    if fam not in fams:
        raise ValueError("Unknown gene-set collection.")
    a, b = fams[fam]
    ids = d["groups"]
    choice = index(x.get("label"), ids, ids[0] if ids else None)
    result = dict(
        groups=groups(d, ids), family=fam, families=list(fams), label=choice, rows=[], total=0
    )
    if choice is None:
        return result
    f = gsfield(i, group, choice)
    valid = np.isfinite(f["p"][a:b])
    direction = x.get("direction")
    if direction == "up":
        valid &= f["es"][a:b] > 0
    if direction == "down":
        valid &= f["es"][a:b] < 0
    q = x.get("q", "").replace(" ", "_").strip("_").upper()
    gene = x.get("gene", "").strip().upper()
    if gene and gene not in GI:
        raise ValueError("Unknown atlas gene.")
    keys = [
        int(k + a)
        for k in np.flatnonzero(valid)
        if (not q or q in terms[k + a][0].upper()) and (not gene or GI[gene] in terms[k + a][2])
    ]
    keys.sort(key=lambda k: float(f["p"][k]))
    result["total"] = len(keys)
    result["tests"] = int(np.isfinite(f["p"][a:b]).sum())
    if not keys:
        return result
    pick = index(x.get("set"), keys, keys[0])
    section = [pick] + [j for j in keys if j != pick][:11]
    labels = [choice] + [j for j in ids if j != choice][:11]
    heat = [list(map(num, gsfield(i, group, k)["es"][section])) for k in labels]
    result["heat"] = dict(
        rows=[dict(index=t, name=terms[t][0]) for t in section],
        columns=groups(d, labels),
        values=heat,
    )
    rank = ranked(i, group)[0][ids.index(choice)]
    rank = rank[rank >= 0]
    result["rows"] = [
        dict(
            index=k,
            name=terms[k][0],
            k=int(f[k]["k"]),
            es=float(f[k]["es"]),
            nes=nes(float(f[k]["es"]), int(f[k]["k"]), len(rank)),
            p=float(f[k]["p"]),
            q=float(f[k]["q"]),
        )
        for k in keys
    ]
    result["detail"] = dict(
        index=pick, name=terms[pick][0], **leading(rank, terms[pick][2], f[pick]["es"])
    )
    return result


def tf(i, group, d, x):
    ids = d["groups"]
    choice = index(x.get("label"), ids, ids[0] if ids else None)
    result = dict(groups=groups(d, ids), label=choice, rows=[], total=0)
    if choice is None:
        return result
    tbl = net()
    ranks, stat = ranked(i, group)
    j = ids.index(choice)
    rank = ranks[j]
    rank = rank[rank >= 0]
    path = P / "cellstate/data" / str(i)
    meta = load(path / "tf.json")
    tabs = {r["tf"]: a for a, r in enumerate(meta["network"])}
    ids2 = {r["label"]: a for a, r in enumerate(meta["labels"][group])}
    with np.load(path / "tf.npz") as f:
        vals = f[group]

    def signed(t, l):
        if tbl[t][0] not in tabs or d["labels"][l] not in ids2:
            return None
        return num(vals[tabs[tbl[t][0]], ids2[d["labels"][l]]])

    choices = []
    q = x.get("q", "").upper().strip()
    for k, (name, targets) in enumerate(tbl):
        if q and q not in name.upper():
            continue
        hit, n, p, adj, limit = stat[j, k]
        if not np.isfinite(adj):
            continue
        top = set(rank[: int(limit)])
        overlap = " ".join(
            ("+" if sign > 0 else "-") + G[gene] for gene, sign in targets if gene in top
        )
        choices.append(
            dict(
                index=k,
                name=name,
                hits=int(hit),
                targets=int(n),
                score=signed(k, choice),
                p=float(p),
                q=float(adj),
                overlap=overlap,
            )
        )
    result.update(background=len(rank), top=int(stat[j, 0, -1]), total=len(choices))
    if x.get("sort") == "score":
        choices.sort(key=lambda r: -abs(r["score"] or 0))
    else:
        choices.sort(key=lambda r: r["p"])
    result["rows"] = choices
    if not choices:
        return result
    labels = [choice] + [l for l in ids if l != choice][:11]
    section = choices[:12]
    if x.get("sort") == "score":
        heat = [[signed(t["index"], l) for t in section] for l in labels]
    else:
        heat = [
            [
                num(-np.log10(max(1e-300, stat[ids.index(l), t["index"], 3])))
                if np.isfinite(stat[ids.index(l), t["index"], 3])
                else None
                for t in section
            ]
            for l in labels
        ]
    result["heat"] = dict(rows=section, columns=groups(d, labels), values=heat)
    return result


def cci(i, group, d, x):
    keep, L, R, C, test = lr(i, group)
    full = C
    ids = keep.tolist()
    result = dict(groups=groups(d, ids), rows=[], total=0)
    if not ids:
        return result
    terms = pairs()
    s = index(x.get("sender"), ids, ids[0])
    q = x.get("q", "").upper().strip().replace(" ", "_")
    if q:
        filt = np.array([q in (a + "_" + b).upper() for a, b in terms])
        idx = np.nonzero(filt)[0]
        LS = (L[idx] > 0).astype("f")
        RS = (R[idx] > 0).astype("f")
        C = (LS.T @ RS).astype("i4")
    else:
        idx = np.arange(len(terms))
    a = ids.index(s)
    if not x.get("sender") and not x.get("receiver"):
        cand = C.copy()
        if len(cand) > 1:
            np.fill_diagonal(cand, 0)
        if np.any(cand):
            a = int(np.unravel_index(cand.argmax(), cand.shape)[0])
            s = ids[a]
    rec = C[a].copy()
    if len(ids) > 1:
        rec[a] = -1
    if rec.max() < 1:
        rec = C[a]
    r = index(x.get("receiver"), ids, ids[int(rec.argmax())])
    b = ids.index(r)
    top = idx[(L[idx, a] > 0) & (R[idx, b] > 0)]
    weights = np.sqrt(L[top, a] * R[top, b])
    order = np.argsort(-weights, kind="stable")
    stats = pairdata(i, group, top, full, a, b)
    result["rows"] = [
        dict(
            index=int(top[j]),
            ligand=terms[top[j]][0],
            receptor=terms[top[j]][1],
            sender_mean=float(L[top[j], a]),
            receiver_mean=float(R[top[j], b]),
            score=float(weights[j]),
            eligible_group_pairs=int(stats[j]["bg"]),
            p=float(stats[j]["p"]),
            q=float(stats[j]["q"]),
        )
        for j in order
    ]
    labels = list(dict.fromkeys([a, b] + np.argsort(-C[a], kind="stable").tolist()))[:12]
    dots = [
        [float(v) for v in np.sqrt(L[top[order[:12]], a] * R[top[order[:12]], l])] for l in labels
    ]
    result.update(
        sender=s,
        receiver=r,
        total=len(top),
        matrix=C.tolist(),
        tested=int(test[a, b]),
        expressed=int(C.sum()),
        pair_count=len(terms),
        heat=dict(
            rows=[
                dict(name=z["ligand"] + " → " + z["receptor"], index=z["index"])
                for z in result["rows"][:12]
            ],
            columns=groups(d, [ids[l] for l in labels]),
            values=dots,
        ),
    )
    return result


COHORTS = ["GSE169360", "GSE27957", "GSE28042"]


@lru_cache(maxsize=3)
def clinical_symbols(st):
    import sqlite3
    from contextlib import closing

    if st not in COHORTS:
        raise ValueError("Select an outcome study.")
    if st == COHORTS[0]:
        return list(clinical()["results"])
    with closing(sqlite3.connect(f"file:{D / st}.sqlite?mode=ro&immutable=1", uri=True)) as db:
        return [r[0] for r in db.execute("select symbol from summaries order by symbol")]


def outcome(st, g):
    import sqlite3, zlib
    from contextlib import closing

    if st not in COHORTS:
        raise ValueError("Select an outcome study.")
    if st == COHORTS[0]:
        return clinical()["results"].get(g)
    with closing(sqlite3.connect(f"file:{D / st}.sqlite?mode=ro&immutable=1", uri=True)) as db:
        row = db.execute("select payload from summaries where symbol=?", (g,)).fetchone()
        return json.loads(zlib.decompress(row[0])) if row else None


def clinical_summary(st):
    if st == COHORTS[0]:
        return {**load(D / "summary.json")["clinical"], "endpoint": "UC relapse", "followup": 12.1}
    if st not in COHORTS:
        raise ValueError("Select an outcome study.")
    return {**load(D / (st + ".json")), "endpoint": "Lung transplantation or death"}


def query(params):
    tab = params.get("tab") or params.get("view") or "gsea"
    if tab == "status":
        return {**load(D / "summary.json"), "cohorts": [clinical_summary(st) for st in COHORTS]}
    if tab == "survival":
        st = params.get("cohort") or COHORTS[0]
        names = clinical_symbols(st)
        g = (params.get("gene") or "S100A8").strip().upper()
        ret = clinical_summary(st)
        if params.get("list") == "1":
            return {**ret, "symbols": names}
        rows = []
        for study_id in COHORTS:
            rec = outcome(study_id, g)
            rows.append(
                dict(
                    **clinical_summary(study_id),
                    cox=rec.get("cox") if rec else None,
                    measured=bool(rec),
                )
            )
        return {
            **ret,
            "gene": g[:64],
            "result": outcome(st, g),
            "matches": [k for k in names if k.startswith(g)][:15],
            "cohorts": rows,
        }

    if tab not in ("gsea", "tf", "cci", "mapset"):
        raise ValueError("Unknown analysis.")
    i = index(params.get("id"), range(260), None)
    if i is None:
        raise ValueError("Select a study.")
    card = study(i)
    levels = card["levels"]
    available = [
        t
        for t, d in levels.items()
        if (d["tested"] if tab == "cci" else d["tf"] if tab == "tf" else sum(d["sets"].values()))
    ]
    group = params.get("group") or (available[0] if available else "lineage")
    if group not in levels:
        raise ValueError("Unknown annotation.")
    if tab == "mapset":
        return mapset(i, group, index(params.get("set"), range(len(book()["terms"])), 0))
    a = dict(
        id=i, project=card["project"], group=group, available=available, profiles=card["n"], tab=tab
    )
    more = {"gsea": gsea, "tf": tf, "cci": cci}[tab](i, group, levels[group], params)
    return {**a, **more}


def _tabular(rows):
    import io, csv

    f = io.StringIO()
    w = csv.writer(f, delimiter="\t", lineterminator="\n")

    def prep(t):
        if isinstance(t, str) and t[:1] in ["=", "+", "-", "@"]:
            return "'" + t
        return t

    for j, row in enumerate(rows):
        if j == 0:
            w.writerow(list(row))
        w.writerow([prep(k) for k in row.values()])
        if f.tell() > 60000:
            yield f.getvalue().encode("utf-8")
            f.seek(0)
            f.truncate()
    if f.tell():
        yield f.getvalue().encode("utf-8")


def _rows(r, tab, kind):
    if tab == "survival":
        if not r.get("result"):
            return
        result = r["result"]
        base = dict(
            study=r["study"],
            endpoint=r["endpoint"],
            gene=r["gene"],
            people=r["people"],
            events=r["events"],
            median=result["median"],
        )
        if result["cox"]:
            base.update({"cox_" + k: v for k, v in result["cox"].items()})
        km = result["km"]
        if not km:
            yield base
            return
        for end in ["lower", "upper"]:
            for t in km[end]["rows"]:
                yield dict(
                    **base,
                    logrank_p=km["p"],
                    logrank_q=km["q"],
                    group=end,
                    **{("events_at_time" if k == "relapses" else k): v for k, v in t.items()},
                )
        return
    base = dict(id=r["id"], project=r["project"], annotation=r["group"])
    m = {x["index"]: x["label"] for x in r["groups"]}
    if tab == "cci":
        if kind == "counts":
            for a, s in enumerate(m.values()):
                for b, t in enumerate(m.values()):
                    yield dict(**base, sender=s, receiver=t, expressed_pairs=r["matrix"][a][b])
            return
        base.update(sender=m[r["sender"]], receiver=m[r["receiver"]])
    else:
        base.update(group=m[r["label"]])
    if tab == "gsea":
        base["collection"] = r["family"]
        if kind == "leading":
            for j, gene in enumerate(r["detail"]["leading"]):
                yield dict(**base, term=r["detail"]["name"], order=j + 1, gene=gene)
            return
    if tab == "tf":
        base.update(gene_universe=r.get("background"), positive_list=r.get("top"))
    for z in r["rows"]:
        yield dict(**base, **z)


def download(p):
    t = p.get("tab")
    if t not in ["survival", "gsea", "tf", "cci"]:
        raise ValueError("Select an analysis.")
    r = query(p)
    kind = p.get("export", "results")
    if kind not in ["counts", "leading", "results"]:
        raise ValueError("Select an export type.")
    if t != "survival" and not r.get("rows") and kind != "counts":
        raise ValueError("No results for this selection.")
    suf = (
        (r["study"] + "_" + r["gene"])
        if t == "survival"
        else f"{r['id']}_{r['group']}_{r.get('label', r.get('sender'))}"
    )
    return (
        "HiMOHub_" + suf + "_" + t + "_" + kind + ".tsv",
        "text/tab-separated-values; charset=utf-8",
        _tabular(_rows(r, t, kind)),
    )
