from core import *
from sets import enrich, defs
import os, sys, multiprocessing as mp, traceback, time, collections, warnings, pandas as pd
from scipy import linalg

os.umask(0o077)
warnings.simplefilter("ignore", RuntimeWarning)
T = A / "source_registry/tables"


def gather():
    global links, lookup
    lookup = {}
    entries = pd.read_table(
        T / "geo_samples.tsv.gz",
        dtype=str,
        keep_default_na=False,
        usecols=[
            "project",
            "sample_id",
            "title",
            "organism",
            "tissue",
            "group_label",
            "donor_id",
            "treatment",
            "response",
            "time_state",
            "sex",
        ],
    )
    for k, v in entries[entries.organism == "Homo sapiens"].groupby("project"):
        lr = {r.sample_id: r for r in v.itertuples()}
        t = collections.Counter(v.title)
        lr.update(
            {
                r.title: r
                for r in v.itertuples()
                if r.title and t[r.title] == 1 and r.title not in lr
            }
        )
        lookup[k] = lr
    links = collections.defaultdict(list)
    cm = {(r["project"], r["contrast"]): k for k, r in tests.items() if "contrast" in r}
    for name in ("study_atlas", "shared_controls", "study_harmonization", "assay_comparisons"):
        p = A / name / "bulk"
        q = {}
        for r in csv.DictReader((p / "contrasts.tsv").open(), delimiter="\t"):
            if (r["project"], r["contrast"]) in cm:
                q[r["contrast"]] = r
                r["key"] = cm[r["project"], r["contrast"]]
                r["members"] = []
                links[r["file_id"]].append(r)
        for v in csv.DictReader(
            (
                p / ("all_design_members.tsv" if name == "assay_comparisons" else "membership.tsv")
            ).open(),
            delimiter="\t",
        ):
            if v["contrast"] in q:
                q[v["contrast"]]["members"].append(v)


def info(k):
    if k in models:
        d = models[k]
        nums = range(d["n_reference"] + d["n_case"])
        t = tests[k]
        i = next(i for i, r in reg.items() if k in r["tables"])
        s = []
        for j in nums:
            cn = j < d["n_reference"]
            off = j if cn else j - d["n_reference"]
            s.append(
                {
                    "id": ("R" if cn else "C") + f"{off + 1:04d}",
                    "group": d["reference"] if cn else d["case"],
                    "donor": "P%04d" % (off + 1) if d["paired"] else None,
                }
            )
        return dict(
            key=k,
            idx=i,
            project=d["project"],
            assay=d["assay"],
            platform=d["platform"],
            scale=d["scale"],
            n=len(s),
            samples=s,
            label="Model · " + t["name"],
            source="Analysis units from the fitted comparison",
            prior=k,
            comparisons=[k],
        )
    d = json.loads((S / (k + ".json")).read_text())
    labs = d["samples"]
    m = lookup.get(d["project"], {})
    rows = [m.get(v) for v in labs]
    if not any(rows) and d["idx"] in (614, 437, 530, 580, 635, 538):
        rows = [m.get(v.split("_")[0]) for v in labs]
    codes = {
        v: "D%04d" % (j + 1)
        for j, v in enumerate(sorted(set(r.donor_id for r in rows if r is not None and r.donor_id)))
    }
    out = [
        dict(
            id=f"S{j + 1:04d}",
            group=r.group_label or None,
            tissue=r.tissue or None,
            treatment=r.treatment or None,
            response=r.response or None,
            visit=r.time_state or None,
            sex=r.sex or None,
            donor=codes.get(r.donor_id),
        )
        if r is not None
        else dict(id=f"S{j + 1:04d}")
        for j, r in enumerate(rows)
    ]
    # Only exact project-local accession matches can be used to render a curated arm.
    keys = []
    lab = {r.sample_id: j for j, r in enumerate(rows) if r is not None}
    if len(lab) == sum(r is not None for r in rows):
        for v in links.get(d["file"], []):
            memo = v["members"]
            if not memo or not all(r["sample_id"] in lab for r in memo):
                continue
            for r in memo:
                out[lab[r["sample_id"]]][v["key"]] = (
                    v["group1"] if r["arm"] == "case" else v["group0"]
                )
            keys.append(v["key"])
    d["samples"] = out
    d["comparisons"] = keys
    d["aligned"] = len(lab)
    return d


def score(x, ids, genes):
    use = collections.defaultdict(list)
    for j, s in enumerate(genes):
        if s:
            use[s].append(j)
    need = sorted(set(use).intersection(g for _, _, v in defs[:135] for g in v))
    if not need:
        return [], np.empty((0, x.shape[1]), dtype="f4")
    a = np.vstack(
        [x[use[s][0]] if len(use[s]) == 1 else np.nanmedian(x[use[s]], axis=0) for s in need]
    ).astype("f4")
    std = np.nanstd(a, axis=1, ddof=1)
    valid = np.isfinite(std) & (std > 1e-7)
    ix = {s: j for j, s in enumerate(need) if valid[j]}
    a = (a - np.nanmean(a, axis=1)[:, None]) / np.maximum(1e-7, std[:, None])
    records = []
    rows = []
    for h, (lib, name, g) in enumerate(defs[:135]):
        mapped = [v for v in g if v in ix]
        if len(mapped) < max(3, 0.20 * len(g)):
            continue
        group = a[[ix[v] for v in mapped]]
        count = np.isfinite(group).sum(0)
        row = np.nanmean(group, axis=0)
        row[count < 0.5 * len(mapped)] = np.nan
        if np.isfinite(row).sum() < 2:
            continue
        rows.append(row)
        records.append(dict(term=h, name=name, library=lib, genes=mapped, total=len(g)))
    return records, np.array(rows, dtype="f4").reshape(len(rows), x.shape[1])


def run(k):
    try:
        if (D / (k + ".json")).exists():
            return k, "existing"
        d = info(k)
        x, ids, genes = matrix(k)
        n = x.shape[1]
        assert n == len(d["samples"]) == d["n"] and len(ids) == len(genes) == len(x)
        d["measured"] = len(x)
        d["mapped_genes"] = len(set(v for v in genes if v))
        d["transformed"] = False
        d["units"] = d["scale"]
        if k not in models:
            v = d["scale"].lower()
            if ("count" in v or "recount" in v) and np.nanmin(x) >= 0 and ("norm" not in v):
                depth = np.nansum(x, axis=0, dtype="d")
                if (depth > 0).all():
                    x = np.log2(x * np.float32(1e6 / depth) + 1)
                    d["transformed"] = True
                    d["units"] = "log2(CPM + 1)"
            elif any(t in v for t in ("tpm", "fpkm", "rpkm", "cpm")) and np.nanmin(x) >= 0:
                x = np.log2(x + 1)
                d["transformed"] = True
                d["units"] = "log2(source + 1)"
            if d["transformed"]:
                np.save(D / (k + ".npy"), x)
        ma = np.nanmean(x, axis=1, dtype="d")
        st = np.nanstd(x, axis=1, ddof=1, dtype="d")
        nn = np.isfinite(x).sum(1)
        observed = np.isfinite(x).sum(0)
        valid = np.flatnonzero(observed >= min(max(3, 0.30 * len(x)), len(x)))
        sel = np.flatnonzero((nn >= max(0.8 * len(valid), 2)) & np.isfinite(st) & (st > 1e-7))
        sel = sel[np.argsort(st[sel])[::-1]]
        top = sel[:2000]
        for j, s in enumerate(d["samples"]):
            s["observed"] = int(observed[j])
        d["pcs"] = []
        d["pca_features"] = int(len(top))
        d["pca_columns"] = int(len(valid))
        if len(top) > 2 and len(valid) >= 3:
            a = (x[top][:, valid] - ma[top, None]) / st[top, None]
            a[~np.isfinite(a)] = 0
            g = a.T @ a
            vals, basis = linalg.eigh(
                g, subset_by_index=[max(0, len(valid) - 10), len(valid) - 1], check_finite=False
            )
            val = vals[::-1]
            idx = val > 1e-9
            val = val[idx]
            basis = basis[:, ::-1][:, idx]
            load = a @ basis / np.sqrt(val[None, :])
            sign = np.sign(load[np.argmax(abs(load), axis=0), np.arange(len(val))])
            load *= sign
            coords = basis * np.sqrt(val) * sign
            d["pcs"] = (100 * val / np.trace(g)).tolist()
            np.savez(D / (k + ".pca.npz"), rows=top, loading=load.astype("f4"))
            for j, xy in zip(valid, coords):
                d["samples"][j]["pc"] = np.round(xy, 6).tolist()
        d["scores"], scores = score(x, ids, genes)
        np.save(D / (k + ".score.npy"), scores)
        np.save(D / (k + ".stat.npy"), np.column_stack((ma, st, nn)))
        d["variable"] = [ids[j] for j in sel[:30]]
        d["example"] = [
            g for g in ("S100A8", "CXCL8", "LYZ", "STAT1", "B2M", "GAPDH", "ACTB") if g in genes
        ]
        d["example"] = list(dict.fromkeys(d["example"] + [ids[j] for j in sel[:6]] + ids[:3]))[:7]
        d["fields"] = {
            field: sorted(set(r[field] for r in d["samples"] if r.get(field)))
            for field in d["comparisons"]
            + ["group", "tissue", "treatment", "response", "visit", "sex"]
        }
        d["fields"] = {k: v for k, v in d["fields"].items() if v}
        d["extra"] = []
        # Descriptive checks on observed deposited labels. Disease-site tests stay within tissue.
        if k not in models:
            for fld, h, l in [
                ("group", "case", "healthy_label"),
                ("group", "affected_site", "reference_site"),
                ("response", "responder", "non_responder"),
            ]:
                for tissue in d["fields"].get("tissue", []):
                    local = [
                        s
                        if s.get("tissue") == tissue
                        and (fld != "group" or s.get("visit") in ("baseline", "pre", None))
                        else {}
                        for s in d["samples"]
                    ]
                    try:
                        a, b, pair = validgroups(
                            [{fld: r.get(fld), "donor": r.get("donor")} for r in local], fld, h, l
                        )
                    except ValueError:
                        continue
                    if fld == "group" and h == "affected_site" and not pair:
                        continue
                    if fld == "response" and any(
                        local[t].get("visit") not in ("baseline", "pre") for t in a + b
                    ):
                        continue
                    m = diff(x, a, b, pair)
                    if not len(m):
                        continue
                    key = k + "c" + str(len(d["extra"]))
                    np.save(D / (key + ".de.npy"), m)
                    np.save(
                        W / "tests" / (key + ".npy"),
                        enrich([genes[int(j)] for j in m[:, 0]], m[:, 1], m[:, 4], m[:, 5]),
                    )
                    d["extra"].append(
                        dict(
                            key=key,
                            name=h.replace("_", " ")
                            + " vs "
                            + l.replace("_", " ")
                            + " · "
                            + tissue,
                            case=len(a),
                            ref=len(b),
                            unit="pair" if pair else "sample",
                            method="Exploratory "
                            + ("paired t test" if pair else "Welch t test")
                            + " on linked labels within one tissue",
                            rows=len(m),
                        )
                    )
        (D / (k + ".json")).write_text(json.dumps(d, allow_nan=False))
        return k, n, len(d["scores"]), len(d["extra"])
    except Exception:
        return k, traceback.format_exc()[-540:].replace("\n", " ")


if __name__ == "__main__":
    gather()
    keys = [p.stem for p in S.glob("*.json")] + [
        k for k in models if any(k in r["tables"] for r in reg.values())
    ]
    keys.sort(
        key=lambda k: -(
            (S / (k + ".npy")).stat().st_size
            if k not in models
            else (B / (k + ".npy")).stat().st_size
        )
    )
    print("begin", len(keys), time.asctime(), flush=True)
    with mp.get_context("fork").Pool(int(sys.argv[1]), maxtasksperchild=40) as pool:
        for t in pool.imap_unordered(run, keys):
            print(*t, sep="\t", flush=True)
    print("done", time.asctime())
