"""Serve donor abundance and count-based expression across canonical cell identities."""

from pathlib import Path
import json, re
import numpy as np

D = Path(__file__).resolve().parent


def read(name):
    return json.loads((D / name).read_bytes())


def install():
    from differential import service as de
    import version15
    import browse30 as b

    if getattr(de, "installed67", False):
        return
    current = de.getdata()
    grouped = read("catalog.json")
    refs = set(read("refit_keys.json"))
    idx = {str(s["id"]): s["idx"] for s in b.S}
    entries = {}
    for k, p in current["projects"].items():
        after = grouped["projects"][k]
        assert p["project"] == after["project"]
        cc = {c["key"]: c for c in after["contrasts"]}
        assert len(cc) == len(p["contrasts"])
        for c in p["contrasts"]:
            u = cc[c["key"]]
            c.update({field: u[field] for field in ["models", "prop_n", "prop_hits"]})
            meta = {
                v: c[v]
                for v in ["title", "case", "ref", "tissue", "mode", "source", "tier", "paired"]
            }
            if meta["tier"] == "Step 9":
                meta["tier"] = "Primary"
            for m in c["models"]:
                entries[m["key"]] = dict(project=p["project"], idx=idx[k], **meta, **m)
        p.update({field: after[field] for field in ["models", "genes", "proportions"]})
    current["abundance"] = grouped["abundance"]
    current["status"].update(grouped["status"])
    b.C["de"] = current["status"]
    keys = read("keys.json")
    assert set(keys) == set(entries) and refs <= set(entries)
    assert all((D / "tests" / (k + ".de.tsv.gz")).is_file() for k in refs)
    records = [entries[k] for k in keys]
    genes = read("genes.json")
    offsets, ix, val = [
        np.load(D / (k + ".npy"), mmap_mode="r") for k in ("offset", "index", "values")
    ]
    assert offsets[-1] == len(ix) == len(val) == current["status"]["gene_tests"]
    previous = de.getmodel

    def resolve(q, p):
        c, m, f = previous(q, p)
        if m["key"] in refs:
            f = D / "tests" / (m["key"] + ".de.tsv.gz")
        return c, m, f

    def effects(q):
        symbol = q.strip().upper()
        if not re.fullmatch(r"[\w.-]{1,60}", symbol, re.ASCII):
            raise ValueError("Enter one gene symbol")
        if symbol not in genes:
            return dict(gene=symbol, rows=[])
        j = genes[symbol]
        a, b = offsets[j : j + 2]
        rows = [
            records[k] | dict(zip(("effect", "lo", "hi", "p", "q"), v.tolist()))
            for k, v in zip(ix[a:b], val[a:b])
        ]
        rows.sort(key=lambda r: (r["q"], r["p"]))
        return dict(gene=symbol, rows=rows)

    version15.model_index = lambda: (genes, records, offsets, ix, val)
    version15.effects = effects
    version15.volcano.cache_clear()
    de.getmodel = resolve
    de.getdata = lambda: current
    de.installed67 = True
