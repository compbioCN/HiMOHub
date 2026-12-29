from pathlib import Path
import json, hashlib

ROOT = Path(__file__).resolve().parent


def patch(index):
    data = json.loads((ROOT / "reviewed.json").read_text())
    for k, v in data.items():
        r = index[k]
        assert (v["idx"], v["n"]) == (r["idx"], r["n"])
        assert v.get("source") and len(v.get("donors") or [0] * r["n"]) == r["n"]
        for f, arms in v["fields"].items():
            ids = [i for arm in arms.values() for i in arm]
            assert (
                len(arms) >= 2 and min(ids) > 0 and max(ids) <= r["n"] and len(ids) == len(set(ids))
            )
        r.update(v)
    return data


def install(cached):
    import contrasts

    if hasattr(cached, "more47"):
        return
    svc = cached.svc
    extra = patch(svc.INDEX)
    import numpy as np

    sal = "1803_main"
    meth = "1842_s6876903bc"
    byid = {id(svc.INDEX[k]): k for k in extra}
    orig_design = svc.design

    def validated(r, d):
        k = byid.get(id(r))
        if k in (meth, sal):
            if d.get("field") == svc.MANUAL:
                chosen = set(svc.columns(d["a"], r["n"]) + svc.columns(d["b"], r["n"]))
            else:
                groups = r["fields"].get(d.get("field"), {})
                chosen = set(groups.get(d.get("a"), []) + groups.get(d.get("b"), []))
            if k == meth and chosen and min(chosen) <= 35 < max(chosen):
                raise ValueError(
                    "Select one methylation scale. GenomeStudio uses samples 1–35 and BMIQ uses samples 36–100."
                )
            if k == sal and not any(
                chosen <= set().union(*groups.values()) for groups in r["fields"].values()
            ):
                raise ValueError("Select matched saliva samples from one assay pool.")
        return orig_design(r, d)

    svc.design = validated
    orig_open = svc.open_matrix

    def open47(k, r):
        x, feat, gene, scale = orig_open(k, r)
        if k == sal:
            assert x.shape == (380, 145)
            h, l = x[::2], x[1::2]
            z = np.full(x.shape, np.nan, dtype=float)
            good = np.isfinite(h) & np.isfinite(l) & (l > 0) & (h > 0)
            z[1::2][good] = np.log2(l[good].astype(float)) - np.log2(h[good].astype(float))
            return z, feat, gene, "log2(light/heavy)"
        return x, feat, gene, scale

    svc.open_matrix = open47
    normal_folder = cached.folder

    def folder(k, f, a, b):
        if k not in extra:
            return normal_folder(k, f, a, b)
        data = json.dumps([k, f, a, b, extra[k]], separators=(",", ":"))
        return ROOT / "cache" / hashlib.sha256(data.encode()).hexdigest()[:24]

    cached.folder = contrasts.folder = folder
    previous = cached.run

    def run(d, download):
        v = previous(d, download)
        if not download and d.get("key") in extra and d.get("view", "groups") == "groups":
            ctx = dict(extra[d["key"]].get("context", {}))
            if d["key"] == sal:
                ctx[svc.MANUAL] = (
                    "Choose one pool. Ratios use paired peptide signals on even-numbered light rows."
                )
            if d["key"] == meth:
                ctx[svc.MANUAL] = "GenomeStudio 1–35 or BMIQ 36–100. Compare within one scale."
            return {**v, "context": ctx}
        if (
            not download
            and d.get("key") in extra
            and d.get("view") == "compare"
            and v.get("summary")
        ):
            key = d["key"]
            units = {"1803_main": "specimens", "1787_scce5faab1": "samples"}
            unit = units.get(
                key, "libraries" if key.startswith(("2160_", "1837_", "1838_")) else None
            )
            if unit:
                v["summary"]["unit"] = unit
        return v

    cached.run = run
    cached.more47 = extra
