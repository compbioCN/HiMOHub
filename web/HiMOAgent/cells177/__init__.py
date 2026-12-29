"""Bounded, project-wise, per-profile co-detection in verified tissues."""

from functools import lru_cache, wraps
import numpy as np


def sites(engine):
    import engine81

    return {
        name: dict(engine._index.get(name, ()))
        for name in engine81.SITES
        if engine._index.get(name)
    }


def install(b, engine):
    import within172
    from engine81 import service42, _codes

    if hasattr(b, "_cells177"):
        return
    labels = sites(engine)
    original = b.partners
    if len(b.S) != 260 or sum(t["n"] for t in b.S) != 23031807:
        raise ValueError("Named atlas required")

    def selection(i, site, lin):
        study = engine._studies[i]
        n = study["n"]
        if lin and lin not in b.S[i]["lineage"]:
            raise ValueError("Population missing in study")
        if site not in labels:
            raise ValueError("Unknown tissue filter")
        if i not in labels[site]:
            return None
        ix = labels[site][i]
        with np.load(b.sc.path(i) / "layout.npz", allow_pickle=False) as f:
            if study["basis"] == "SingleCell.tissue":
                tissue = _codes(f["tissue"], study["counts"], n)
            elif study["basis"] == "ClinicalGroups.r_site":
                with np.load(service42.OUT / f"{i}.npz", allow_pickle=False) as g:
                    code = _codes(
                        g["r_site"], [0] + service42.registry[i]["fields"]["r_site"]["totals"], n
                    )
                    tissue = _codes(study["remap"][code], study["counts"], n)
            else:
                raise ValueError("Study annotation changed")
            mask = np.isin(tissue, ix)
            if lin:
                field = study["fields"]["lineage"]
                group = _codes(f["lineage"], [r["n"] for r in field], n)
                j = b.S[i]["lineage"].index(lin)
                if field[j]["label"] != lin:
                    raise ValueError("Study population order changed")
                mask &= group == j
        return mask, tuple(study["labels"][j] for j in ix), study["basis"]

    @lru_cache(maxsize=1024)
    def compute(i, x, y, lin, site):
        part = selection(i, site, lin)
        if part is None:
            return (0,) * 6 + (None, (), "")
        mask, names, basis = part
        total = int(mask.sum())
        if not total:
            return (0,) * 6 + (None, names, basis)
        values = b.sc.values(i, [x, y])
        data = within172._statistics(values, b.sc._UNITS[i], mask)
        return (total,) + data + (names, basis)

    @wraps(original)
    def partners(d):
        site = d.get("tissue177", "")
        if not site:
            return original(d)
        i = int(d["id"])
        if not 0 <= i < len(b.S):
            raise ValueError("Unknown study")
        pair = b.parse(d)
        if str(d.get("pair172", "")) != "1" or len(pair) != 2:
            raise ValueError("Select two different genes for tissue analysis")
        x, y = pair
        lin = d.get("lineage", "")
        with b._partner_lock:
            total, m, n, nx, ny, both, r, names, basis = compute(i, x, y, lin, site)
        reason = (
            within172._explain(b.sym[x], b.sym[y], n, nx, ny, r)
            if total
            else "No profiles in selected tissue and cell type"
        )
        info = dict(measured=n, positive_x=nx, positive_y=ny, both=both, reason=reason)
        return dict(
            id=i,
            eligible=None,
            measured=m,
            paired172=info,
            rows=[] if r is None else [dict(gene=b.sym[y], r=r, measured=n, both=both)],
            scope177=dict(tissue=site, labels=list(names), profiles=total, annotation=basis),
        )

    b.partners = partners
    b._cells177 = compute
    b._sites177 = {name: tuple(m) for name, m in labels.items()}
