"""Apply an explicit, audited study-group restriction before checking co-detection."""

from functools import lru_cache, wraps
from pathlib import Path
import numpy as np
import case181


def install(b, engine):
    import within172, cells177
    from engine81 import service42, _codes

    if getattr(b, "_strata181", None):
        return
    case181.validate(b, deep=True)
    labels = cells177.sites(engine)
    providers = {"case": case181}
    b._strata181 = providers
    old = b.partners

    def restrict(i, site, lin, mask):
        study = engine._studies[i]
        n = study["n"]
        if len(mask) != n:
            raise ValueError("Profile order changed")
        names = ()
        basis = ""
        if not (site or lin):
            return mask, names, basis
        with np.load(b.sc.path(i) / "layout.npz", allow_pickle=False) as f:
            if site:
                basis = study["basis"]
                ix = labels[site].get(i, ())
                if not ix:
                    return np.zeros_like(mask), (), basis
                names = tuple(study["labels"][j] for j in ix)
                if basis == "SingleCell.tissue":
                    tissue = _codes(f["tissue"], study["counts"], n)
                elif basis == "ClinicalGroups.r_site":
                    with np.load(service42.OUT / f"{i}.npz", allow_pickle=False) as g:
                        code = _codes(
                            g["r_site"],
                            [0] + service42.registry[i]["fields"]["r_site"]["totals"],
                            n,
                        )
                        tissue = _codes(study["remap"][code], study["counts"], n)
                else:
                    raise ValueError("Study annotation changed")
                mask &= np.isin(tissue, ix)
            if lin:
                field = study["fields"]["lineage"]
                group = _codes(f["lineage"], [r["n"] for r in field], n)
                j = b.S[i]["lineage"].index(lin)
                if field[j]["label"] != lin:
                    raise ValueError("Study population order changed")
                mask &= group == j
        return mask, names, basis

    @lru_cache(maxsize=2048)
    def compute(i, x, y, lin, site, group, dx):
        provider = providers[group]
        mask, names, basis = restrict(i, site, lin, provider.mask(i, dx))
        total = int(mask.sum())
        values = (
            within172._statistics(b.sc.values(i, [x, y]), b.sc._UNITS[i], mask)
            if total
            else (0, 0, 0, 0, 0, None)
        )
        return (total, names, basis) + values

    @wraps(old)
    def partners(d):
        group = d.get("group181", "")
        if not group:
            return old(d)
        if group not in providers:
            raise ValueError("Invalid study group")
        dx = d.get("dx", "")
        i = int(d["id"])
        meta = providers[group].coverage(i, dx)
        if not meta["registered"]:
            raise ValueError("Project outside disease selection")
        lin = d.get("lineage", "")
        site = d.get("tissue177", "")
        if lin and lin not in b.S[i]["lineage"]:
            raise ValueError("Unknown cell class")
        if site and site not in labels:
            raise ValueError("Unknown tissue")
        pair = b.parse(d)
        if len(pair) != 2 or len(set(pair)) != 2 or str(d.get("pair172", "")) != "1":
            raise ValueError("Specify two different genes for grouped analysis")
        x, y = pair
        with b._partner_lock:
            total, names, basis, m, n, nx, ny, both, r = compute(i, x, y, lin, site, group, dx)
        reason = (
            within172._explain(b.sym[x], b.sym[y], n, nx, ny, r)
            if total
            else (
                "No verified profiles in this study group"
                if not meta["matched"]
                else "No profiles matching all filters"
            )
        )
        return dict(
            id=i,
            eligible=None,
            measured=m,
            paired172=dict(measured=n, positive_x=nx, positive_y=ny, both=both, reason=reason),
            rows=[] if r is None else [dict(gene=b.sym[y], r=r, measured=n, both=both)],
            scope177=dict(tissue=site, labels=list(names), annotation=basis, profiles=total),
            group181=dict(
                group=group,
                dx=dx,
                project_profiles=meta["matched"],
                basis=meta["basis"],
                status=meta["status"],
            ),
        )

    b.partners = partners
