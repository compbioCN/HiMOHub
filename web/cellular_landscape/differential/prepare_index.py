"""Build an atomic, data-only project index. Identity labels come from multi-omics."""

from design import *
import csv


def rows(f):
    with open(f, encoding="utf8") as h:
        reader = csv.DictReader(h, delimiter="\t")
        if Path(f).name in {"primary.tsv", "primary_de.tsv", "new.tsv"}:
            reader.fieldnames = [
                "is_discovery" if k.startswith("step") and k[4:].isdecimal() else k
                for k in reader.fieldnames
            ]
        return list(reader)


def obj(f, items):
    name = D / f
    tmp = name.with_suffix(".tmp")
    tmp.write_text(json.dumps(items, allow_nan=False, ensure_ascii=False, separators=(",", ":")))
    tmp.replace(name)


def make():
    projects = {}
    for row in rows("screen.tsv"):
        idx = int(row["id"])
        projects[idx] = {k: (v if k in ["project", "reason"] else int(v)) for k, v in row.items()}
        projects[idx].update(status="unavailable", contrasts=[])
    contrasts = {}
    models = []
    final = Path("extra_de.tsv").exists()
    for r in rows("primary.tsv") + rows("new.tsv"):
        if int(r["id"]) == 259 and r["key"].startswith("x"):
            continue
        i = int(r["id"])
        cp = r["key"]
        case, ref = r["case"], r["ref"]
        tissue = r["site"] or r["tissue"]
        mode = r["mode"]
        tech = "snRNA" if mode == "nucleus" else "scRNA"
        k = int(r["n_case"])
        j = int(r["n_ref"])
        paired = r["paired"] == "True"
        is_discovery = r["is_discovery"] == "True"
        status = "Primary" if is_discovery else "Exploratory"
        c = dict(
            key=cp,
            id=i,
            title=f"{tissue} · {tech} · {case} vs {ref}",
            case=case,
            ref=ref,
            tissue=tissue,
            mode=mode,
            n_case=k,
            n_ref=j,
            n_donors=k if paired else k + j,
            paired=paired,
            profiles=int(r["profiles"]),
            source=r["block"],
            tier=status,
            evidence="Primary donor comparison" if is_discovery and r["evidence"].startswith("Step ") else r["evidence"],
            small=min(k, j) < 5,
            models=[],
            prop_n=0,
            prop_hits=0,
        )
        contrasts[cp] = c
    abund = {}
    for r in rows("abundance.tsv"):
        cp = r["cid"]
        k = r["cluster"]
        if cp not in contrasts:
            continue
        q, lo, hi, p, ef, case, ref = (
            float(r[v]) for v in ("q", "lo", "hi", "p", "effect", "case_mean", "ref_mean")
        )
        assert 0 <= p <= q + 1e-8 and q <= 1.0000001 and ef >= lo - 1e-6 and ef <= hi + 1e-6
        denom = "All named profiles" if level(k) == "class" else lineages[clust.at[k, "lineage"]]
        a = dict(
            cluster=k,
            label=label(k),
            level=level(k),
            n_case=int(r["n_case"]),
            n_ref=int(r["n_ref"]),
            case_mean=case,
            ref_mean=ref,
            effect=ef,
            lo=lo,
            hi=hi,
            p=p,
            q=q,
            denominator=denom,
            method=r["method"],
            small=min(int(r["n_case"]), int(r["n_ref"])) < 5,
        )
        abund.setdefault(cp, []).append(a)
        contrasts[cp]["prop_n"] += 1
        contrasts[cp]["prop_hits"] += int(q < 0.05)
    extra = []
    if final:
        extra = rows("extra_de.tsv")
    else:
        for f in (D / "tests").glob("*.summary.tsv"):
            tab = rows(f)
            if not tab:
                continue
            z = tab[0]
            cid, k = z["key"].rsplit("__", 1)
            if cid not in contrasts:
                continue
            don = rows(D / "matrices" / cid / (k + ".donors"))
            n1 = sum(int(rec["group"]) for rec in don)
            m = pd.read_table(D / "matrices" / cid / "strata.tsv")
            z.update(
                cid=cid,
                cluster=k,
                n_case=n1,
                n_ref=len(don) - n1,
                profiles=int(m[m.row.isin([int(rr["row"]) for rr in don])].n.sum()),
            )
            extra.append(z)
    for q in rows("primary_de.tsv") + extra:
        k = q["cluster"]
        cid = q["cid"]
        key = q["key"]
        hits = int(q["hits"])
        n = int(q["genes"])
        if not n or cid not in contrasts:
            continue
        is_discovery = q.get("is_discovery") == "True"
        path = (G / "models" if is_discovery else D / "tests") / (key + ".de.tsv.gz")
        assert path.is_file() and 0 <= hits <= n
        c = contrasts[cid]
        k1 = int(q["n_case"])
        k2 = int(q["n_ref"])
        assert k1 <= c["n_case"] and k2 <= c["n_ref"] and (not c["paired"] or k1 == k2)
        z = dict(
            key=key,
            cluster=k,
            label=label(k),
            level=level(k),
            n_case=k1,
            n_ref=k2,
            n_donors=k1 if c["paired"] else k1 + k2,
            genes=n,
            hits=hits,
            profiles=int(q["profiles"]),
            small=min(k1, k2) < 5,
            adjustment=q.get("covariates") or ("Paired donor" if c["paired"] else "Unadjusted"),
        )
        models.append(dict(id=c["id"], contrast=cid, **z))
        c["models"].append(z)
    for cp, c in contrasts.items():
        c["models"].sort(
            key=lambda u: (
                {"all": 0, "class": 1, "subtype": 2}[u["level"]],
                -u["n_donors"],
                u["label"],
            )
        )
        if not (c["models"] or c["prop_n"]):
            continue
        if c["id"] == 10 and c["tissue"] == "blood":
            c["evidence"] = "Inflammation category assigned at donor level in Crohn disease."
        p = projects[c["id"]]
        p["contrasts"].append(c)
        p["status"] = "available"
        p["reason"] = ""
    for p in projects.values():
        cls = p["contrasts"]
        p["models"] = sum(len(c["models"]) for c in cls)
        p["proportions"] = sum(c["prop_n"] for c in cls)
        p["genes"] = sum(m["genes"] for c in cls for m in c["models"])
        if p["id"] == 255 and not cls:
            p["reason"] = (
                "The 266 named nuclei from 7 donors do not meet donor-level profile and count thresholds."
            )
        if p["id"] == 0 and not cls:
            p["reason"] = "At most two independent control donors per colon segment."
        if p["id"] == 18:
            p["note"] = (
                "IBDverse also contributes to other projects. Cohorts with a shared source are not independent."
            )
    mc = pd.DataFrame(models)
    meta = [
        {k: v for k, v in t.items() if k != "contrasts"} | {"comparisons": len(t["contrasts"])}
        for t in projects.values()
    ]
    write(pd.DataFrame(meta), D / "status.tsv")
    write(mc, D / "models.tsv")
    cc = [
        {k: v for k, v in c.items() if k != "models"} | {"models": len(c["models"])}
        for p in projects.values()
        for c in p["contrasts"]
    ]
    write(pd.DataFrame(cc), D / "contrasts.tsv")
    write(
        pd.DataFrame([dict(contrast=cp, **z) for cp, items in abund.items() for z in items]),
        D / "proportions.tsv",
    )
    report = dict(
        total=len(projects),
        ready=sum(bool(p["contrasts"]) for p in projects.values()),
        completed=final,
        comparisons=len(cc),
        paired=sum(x["paired"] for x in cc),
        models=len(models),
        gene_tests=sum(m["genes"] for m in models),
        gene_hits=sum(m["hits"] for m in models),
        proportion_tests=sum(len(v) for v in abund.values()),
        proportion_hits=sum(c["prop_hits"] for c in cc),
        donor_projects=sum(bool(x["donors"]) for x in meta),
        ids=[i for i, p in projects.items() if p["contrasts"]],
        gene_projects=sum(p["models"] > 0 for p in projects.values()),
        proportion_projects=sum(p["proportions"] > 0 for p in projects.values()),
    )
    print(report)
    obj("catalog.json", dict(status=report, projects=projects, abundance=abund))
    obj("summary.json", report)


if __name__ == "__main__":
    make()
