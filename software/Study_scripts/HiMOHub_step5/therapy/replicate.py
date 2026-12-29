from stats import *

# Restrict to sources outside the 104-gene selection and tissue-matched independent reference panels.
# Choose one late active comparison per source using the largest n at the last visit.
protocol = {
    "PsO_skin": ("A300 B118", "A21 B124 A1109"),
    "RA_synovium": ("A37 A77", "A12 A890 A893"),
    "AD_skin": ("A302 B116 B117", "B97 B101"),
    "SSc_skin": ("A80 A939", "A834 B52"),
}


def val(k, f, sg, method):
    if method == "rank" or f in program_names:
        if f in program_names:
            r = lookup.get((k, f))
        elif f in raw[k][0]:
            v, _, i, j = raw[k]
            r = test(v[f][i] - v[f][j]) if members[k][0]["pair"] else test(v[f][i], v[f][j])
        else:
            r = None
    else:
        r = original.get((k, f))
    if not r or r["p"] == "":
        return None
    return float(r["p"]) if float(r["effect"]) * sg > 0 else 1.0


def pc(u):
    if len(u) < 2:
        return 1.0
    return min(1, (len(u) - 1) * sorted(1.0 if x is None else x for x in u)[1])


def compute(method="old", change=False):
    rows = []
    for site, (refs, tx) in protocol.items():
        refs = refs.split()
        tx = tx.split()
        if change and site == "PsO_skin":
            tx[0] = "A20"
        if change and site == "RA_synovium":
            tx[0] = "A13"
        if change and site == "AD_skin":
            tx[1] = "B103"
        assert len({blocks[k] for k in refs + tx}) == len(refs + tx)
        assert all(blocks[k] not in disco for k in tx)
        for f in features:
            alts = []
            for sg in [candidates[f]] if f in genes else [1, -1]:
                rv = [val(k, f, sg, method) for k in refs]
                tt = [val(k, f, -sg, method) for k in tx]
                alts.append((max(pc(rv), pc(tt)), sg, rv, tt))
            p, sg, rv, tt = min(alts, key=lambda r: r[0])
            mult = len(alts)
            leave = [min(1, mult * max(pc(rv), pc(tt[:i] + tt[i + 1 :]))) for i in range(len(tx))]
            reported = [k for k, t in zip(tx, tt) if t is not None and t < 0.05]
            rows.append(
                dict(
                    site=site,
                    type="program" if f in program_names else "gene",
                    feature=f,
                    reference="|".join(refs),
                    active="|".join(tx),
                    ref_dir=sg if p < 1 else "",
                    ref_count=sum(x is not None for x in rv),
                    active_count=sum(x is not None for x in tt),
                    active_nominal="|".join(reported),
                    ref_pc=pc(rv),
                    active_pc=pc(tt),
                    p=min(1, mult * p),
                    worst_loo_p=max(leave) if len(tx) >= 3 else "",
                )
            )
    for typ in ["program", "gene"]:
        q = [r for r in rows if r["type"] == typ]
        adj(q)
        adj(q, "worst_loo_p", "worst_loo_q")
    return rows


if __name__ == "__main__":
    rows = compute()
    rk = compute(method="rank")
    alt = compute(change=True)
    for r, s, z in zip(rows, rk, alt):
        r.update(
            rank_q=s["q"],
            alt_q=z["q"],
            alt_active=z["active"],
            rank_alt_pass=int(
                r["q"] < 0.05
                and s["q"] < 0.05
                and z["q"] < 0.05
                and r["ref_dir"] == s["ref_dir"] == z["ref_dir"]
            ),
        )
    out("replication.tsv", rows)
    print(
        [
            (r["site"], r["feature"], r["ref_dir"], r["q"], r["worst_loo_q"])
            for r in rows
            if r["type"] == "program" and r["q"] < 0.05
        ]
    )
    for area in protocol:
        q = [r for r in rows if r["site"] == area and r["type"] == "gene" and r["q"] < 0.05]
        print(
            area,
            len(q),
            sum(r["rank_alt_pass"] for r in q),
            sum(r["worst_loo_q"] != "" and r["worst_loo_q"] < 0.05 for r in q),
        )
