from common import *

tr = {r["project"]: r for r in read(old / "genetics/trait.tsv")}
target = {z["project"] for z in read("rescan_targets.tsv")}
co = {z["gene"]: z for z in read("coordinates.tsv")}
oldgenes = {z["Symbol"] for z in read(old / "genetics/coordinates.tsv")}
legacy = list(read(old / "genetics/gwas.tsv.gz"))
legacy_ix = {(r["project"], r["gene"]): r for r in legacy}
assert len(legacy_ix) == len(legacy)


def num(x):
    try:
        return float(x)
    except ValueError:
        return None


def sign(beta, od):
    if num(beta) is not None:
        return int(float(beta) > 0) - int(float(beta) < 0)
    if num(od) is not None and float(od) > 0:
        return int(float(od) > 1) - int(float(od) < 1)
    return None


out = []
stat = []
complete = set()
for k, s in sorted(tr.items()):
    if k not in target:
        continue
    f = work / "scans" / k
    if not f.exists():
        print("missing", k, flush=True)
        if "--partial" in sys.argv:
            continue
        raise ValueError(k)
    complete.add(k)
    seen = set()
    prior = 0
    dual = 0
    pos = 0
    with f.open() as src:
        tot, valid = src.readline().strip().split("\t")
        assert tot == s["rows"] and valid == s["coordinates"]
        for r in csv.reader(src, delimiter="\t"):
            g, c, a, rs, n, h, p, ea, oa, b, od = r
            assert (
                c == co[g]["chr"]
                and int(co[g]["start"]) - 25000 <= int(a) <= int(co[g]["stop"]) + 25000
            )
            assert (int(h) > 0) == (float(p) < 5e-8) and g not in seen
            seen.add(g)
            if g in oldgenes:
                z = legacy_ix[k, g]
                prior += 1
                assert all(
                    z[u] == v
                    for u, v in zip(
                        ("chrom", "position", "variant", "n_variant_rows", "rows_below_5e8"),
                        (c, a, rs, n, h),
                    )
                ) and math.isclose(float(p), float(z["p_min"]), rel_tol=1e-12)
            code = "rescan_both" if g in oldgenes else "rescan"
            out.append(
                [
                    g,
                    k,
                    s["disease_id"],
                    s["trait"],
                    c,
                    a,
                    rs,
                    p,
                    n,
                    h,
                    ea,
                    oa,
                    b,
                    od,
                    sign(b, od),
                    code,
                    s["file_id"],
                ]
            )
            if g in gp:
                dual += 1
                pos += int(float(p) < 5e-8)
    assert prior == int(s["windows"])
    stat.append([k, s["disease_id"], s["trait"], s["file_id"], tot, valid, prior, dual, pos])
for z in legacy:
    k = z["project"]
    if k in complete:
        continue
    s = tr[k]
    out.append(
        [
            z["gene"],
            k,
            s["disease_id"],
            s["trait"],
            z["chrom"],
            z["position"],
            z["variant"],
            z["p_min"],
            z["n_variant_rows"],
            z["rows_below_5e8"],
            "",
            "",
            "",
            "",
            None,
            "legacy",
            s["file_id"],
        ]
    )
write(
    "rescan_qc.tsv",
    "project disease_id trait file_id n_all n_valid_position previous_windows_checked target_windows target_hits",
    stat,
)
out.sort(key=lambda r: (r[0], float(r[7]), r[1]))
write(
    "gwas.tsv.gz",
    "gene project disease_id trait chr position variant p_min n_variant_rows rows_below_5e8 effect_allele other_allele beta odds_ratio effect_sign source file_id",
    out,
)
print(
    len(complete),
    len(out),
    sum(r[1] in complete and r[0] in gp for r in out),
    sum(r[1] in complete and r[0] in gp and float(r[7]) < 5e-8 for r in out),
    len(set(r[0] for r in out if r[1] in complete and r[0] in gp and float(r[7]) < 5e-8)),
)
