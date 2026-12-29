from common import *
from scipy import stats


def est(a, b, pair=False):
    a = np.array(a)
    b = np.array(b)
    if pair:
        d = a - b
        n = len(d)
        delta = d.mean()
        se = d.std(ddof=1) / np.sqrt(n)
        df = n - 1
        p = np.mean(
            np.abs(np.array(list(itertools.product([-1, 1], repeat=n))) @ d / n)
            >= abs(delta) - 1e-12
        )
    else:
        delta = a.mean() - b.mean()
        A = a.var(ddof=1) / len(a)
        B = b.var(ddof=1) / len(b)
        se = np.sqrt(A + B)
        df = (A + B) ** 2 / (A * A / (len(a) - 1) + B * B / (len(b) - 1)) if se > 0 else 1
        pool = np.r_[a, b]
        p = stats.ttest_ind(a, b, equal_var=False).pvalue if se > 0 else 1.0
        if len(pool) <= 10:
            sim = np.array(
                [pool[list(z)].sum() for z in itertools.combinations(range(len(pool)), len(a))]
            )
            p = np.mean(abs(sim / len(a) - (sum(pool) - sim) / len(b)) >= abs(delta) - 1e-12)
    h = stats.t.ppf(0.975, df) * se
    return delta, se, delta - h, delta + h, p


def bygroup(data):
    for k, seq in itertools.groupby(sorted(data, key=lambda x: x[0]), lambda x: x[0]):
        yield k, list(seq)


def main():
    d = read("if_specimen.tsv")
    results = []
    for code, c, t, dxid, site in [
        ("314158", "LS", "NL", "06.01", "skin"),
        ("283625", "Failure", "Non_failure", "02.02", "colon"),
        ("234713", "CD", "HC", "02.01", "colon"),
        ("234713", "UC", "HC", "02.02", "colon"),
    ]:
        p = "GEO/GSE" + code
        pair = c == "LS"
        sub = lambda g: sorted(
            (r for r in d if r["project"] == p and r["group"] == g), key=lambda r: r["unit"]
        )
        a, b = sub(c), sub(t)
        if pair:
            assert [r["unit"] for r in a] == [r["unit"] for r in b]
        mark = a[0]["marker"]
        z = []
        for feat in list(d[0])[7:]:
            scale = (
                "delta_mean_log2_intensity"
                if feat in ("CD45", "partner", "PanCK")
                else "delta_rho"
                if feat.startswith("rho")
                else "delta_neighbor_log2_contrast"
            )
            at = lambda seq: [float(x[feat]) for x in seq]
            sig = est(at(a), at(b), pair)
            id0 = feat.replace("partner", mark)
            unit = "subject_pair" if pair else "patient" if code == "283625" else "specimen"
            z.append(
                [
                    "PTPRC" if feat == "CD45" else "CD68" if id0 == "CD68" else "",
                    id0,
                    "spatial_IF",
                    p,
                    dxid,
                    dx[dxid],
                    site,
                    "GSE" + code + "_IF_" + c + "_vs_" + t,
                    unit,
                    len(a),
                    0 if pair else len(b),
                    *sig,
                    None,
                    scale,
                    "exploratory_fluorescence",
                    a[0]["file_id"],
                ]
            )
        for r, q in zip(z, stats.false_discovery_control([r[15] for r in z])):
            r[16] = q
        results.extend(z)
    write("if_effects.tsv", fields, results)
    comp = []
    d = read("renal_composition.tsv")
    for r in d:
        assert sum(int(r[k]) for k in list(r)[5:]) == int(r["denominator"])
    for z in ("All", "Glomerular", "Periglomerular", "Other"):
        for c, code in [("GBM", "07.03"), ("ANCA", "01.12"), ("SLE", "07.02")]:

            def mat(g):
                return np.array(
                    [
                        [100 * int(r[k]) / int(r["denominator"]) for k in list(r)[5:]]
                        for r in d
                        if r["group"] == g and r["region"] == z and int(r["denominator"]) >= 50
                    ]
                )

            a = mat(c)
            b = mat("Cntrl")
            if min(len(a), len(b)) < 3:
                continue
            out = []
            for k, x, y in zip(list(d[0])[5:], a.T, b.T):
                if (x.sum() + y.sum()) == 0:
                    continue
                delta = x.mean() - y.mean()
                t = stats.ttest_ind(x, y, equal_var=False)
                ci = t.confidence_interval()
                if np.isfinite(t.pvalue):
                    out.append(
                        [
                            code,
                            c,
                            z,
                            k,
                            len(a),
                            len(b),
                            x.mean(),
                            y.mean(),
                            delta,
                            ci.low,
                            ci.high,
                            t.pvalue,
                        ]
                    )
            comp.extend(
                [*item, q]
                for item, q in zip(out, stats.false_discovery_control([r[-1] for r in out]))
            )
    write(
        "renal_composition_effects.tsv",
        "disease_id case region type n1 n0 mean_case_pct mean_ctrl_pct delta_pp lo hi p fdr",
        comp,
    )


if __name__ == "__main__":
    main()
