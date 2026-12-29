"""Assemble clinical contrasts. Contributions on linear CP10k, patient as unit."""

from extract import *
from scipy import stats as st


def write(k, v):
    v.to_csv(O / ("Origin25_" + k + ".tsv"), sep="\t", index=False, float_format="%.10g")


def setup(c):
    y, m, tech = pd.read_pickle(Q / (c + ".pkl"))
    accession = "GSE" + c if c != "8322" else "E-MTAB-8322"

    def case(organ, title, base, end, labels, pair=True):
        z = labels.dropna().copy()
        assert z.donor.ne("").all() and (z.visit.isin([0, 1])).all()
        if pair:
            verdict = z.groupby(["donor", "site"]).visit.transform("nunique")
            z = z[verdict == 2].copy()
        else:
            assert z.groupby("donor").visit.nunique().eq(1).all()
        assert z.groupby(["donor", "visit", "site"]).visit.size().gt(0).all()
        if c == "296117":
            x = y.merge(z, on=["donor", "phase"], validate="m:1")
        else:
            x = y.merge(z, on="unit", validate="m:1")
        x = (
            x.groupby(["donor", "site", "visit", "cluster"])[genes + ["profiles"]]
            .sum(min_count=1)
            .reset_index()
        )
        assert x.groupby(["donor", "site", "visit"]).profiles.sum().min() > 0
        return [accession, organ, "Paired" if pair else "Independent", title], x, [tech, base, end]

    if c == "282122":
        obs, d = pd.read_pickle(W / "core24/private/link.pkl")
        for state in ["IN", "II", "NN"]:
            z = d[d.history == state].copy()
            labels = pd.concat(
                [
                    z[["donor", "site", k]].rename(columns={k: "unit"}).assign(visit=j)
                    for j, k in enumerate(["unit", "unit_end"])
                ]
            )
            yield case(
                "Gut",
                "IBD " + state,
                "Inflamed" if state[0] == "I" else "Noninflamed",
                "Noninflamed" if state[1] == "N" else "Inflamed",
                labels,
            )
    elif c == "296117":
        assert y.groupby("donor").drug.nunique().eq(1).all() and y.groupby(
            "drug"
        ).donor.nunique().to_dict() == {"Adalimumab": 5, "Tofacitinib": 4}
        labels = y[["donor", "phase"]].drop_duplicates().assign(site="Fluid")
        labels["visit"] = labels.phase.map({"baseline": 0, "post": 1})
        yield case("Synovial fluid", "RA fluid", "Treatment naive", "After therapy", labels)
    elif c == "8322":
        s = m["method"].map(lambda h: h["source_label"])
        assert m["method"].map(lambda h: h["donor"]).is_unique
        lab = pd.DataFrame(
            dict(
                unit=m.index,
                site="Membrane",
                donor=m["method"].map(lambda h: h["donor"]),
                visit=s.map({"normal": 0, "rheumatoid arthritis": 1}),
            )
        )
        yield case("Synovium", "RA synovium", "Control", "RA, mixed states", lab, False)
    else:
        t = m.title
        z = m.characteristics_json

        def col(k):
            return z.str.extract(k + ': (.*?)"')[0]

        def meta(d, v):
            assert not d.isna().any()
            return pd.DataFrame(dict(unit=m.index, site="One", donor=d, visit=v))

        if c == "278330":
            assert (t.str.contains("_LS") == z.str.contains("tissue type: LS")).all()
            lab = meta(t.str.split("_").str[0], t.str.contains("_post").astype(int))
            yield case("Skin", "PsO week 28", "Lesional", "Week 28", lab[t.str.contains("_LS")])
        if c == "228421":
            for day in [3, 14]:
                lab = meta(
                    t.str.split("-").str[0],
                    col("disease state").map(
                        {
                            "Baseline Lesional Psoriasis Skin": 0,
                            f"Day {day} Lesional Psoriasis Skin": 1,
                        }
                    ),
                )
                yield case("Skin", f"PsO day {day}", "Lesional", f"Day {day}", lab)
        if c == "209635":
            for arm, k in [("TOFA", "TOFA"), ("PBO", "placebo")]:
                lab = meta(col("individual"), col("time").map({arm + "-Bsl": 0, arm + "-W6": 1}))
                yield case("Skin", "SSc " + k, "Baseline", "Week 6", lab)
        if c == "302339":
            d = col("subject identity")
            # The same identifier was mistyped for COPD8 LUL. Check independent clinical fields.
            h = d.isin(["cood8", "copd8"])
            assert set(col("lab id")[h]) == {"COPD8 LLL", "COPD 8 LUL"}
            assert all(col(k)[h].nunique() == 1 for k in ["age", "Sex", "fev1", "gold", "packyear"])
            lab = meta(
                d.replace("cood8", "copd8"),
                col("subject group").map(
                    {
                        "patients with no history of COPD": 0,
                        "patients with emphysematous COPD": 1,
                        "patients with nonemphysematous COPD": 1,
                    }
                ),
            )
            assert lab.visit.notna().all()
            yield case("Lung", "COPD", "No COPD history", "COPD", lab, False)
        if c == "303481":
            assert (
                t.is_unique
                and (t.str.startswith("Control") == col("subject status").eq("control")).all()
            )
            yield case(
                "Kidney",
                "ANCA-GN",
                "Control",
                "ANCA-GN",
                meta(t, (~t.str.startswith("Control")).astype(int)),
                False,
            )


def summarize(key, x, labels):
    paired = key[2] == "Paired"
    obs = x.groupby(["visit", "donor", "site"]).profiles.sum()
    grids = [obs.loc[i] for i in [0, 1]]
    if paired:
        assert grids[0].index.equals(grids[1].index)
    cohorts.append(
        [
            *key,
            *labels,
            *[len(z) for z in grids],
            *[z.index.get_level_values(0).nunique() for z in grids],
            *[int(z.sum()) for z in grids],
        ]
    )
    x = x.join(cat[["lineage", "name"]], on="cluster")
    x["subset"] = x.name.str.split("+", regex=False).str[0]
    x["sub"] = x.subset + "+ " + x.lineage
    x = x.set_index(["visit", "donor", "site"])
    available = {a: b.split() for a, b in panels.items() if x[b.split()].notna().all().all()}
    assert "Inflammatory pool" in available
    for a, b in available.items():
        x[a] = x[b].sum(axis=1)
    terms = list(available) + panels["Inflammatory pool"].split()
    total = x.groupby(level=[0, 1, 2])[terms].sum().loc[obs.index].values
    if key[3] == "RA fluid":
        assert "Vascular adhesion" not in available
    groups = [("All", "All", x)] + [("Lineage", l, b) for l, b in x.groupby("lineage")]
    for j, b in x.groupby("sub"):
        k, l = j.split("+ ")
        if k in [
            "C1QA",
            "CXCL8",
            "IL1B",
            "IFIT1",
            "SELP",
            "IL6",
            "CXCL1",
            "IGHG1",
            "PRF1",
            "GZMB",
            "CCR6",
            "ITGAE",
        ]:
            if (
                k in genes
                and b[k]
                .gt(0)
                .groupby(level=[0, 1])
                .any()
                .groupby(level=0)
                .sum()
                .reindex([0, 1], fill_value=0)
                .min()
                >= 4
            ):
                groups.append(("Subset", j, b))
    for level, source, b in groups:
        idx = [*key, level, source]
        agg = (
            b.groupby(level=[0, 1, 2])[terms + ["profiles"]].sum().reindex(obs.index, fill_value=0)
        )
        hits = agg.profiles.to_numpy()
        frac = hits / obs.values
        ab = agg[terms].values
        ratio = np.divide(ab, total, out=np.full_like(ab, np.nan), where=total > 0) * 100
        amount = ab / obs.values[:, None]
        per = np.divide(ab, hits[:, None], out=np.full_like(ab, np.nan), where=hits[:, None] >= 20)

        def block(v, mask=None):
            v = np.atleast_2d(v)
            i0, i1 = np.split(v, [len(grids[0])])
            if paired:
                ok = np.isfinite(i0) & np.isfinite(i1)
                i0 = np.where(ok, i0, np.nan)
                i1 = np.where(ok, i1, np.nan)
            return tuple(
                pd.DataFrame(f, index=g.index).groupby(level=0).mean().values
                for f, g in zip([i0, i1], grids)
            )

        mask = hits >= 20
        if paired and (np.split(mask, 2)[0] & np.split(mask, 2)[1]).sum() < 4:
            continue
        if not paired and min(t.sum() for t in np.split(mask, [len(grids[0])])) < 4:
            continue
        # Use the same complete specimen pairs in the three decomposition terms.
        good = block(np.where(mask[:, None], frac[:, None], np.nan))
        if min(np.isfinite(l).sum() for l in good) < 4:
            continue

        def add(name, s, kind, mat, names=terms):
            for h, k in enumerate(names):
                a0 = mat[0][:, h]
                a1 = mat[1][:, h]
                u, v = [z[np.isfinite(z)] for z in (a0, a1)]
                if min(len(u), len(v)) < 4:
                    continue
                st0, st1 = u.mean(), v.mean()
                delta = st1 - st0
                if paired:
                    assert np.array_equal(np.isfinite(a0), np.isfinite(a1))
                    w = v - u
                    se = w.std(ddof=1) / np.sqrt(len(w))
                    df = len(w) - 1
                else:
                    v0, v1 = u.var(ddof=1) / len(u), v.var(ddof=1) / len(v)
                    se = np.sqrt(v0 + v1)
                    df = (
                        (v0 + v1) ** 2 / (v0 * v0 / (len(u) - 1) + v1 * v1 / (len(v) - 1))
                        if se > 0
                        else np.nan
                    )
                raw[name].append([*idx, k, kind, len(u), len(v), st0, st1, delta, se, df])

        add("changes", 0, "Contribution", block(amount))
        if level == "All":
            continue
        add("shares", 0, "Share", block(ratio))
        add("changes", 0, "Cell fraction", block(100 * frac[:, None]), ["All profiles"])
        add("changes", 0, "Per cell", block(per))
        f = np.where(mask[:, None], frac[:, None], np.nan)
        if paired:
            f0, f1 = np.split(f, 2)
            r0, r1 = np.split(per, 2)
            da = (f1 - f0) * (r1 + r0) / 2
            db = (r1 - r0) * (f1 + f0) / 2
            np.testing.assert_allclose(da + db, r1 * f1 - r0 * f0, atol=1e-10)
            for label, z in [("Abundance", da), ("Expression", db), ("Total", da + db)]:
                mat = block(np.r_[np.zeros_like(z), z])
                add("partition", 0, label, mat)
        else:
            # Symmetric change of product of means plus covariance difference.
            vals = []
            counts = []
            for a, v in zip(good, block(per)):
                ok = np.isfinite(a[:, 0])
                a = a[ok]
                v = v[ok]
                counts.append(len(v))
                vals.append((a.mean(0), v.mean(0), (a * v).mean(0)))
            (f0, r0, t0), (f1, r1, t1) = vals
            da = (f1 - f0) * (r0 + r1) / 2
            db = (r1 - r0) * (f0 + f1) / 2
            dc = t1 - f1 * r1 - (t0 - f0 * r0)
            np.testing.assert_allclose(da + db + dc, t1 - t0, atol=1e-10)
            for label, z in [("Abundance", da), ("Expression", db), ("Covariance", dc)]:
                for h, k in enumerate(terms):
                    raw["partition"].append(
                        [*idx, k, label, *counts, np.nan, np.nan, z[h], np.nan, np.nan]
                    )
            add("partition", 0, "Total", block(f * per))


def assemble():
    for tag in raw:
        col = "component" if tag == "partition" else "term"
        v = pd.DataFrame(
            raw[tag],
            columns=[
                *keys,
                "level",
                "source",
                "program",
                col,
                "n0",
                "n1",
                "start",
                "end",
                "beta",
                "se",
                "df",
            ],
        )
        if tag == "partition":
            v = v.drop(columns=["start", "end"])
        v.loc[v.se < 1e-11, "se"] = np.nan
        radius = st.t.ppf(0.975, v.df) * v.se
        v["lo"] = v.beta - radius
        v["hi"] = v.beta + radius
        v["p"] = 2 * st.t.sf(abs(v.beta / v.se), v.df)
        v["family"] = np.where(
            v.program.eq("Inflammatory pool"),
            "Pool",
            np.where(v.program.isin(panels["Inflammatory pool"].split()), "Gene", "Other"),
        )
        v["q"] = (
            v[v.p.notna()]
            .groupby(["contrast", "level", "family"] + ([col] if col == "term" else []))
            .p.transform(lambda a: st.false_discovery_control(a))
        )
        write(tag, v.drop(columns=["se", "df", "family"]))
    write(
        "cohorts",
        pd.DataFrame(
            cohorts,
            columns=keys
            + "technology first second specimens0 specimens1 n0 n1 profiles0 profiles1".split(),
        ),
    )
    write("genes", pd.DataFrame(list(panels.items()), columns=["program", "genes"]))


if __name__ == "__main__":
    cohorts = []
    raw = {k: [] for k in ["shares", "changes", "partition"]}
    keys = "accession organ design contrast".split()
    for c in codes:
        if not (Q / (c + ".pkl")).exists():
            raise FileNotFoundError(c)
        for k, x, l in setup(c):
            print(k, len(x), flush=True)
            pd.to_pickle(x, Q / (k[-1] + ".pkl"))
            summarize(k, x, l)
    assemble()
