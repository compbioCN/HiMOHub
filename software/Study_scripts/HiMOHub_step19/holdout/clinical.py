"""CD same-donor segment and follow-up analyses. No histology score is available."""

from analyze import *

l, b, a, m = pd.read_pickle(C / "cd.pkl")
d = pd.read_pickle(C / "score.pkl")["CD"]
targets = ["Local", "Early", "S100", "Tcell"]
x = l.reset_index()
x = x[x.who.isin(d.index)].copy()
u = x[x.week.eq(0)].copy()
# Donors with both labels. Donor effects removed before including segment indicators.
dual = u.groupby("who").active.nunique().loc[lambda s: s == 2].index
z0 = u[u.who.isin(dual)]
gaps = z0.groupby(["who", "active"])[targets].mean().unstack("active")
gaps = gaps.xs(1, axis=1, level=1) - gaps.xs(0, axis=1, level=1)
gaps.to_pickle(C / "gaps.pkl")


def raw(d, y, cov, key):
    t = d[cov + [y]].dropna()
    assert len(t) >= len(cov) + 6
    assert np.linalg.matrix_rank(sm.add_constant(t[cov])) == len(cov) + 1
    f = sm.OLS(t[y].astype(float), sm.add_constant(t[cov].astype(float))).fit(
        cov_type="HC3", use_t=True
    )
    return coef(f, key)


def fixed(t, y):
    X = pd.concat([t[["active", y]], pd.get_dummies(t.site, dtype=float, drop_first=True)], axis=1)
    X = X - X.groupby(t.who).transform("mean")
    cov = X.drop(columns=y)
    assert np.linalg.matrix_rank(cov) == cov.shape[1]
    f = sm.OLS(X[y], cov).fit(
        cov_type="cluster",
        cov_kwds={"groups": t.who, "use_correction": True, "df_correction": True},
        use_t=True,
    )
    return coef(f, "active")


rr = []
audit = []
for sub, ids in [("All", d.index), ("Low blood", d[d.blood_low].index)]:
    t = z0[z0.who.isin(ids)]
    for y in targets:
        gap = gaps.loc[gaps.index.intersection(ids), y]
        rr.append(
            dict(
                subset=sub,
                outcome=y,
                n=len(gap),
                strata=len(t),
                positive=int((gap > 0).sum()),
                raw_median=gap.median(),
                signed_rank_p=st.wilcoxon(gap).pvalue,
                **fixed(t, y),
            )
        )
    for seg, group in t.groupby("site"):
        audit.append(
            dict(
                subset=sub,
                site=seg,
                donors=group.who.nunique(),
                inflamed=int(group.active.sum()),
                noninvolved=int((group.active == 0).sum()),
            )
        )
r = pd.DataFrame(rr)
r["q"] = adj(r)
r["signed_rank_q"] = adj(r, p="signed_rank_p")
write(r, "within")
write(pd.DataFrame(audit), "sites")
print(
    r[["subset", "outcome", "n", "positive", "beta", "lo", "hi", "q"]]
    .round(4)
    .to_string(index=False)
)
# No unique binary state if the same anatomical segment has both labels in one visit.
y = x.drop_duplicates(["who", "week", "site"], keep=False)
follow = []
sums = []
modelrows = []
traces = []
hold = {}
for week in [6, 22]:
    t = y[y.week.eq(0)].merge(
        y[y.week.eq(week)], on=["who", "site"], validate="one_to_one", suffixes=("_base", "_after")
    )
    t["change"] = t.active_after - t.active_base
    for key in targets:
        t["delta_" + key] = t[key + "_after"] - t[key + "_base"]
    t.to_pickle(C / f"segments{week}.pkl")
    t0 = t.groupby("who")[
        ["active_base", "active_after", "change"] + ["delta_" + key for key in targets]
    ].mean()
    t0 = t0.join(d[["Local", "local_high", "b_Local", "blood_low", "discordant"]]).join(
        gaps.add_prefix("gap_")
    )
    t0["induction"] = a.loc[t0.index].eq("Ust").astype(float)
    t0["delta_b"] = b.xs(week, level="week").reindex(t0.index).Local - t0.b_Local
    t0["active_base_any"] = t0.active_base.gt(0)
    t0["active_after_any"] = t0.active_after.gt(0)
    t0["group"] = np.select(
        [t0.discordant, t0.blood_low, t0.local_high],
        ["Local high, blood low", "Local lower, blood low", "Local high, blood other"],
        default="Local lower, blood other",
    )
    t0["discordant"] = t0.discordant.astype(float)
    t0["local_high"] = t0.local_high.astype(float)
    hold[week] = t0
    for label, g in t0.groupby("group"):
        z1 = t[t.who.isin(g.index)]
        sums.append(
            dict(
                week=week,
                group=label,
                n=len(g),
                sites=len(z1),
                baseline_share=g.active_base.mean(),
                followup_share=g.active_after.mean(),
                baseline_any=int(g.active_base_any.sum()),
                followup_any=int(g.active_after_any.sum()),
            )
        )
    for ab, ac in ((0, 0), (0, 1), (1, 0), (1, 1)):
        leaf = t[t.active_base.eq(ab) & t.active_after.eq(ac)]
        follow.append(
            dict(week=week, baseline=ab, followup=ac, segments=len(leaf), donors=leaf.who.nunique())
        )

    def add(family, k, v, y, cov, key, who="All"):
        assert v.index.is_unique
        modelrows.append(
            dict(
                week=week,
                family=family,
                subset=who,
                outcome=y,
                marker=k,
                n=len(v),
                adjustment=", ".join(c for c in cov if c != key),
                **raw(v, y, cov, key),
            )
        )

    for k in targets:
        add(
            "Initial active-inactive gap",
            k,
            t0.dropna(subset=["gap_" + k]),
            "change",
            ["gap_" + k, "active_base", "b_Local", "induction"],
            "gap_" + k,
            "Both labels",
        )
        # RNA slopes for synchronized change in the very same sites.
        add(
            "Synchronous change",
            k,
            t0.dropna(subset=["delta_b"]),
            "delta_" + k,
            ["change", "active_base", "delta_b", "induction"],
            "change",
            "Repeat blood",
        )
    add(
        "Baseline groups",
        "Local high vs lower",
        t0[t0.blood_low],
        "active_after",
        ["local_high", "active_base", "induction"],
        "local_high",
        "Low blood",
    )
    add(
        "Baseline groups",
        "Discordant vs rest",
        t0,
        "active_after",
        ["discordant", "active_base", "induction"],
        "discordant",
    )
    add(
        "Baseline continuous",
        "Local",
        t0,
        "active_after",
        ["Local", "b_Local", "active_base", "induction"],
        "Local",
    )
    pd.to_pickle(hold, C / "followup.pkl")
s = pd.DataFrame(sums)
write(s, "group_followup")
write(pd.DataFrame(follow), "segment_transitions")
q = pd.DataFrame(modelrows)
q["q"] = adj(q, "family")
write(q, "followup")
print(
    q[["week", "family", "marker", "n", "beta", "lo", "hi", "p", "q"]]
    .round(5)
    .to_string(index=False)
)
