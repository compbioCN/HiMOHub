from plots import *


def dual(d, x, t, w, h, ymax, ticks, xlab):
    a = ax(x, t, w, h)
    a.axvline(0, color="k", lw=0.6)
    for row in d.itertuples():
        j = pairs.index((row.first, row.second))
        bias = row.metric == "bias"
        c = red if bias else blue
        forest(
            a,
            j + (0.165 if bias else -0.165),
            [row.beta, row.low, row.high],
            c,
            mfc="white" if row.q >= 0.05 else c,
        )
    a.set(yticks=range(4), yticklabels=pn, ylim=(3.5, -0.5), xlim=ymax, xticks=ticks, xlabel=xlab)
    a.tick_params(axis="y", length=0)


def plot():
    page(226)
    t = read("regional_injury")
    u = read("paired_blood")
    for j, (study, n) in enumerate([("IBDome", 50), ("MSCCR", 451)]):
        x = 91 * j
        tag(3 + x, 4, "AB"[j])
        text(49 + x, 4, f"{study}   ·   {n} participants", 10, True)
        dual(
            t[t.study.eq(study)],
            33 + x,
            14,
            54,
            32,
            (-0.1, 0.211),
            [-0.1, 0, 0.1, 0.2],
            "Regional injury per SD",
        )
        legend(30 + x, 9, ["Intensity", "Bias"], [blue, red], 29)
    for j, (study, n) in enumerate([("MSCCR", 472), ("GSE100833 baseline", 66)]):
        x = 91 * j
        tag(3 + x, 64, "CD"[j])
        text(49 + x, 64, f"Gut and blood   ·   {n} pairs", 10, True)
        d = u[u.study.eq(study)]
        dual(d, 33 + x, 72, 54, 32, (-0.58, 0.86), [-0.5, 0, 0.5], "Adjusted slope")
        text(60 + x, 69, "MSCCR" if j == 0 else "GSE100833", 9, True)
    tag(3, 121, "E")
    text(44, 121, "Site and time concordance", 10, True)
    s = get(read("stability"), 0)
    a = ax(30, 134, 56, 59)
    a.axvline(0, color="k", lw=0.65)
    a.axhline(2.5, color="k", lw=0.6, ls=":")
    sites = [
        "IBDome sites",
        "MSCCR sites",
        "GSE100833 sites",
        "GSE100833 week 6",
        "GSE100833 week 22",
    ]
    for row in s[s.term != "bias minus intensity"].itertuples():
        j = sites.index(row.study)
        k = row.term == "bias"
        c = red if k else blue
        forest(
            a,
            j + (0.16 if k else -0.16),
            [row.rho, row.low, row.high],
            c,
            mfc="white" if row.q >= 0.05 else c,
        )
    a.set(
        yticks=range(5),
        yticklabels=["IBDome (49)", "MSCCR (358)", "CD (72)", "Week 6 (69)", "Week 22 (56)"],
        ylim=(4.5, -0.5),
        xticks=[-0.25, 0, 0.25, 0.50, 0.75],
        xlim=(-0.35, 0.78),
        xlabel="Spearman ρ",
    )
    a.tick_params(axis="y", length=0)
    text(44, 127, "IFN vs ICAM1", 9, True)
    legend(16, 211, ["Intensity", "Bias"], [blue, red], 28)
    text(46, 218, "●  q < 0.05       ○  q ≥ 0.05")
    tag(93, 121, "F")
    text(140, 121, "Clinical and treatment outcomes", 10, True)
    d = read("clinical_bulk")
    ordered = [
        "Ileal SES-CD",
        "Mayo",
        "Inflamed biopsy",
        "CRP",
        "Low FEV1",
        "SLEDAI",
        "CDAI",
        "Healing at week 8",
        "Response at week 6",
        "Response at week 8",
        "ACR response at day 15",
    ]
    lab = [
        "CD   SES-CD",
        "UC   Mayo",
        "UC   Biopsy",
        "CD   CRP",
        "COPD   Low FEV1",
        "SLE   SLEDAI",
        "RA   CDAI",
        "UC   Healing, W8",
        "UC   Response, W6",
        "CD   Response, W8",
        "sJIA   ACR, D15",
    ]
    z = np.full((11, 8), np.nan)
    q = z.copy()
    for r in d.itertuples():
        i = ordered.index(r.endpoint)
        j = pairs.index((r.first, r.second)) + 4 * int(r.metric == "bias")
        z[i, j] = r.beta
        q[i, j] = r.q
    a = ax(128, 134, 52, 59)
    grid(a, z, q, (-0.62, 0.62))
    a.axvline(3.5, color="white", lw=2.7)
    a.axhline(6.5, color="white", lw=2.7)
    a.set_yticks(range(11), lab)
    a.set_xticks(
        range(8),
        ["IFN vs ICAM1", "IFN vs early", "Early vs CTL", "OSM vs CTL"] * 2,
        rotation=62,
        ha="right",
        rotation_mode="anchor",
    )
    text(141, 129, "Intensity", 9, True)
    text(167, 129, "Bias", 9, True)
    text(112, 218, "Slope", ha="left")
    key(126, 216, 42, (-0.62, 0.62), div, [-0.6, 0, 0.6])
    end("Regional_injury")


if __name__ == "__main__":
    plot()
