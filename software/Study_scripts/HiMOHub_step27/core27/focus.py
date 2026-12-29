from atlas import *


def tab(k):
    return pd.read_table(O / f"Source27_{k}.tsv")


sub = tab("contrasts").query(
    'split=="Held out" and model=="Equal" and pair=="Epithelial vs MonoMac" and first=="Gut" and second=="Skin"'
)
member = tab("members").query('model=="Study" and first=="Gut" and second=="Skin"')
cases = ["IBD IN", "IBD II", "PsO day 14", "PsO week 28", "SSc TOFA", "RA fluid"]


def build():
    rows = []

    def add(panel, measure, tag, r, col):
        rows.append([panel, measure, tag, col, *[r[k] for k in ["beta", "lo", "hi", "p", "q"]]])

    for _, v in sub.iterrows():
        add("A", "Skin minus gut", v.program, v, "contrasts")
    for _, v in member.iterrows():
        if v.signal in [
            "S100A8 + S100A9",
            "S100A8",
            "S100A9",
            "CHI3L1",
            "IL1B",
            "PI3",
            "Epithelial stress reduced",
            "S100 response reduced",
            "S100A12",
            "KRT6A",
            "CHIT1",
        ]:
            add("D", "Skin minus gut", v.signal, v, "members")
    d = tab("bulk_effects").query('time=="Change"')
    for _, v in d.iterrows():
        add("J", "Correlation difference", v.tissue, v, "bulk_effects")
    save(pd.DataFrame(rows, columns="panel measure term source beta lo hi p q".split()), "focus")
    d = tab("paired")
    s = d.pivot(
        index=["study", "context", "people", "sites", "program"],
        columns="lineage",
        values=["before", "after"],
    )
    rows = []
    for t, v in s.iterrows():
        for what in ["before", "after"]:
            u = v[what]
            if u.All <= 0:
                continue
            for lab in [
                "Epithelial",
                "MonoMac",
                "Fibroblast",
                "Neutrophil",
                "T",
                "Endothelial",
                "Plasma",
                "Other",
            ]:
                rows.append([*t, what, lab, u[lab], u.All, u[lab] / u.All])
    c = pd.DataFrame(
        rows, columns="study context people sites program visit lineage value total share".split()
    )
    c = c[
        c.program.isin(
            [
                "Epithelial stress",
                "S100 response",
                "S100A8 + S100A9",
                "Epithelial stress reduced",
                "S100 response reduced",
                "IFN response",
                "Early response",
                "Chitinases",
            ]
        )
    ]
    save(c, "shifts")


if __name__ == "__main__":
    build()
