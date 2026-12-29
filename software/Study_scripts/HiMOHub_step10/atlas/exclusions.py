from lib import *
from collections import defaultdict
import re


def create():
    s = read(root / "HiMOHub_step9_design/blueprint/audit/sc.tsv")
    t = read(root / "HiMOHub_step9_design/blueprint/audit/projects.tsv")
    t = t.iloc[:, [0, 2]]
    t.columns = ["project", "diseases"]
    x = read("catalog.tsv")
    R = []
    for q in [x[["project", "block"]].drop_duplicates(), s[["project", "block"]].drop_duplicates()]:
        for v in q[q.block.isin(x.block)].merge(t, on="project").itertuples():
            for k in re.findall(r"\d{2}\.\d{2}", v.diseases):
                R.append([k, v.block, v.project, "registry"])
    d = read(root / "HiMOHub_step7/inventory/diseases.tsv")
    for v in d.itertuples():
        for e in s[
            s.project.isin(v.projects_actual.split("|")) & s.block.isin(x.block)
        ].itertuples():
            R.append([v.disease_id, e.block, e.project, "inventory"])
    for tab, name in [
        (x, "factor"),
        (read("foundation/samples.tsv"), "analytic"),
        (
            read("foundation/all_sample_strata.tsv.gz").rename(columns={"diagnosis_code": "dx"}),
            "atlas",
        ),
    ]:
        for v in (
            tab[tab.block.isin(x.block)][["project", "block", "dx"]].drop_duplicates().itertuples()
        ):
            for k in re.findall(r"\d{2}\.\d{2}", v.dx):
                R.append([k, v.block, v.project, name])
    w = pd.DataFrame(R, columns=["dx", "block", "project", "evidence"]).drop_duplicates()
    write(w, "exclusions.tsv")
    print(
        w.dx.nunique(),
        w.block.nunique(),
        len(set(x.block) - set(w.block)),
        w.groupby("dx").block.nunique(),
    )


def block_sets():
    return {k: set(w.block) for k, w in read("exclusions.tsv").groupby("dx")}


if __name__ == "__main__":
    create()
