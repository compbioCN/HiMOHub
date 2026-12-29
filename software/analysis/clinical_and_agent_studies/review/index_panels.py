from pathlib import Path
import pandas as pd

W = Path(__file__).resolve().parents[1]
D = W / "release"


def load(f):
    return pd.read_csv(f, sep="\t", keep_default_na=False)


hist = load(W / "curation29/panel_map.tsv")
tab = load(D / "Updated_panels29.tsv")
for old, new, pg in [("F5", "X7", "20"), ("F7", "X8", "21"), ("F8", "X9", "22")]:
    hist.loc[hist.destination == old, ["destination", "selected_page"]] = [new, pg]
for o, dest, p in [
    ("S91", "F5", ""),
    ("S92", "F7", ""),
    ("S93", "F8", ""),
    ("S94", "S94", "23"),
    ("S95", "S95", "24"),
]:
    for t in tab[tab.figure == dest].sort_values("panel").itertuples():
        hist.loc[len(hist)] = [
            o,
            t.panel,
            t.title,
            int(o[1:]),
            dest,
            t.panel,
            p,
            "clinical_and_agent_studies/output/" + o + "/panels/" + o + t.panel + ".pdf",
        ]
check = load(D / "Figure_index29.tsv")
assert (
    hist.groupby("original").size().to_dict() == check.set_index("original").panel_count.to_dict()
)
hist["previous_source_label"] = hist.panel_source
for i, t in hist.iterrows():
    if not (W.parent / t.panel_source).is_file():
        k = t.original
        panel = k + t.original_panel + ".pdf"
        f = W.parent / "cellular_landscape/output" / k / "panels" / panel
        if not f.is_file():
            f = W.parent / "cellular_landscape/output" / k / (k + ".pdf")
        if not f.is_file():
            f = W.parent / "cellular_landscape/release/HiMOHub_supp27.pdf"
        hist.at[i, "panel_source"] = str(f.relative_to(W.parent))
assert all((W.parent / x).is_file() for x in hist.panel_source)
assert not hist[hist.destination != ""].duplicated(["destination", "destination_panel"]).any()
print(
    len(hist),
    (hist.destination == "").sum(),
    hist.destination.str.startswith("F").sum(),
    (hist.selected_page != "").sum(),
)
hist.to_csv(D / "All_panels29.tsv", sep="\t", index=False)
