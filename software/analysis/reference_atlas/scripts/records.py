from units import *


def catalog():
    return [x for x in read("core/atlas.tsv") if int(x["final"]) > 0]


syn = {v["donor"]: v["linked_id"] for v in read("meta/donors.tsv")}


def link(s):
    while s and s != syn[s]:
        s = syn[s]
    return s


for z in read("meta/extra_donors.tsv"):
    if z["link"] == "True":
        x = link(z["old"])
        y = link(z["new"])
        syn[x] = y
dmap = {a: link(a) for a in syn}
dmap[""] = ""
ibd = {r["unit_id"]: r for r in read("rescue/ibd_unit_map.tsv")}
fixed = Path("core/metadata")
fixed.mkdir(exist_ok=True)


def clean(c):
    u = c["unit"]
    r = cache(u)
    ix = np.load(r / "final.npy")
    obs = pd.read_pickle(r / "obs.pkl").iloc[ix].copy().reset_index(drop=True)
    if c["mode_fix"]:
        obs["mode"] = c["mode_fix"]
    obs["donor"] = obs.donor.astype(object).map(dmap)
    assert obs.donor.notna().all()
    obs["arm"] = obs.arm.astype(object).replace({"": "unassigned", "context": "context_only"})
    p = c["project"]
    key = Path(c["path"]).name
    if key in ibd:
        a = ibd[key]
        for field in ["diagnosis", "site", "inflammation", "treatment"]:
            obs[field] = a[field]
    for field in [
        "site",
        "inflammation",
        "treatment",
        "diagnosis",
        "disease",
        "tissue",
        "label",
        "mode",
    ]:
        if field not in obs:
            obs[field] = ""
        obs[field] = obs[field].astype(object).fillna("").astype(str)
    # retain submitted clinical detail and map only unequivocal diagnoses
    raw = obs.diagnosis.copy()
    dx = raw.map({"CD": "02.01", "UC": "02.02", "RA": "01.01", "SLE": "01.02"})
    simple = raw.str.match("^[0-9]{2}\\.[0-9]{2}(\\|[0-9]{2}\\.[0-9]{2})*$")
    dx = dx.mask(simple, raw).fillna("")
    obs["diagnosis_code"] = dx.where(obs.arm == "case", "")
    obs["source_index"] = ix
    cols = [
        "source_index",
        "row",
        "donor",
        "arm",
        "tissue",
        "mode",
        "label",
        "disease",
        "diagnosis",
        "diagnosis_code",
        "site",
        "treatment",
        "inflammation",
        "ng",
        "total",
        "mt",
    ]
    obs = obs[cols]
    for field in cols[2:-3]:
        obs[field] = obs[field].astype("category")
    assert set(obs["mode"].unique()) <= {"cell", "nucleus"}, (p, obs["mode"].value_counts())
    obs.to_pickle(fixed / (u + ".pkl"))
    small = (
        obs.groupby(["donor", "arm", "tissue", "mode", "diagnosis_code"], observed=True)
        .size()
        .reset_index(name="n")
    )
    small["unit"] = u
    small["project"] = p
    small["block"] = c["block"]
    small["source"] = c["source"]
    small["scale"] = c["scale"]
    return small


def summarize():
    Q = catalog()
    with mp.get_context("fork").Pool(16) as t:
        tab = pd.concat(t.map(clean, Q), ignore_index=True)
    tab.to_csv("core/donor_strata.tsv.gz", sep="\t", index=False)
    save("core/linked_donors.tsv", (dict(donor=k, linked=v) for k, v in dmap.items() if k))
    print(
        "total",
        tab.n.sum(),
        "donors",
        tab[tab.donor != ""].donor.nunique(),
        "records",
        tab[tab.donor != ""].n.sum(),
    )
    for f in ["mode", "arm", "source", "scale"]:
        z = tab.groupby(f, observed=True)
        print(z.n.sum(), z.project.nunique())
    print("case donor", tab[(tab.donor != "") & (tab.arm == "case")].donor.nunique())
    print("control donor", tab[(tab.donor != "") & (tab.arm == "control")].donor.nunique())
    print("by mode", pd.crosstab(tab["mode"], tab.arm, values=tab.n, aggfunc="sum"))
    print(
        "Dx labels",
        tab[tab.diagnosis_code != ""].diagnosis_code.nunique(),
        tab[tab.diagnosis_code != ""].n.sum(),
    )
    print("top", tab.groupby("tissue", observed=True).n.sum().sort_values(ascending=False).head(15))


if __name__ == "__main__":
    summarize()
