from source_labels import *

projects = {x["project"]: x["contrast"] for x in L}
stud = {projects[r["project"]]: r for r in rd(T / "studies.tsv") if r["project"] in projects}
stud["CD_ibdverse"] = stud["CD_activity"]


def getinfo(v):
    j = v["contrast"]
    s = stud[j]
    doi = s["doi"]
    pr = v["project"]
    if pr.startswith("CELL"):
        with h5py.File(man[v["file_id"]]["path"], "r") as f:
            o = f["obs"]
            ds = set(get(o["donor_id"]))
            citation = str(f["uns/citation"][()]) if "citation" in f["uns"] else ""
            doi = ",".join(re.findall(r"10\.\d+/[\w.\-/]+", citation))
    else:
        c = db(T.parent / "source_registry.sqlite")
        ds = {
            r["title"].split()[0] if j == "IPF_lung_geo" else r["title"]
            for r in c.execute("select * from geo_samples where project=?", (pr,))
        }
    qc = {r["donor"] for r in rd(path(j) / "qc.tsv") if int(r["kept"]) >= 100}
    names = {d for d in ds if dig(pr + "|" + d) in qc}
    assert len(names) == len(qc)
    return (
        j,
        names,
        dict(contrast=j, project=pr, source_title=s["title"], doi=doi, pmid=s["pmid"]),
    )


with concurrent.futures.ProcessPoolExecutor(4) as pool:
    info = list(pool.map(getinfo, {r["contrast"]: r for r in L}.values()))
save("cross_studies.tsv", [s for j, names, s in info])
save(
    "cross.tsv",
    [
        dict(
            a=a,
            b=b,
            raw_label_match=len(x & y),
            shared_title=int(s["source_title"] == t["source_title"]),
            shared_doi=int(bool(set(s["doi"].split(",")) & set(t["doi"].split(",")) - {""})),
        )
        for (a, x, s), (b, y, t) in itertools.combinations(info, 2)
    ],
)
