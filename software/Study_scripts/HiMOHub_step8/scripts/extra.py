import project, stable2
from fit import *


def ready():
    rows = [p.parent for p in sorted(Path("technical_extra/units").glob("*/READY"))]
    return [(tag(str(d)), d) for d in rows]


def prep():
    z = ready()
    with mp.get_context("fork").Pool(14) as t:
        print("qc", sum(t.map(prepare, z)), len(z))


def merge():
    rows = ready()
    qpath = Path("core/atlas.tsv")
    snapshot = Path("meta/atlas_before_supplement.tsv")
    if not snapshot.exists():
        shutil.copyfile(qpath, snapshot)
    q = list(read(snapshot))
    Q = []
    redundant = set(pd.read_csv("technical_extra/oral_pairs.tsv.gz", sep="\t").file_extra)
    for u, d in rows:
        if not (cache(u) / "qc.json").exists():
            continue
        c = json.loads((cache(u) / "qc.json").read_text())
        c.update(
            source="technical_extra",
            exclude="",
            priority=5,
            offset=-1,
            retained=c["nqc"],
            mode_fix="",
            removed_matches=0,
            reason="",
            removed_context=0,
            final=c["nqc"],
            multiplet=0,
            same_sample=0,
        )
        if c["file_id"] in redundant:
            c["final"] = 0
            c["same_sample"] = c["nqc"]
            c["reason"] = "duplicate source library of GSE244515, matched sample barcodes"
        Q.append(c)
    keep = set(np.load("meta/stable2_genes.npy"))
    stable2.keys = np.array([int(tag(s)[:16], 16) if s in keep else 0 for s in symbols], "u8")
    with mp.get_context("fork").Pool(12) as t:
        t.map(stable2.one, Q)
    a = []
    b = []
    for i, c in enumerate(q + Q):
        r = cache(c["unit"])
        if not int(c["final"]):
            continue
        if i < len(q):
            j = np.load(r / "final.npy")
        else:
            obs = pd.read_pickle(r / "obs.pkl")
            j = np.flatnonzero(obs.qc)
            z = obs.label.str.match(
                r"^(?:multiplet|doublet|doublets|multiplets)(?:_|\b)", case=False, na=False
            ).to_numpy()[j]
            c["multiplet"] = int(z.sum())
            j = j[~z]
            np.save(r / "final.npy", j)
            c["final"] = len(j)
        if (r / "simple2.npz").exists():
            x = np.load(r / "simple2.npz")
            j = j[x["ng"][j] >= 60]
            a.append(x["h"][j])
            b.append((i, j))
    n = sum(len(j) for i, j in b if i < len(q))
    H = np.concatenate(a)
    flags = pd.Series(H).duplicated().values
    pos = 0
    match = []
    for i, j in b:
        k = flags[pos : pos + len(j)]
        pos += len(j)
        if i < len(q) or not k.any():
            continue
        r = cache(Q[i - len(q)]["unit"])
        c = Q[i - len(q)]
        ke = np.setdiff1d(np.load(r / "final.npy"), j[k])
        c["final"] = len(ke)
        c["same_sample"] = int(k.sum())
        np.save(r / "final.npy", ke)
        match.extend((c["unit"], a) for a in j[k])
    save("meta/extra_duplicate_rows.tsv", (dict(unit=u, pos=a) for u, a in match), ["unit", "pos"])
    print("extra", len(Q), sum(x["final"] for x in Q), "matches", len(match))
    save(qpath, q + Q)
    rows = list(read("meta/donors.tsv"))
    d = {r["donor"] for r in rows}
    for c in Q:
        for a in pd.read_pickle(cache(c["unit"]) / "obs.pkl").donor.unique():
            if a and a not in d:
                rows.append({"donor": a, "linked_id": a})
                d.add(a)
    save("meta/donors.tsv", rows)


def apply():
    project.setup()
    Q = [c for c in read("core/atlas.tsv") if c["source"] == "technical_extra" and int(c["final"])]
    parts = [(125 + i, x) for i, x in enumerate([Q[i::16] for i in range(min(len(Q), 16))])]
    with mp.get_context("fork").Pool(16) as t:
        print(t.map(project.pack, parts))
    project.combine()


if __name__ == "__main__":
    if sys.argv[-1] == "apply":
        apply()
    else:
        prep()
        merge()
