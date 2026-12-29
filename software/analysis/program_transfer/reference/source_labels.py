from base import *
import numpy as np, h5py, concurrent.futures

fields = dict(
    CF_lavage=["group", "treatment"],
    COPD_lung=["sample_source", "sampled_site_condition", "sample_collection_method"],
    JDM_blood=["case_control", "disease_group", "visit", "on_meds"],
    AD_skin=["disease_lesional"],
    CD_ibdverse=["author_inflammation_status"],
    SS_gland=["medical_background", "Focus Score", "SSA"],
    PD_gum=["Study", "GSE"],
    RA_blood=["activity_python_crp", "MY_MTX", "MY_bDMARD"],
    SLE_blood=["Processing_Cohort", "disease_state"],
)
fields.update(
    CD_ileum=["author_inflammation_status", "disease_status"],
    CD_activity=["author_inflammation_status"],
)


def get(d):
    if isinstance(d, h5py.Group):
        if "categories" in d:
            cat = d["categories"][...]
            cat = [i.decode() if isinstance(i, bytes) else str(i) for i in cat] + ["MISSING"]
            return np.asarray(cat, object)[d["codes"][...]]
        return np.where(d["mask"][...], "MISSING", d["values"][...].astype(str))
    return d.asstr()[:] if d.dtype.kind in "SO" else d[:]


def check(v):
    job = v["contrast"]
    rows = list(rd(path(job) / "qc.tsv"))
    q = {r["donor"]: r for r in rows}
    pr = v["project"]
    expected = {r["donor"]: r["arm"] for r in rows}
    actual = {}

    def done(did, info):
        n = dig(pr + "|" + did)
        if n not in q:
            return
        if n in actual:
            assert actual[n] == info
        actual[n] = info

    if job in ("IPF_lung_geo", "MAFLD_WBC"):
        c = db(T.parent / "source_registry.sqlite")
        for r in c.execute("select * from geo_samples where project=?", (pr,)):
            name = r["title"].split()[0] if job == "IPF_lung_geo" else r["title"]
            md = dict(j.split(": ", 1) for j in json.loads(r["characteristics_json"]) if ": " in j)
            done(
                name,
                {s: md[s] for s in ["disease", "tissue", "type patient", "condition"] if s in md},
            )
    else:
        with h5py.File(man[v["file_id"]]["path"], "r") as f:
            o = f["obs"]
            g = lambda k: get(o[k])
            ix = g("is_primary_data").astype(bool) & (g("tissue") == v["tissue"])
            if job == "SLE_blood":
                ix &= g("Processing_Cohort").astype(float) == 2
            if job == "RA_blood":
                ix &= g("demux_doublet_call") == "SNG"
            if job == "JDM_blood":
                ix &= g("visit") == "V1"
            if job == "AD_skin":
                ix &= np.isin(g("disease_lesional"), ["Lesional", "Healthy"])
            if job == "CF_lavage":
                ix &= np.isin(g("treatment"), ["healthy", "untreated"])
            if job == "CD_activity":
                ix &= g("disease") == "Crohn disease"
            if job == "CD_ibdverse":
                ix &= (g("disease") == "normal") | (
                    (g("disease") == "Crohn disease")
                    & (g("author_inflammation_status") == "inflamed")
                )
            names = g("donor_id")[ix]
            cols = {k: g(k)[ix] for k in ["disease", "tissue", *fields[job]]}
            if names.size:
                srt = np.argsort(names)
                un, idx = np.unique(names[srt], return_index=True)
                for did, ii in zip(un, np.split(srt, idx[1:])):
                    if dig(pr + "|" + did) not in q:
                        continue
                    done(
                        did,
                        {
                            k: "|".join(sorted(set(str(x).strip() for x in z[ii])))
                            for k, z in cols.items()
                        },
                    )
                    assert len(ii) == int(q[dig(pr + "|" + did)]["eligible"]), (
                        job,
                        len(ii),
                        q[dig(pr + "|" + did)]["eligible"],
                    )
    assert set(actual) == set(q), (job, len(q), len(actual))
    for h, r in actual.items():
        assert (
            r["author_inflammation_status"] == "uninflamed"
            if job == "CD_activity"
            else r["disease"] in ("normal", "Control")
        ) == (expected[h] == "control"), (job, r["disease"])
    res = []
    for field in list(actual.values())[0]:
        for arm in ("control", "case"):
            vals = Counter(
                row[field]
                for h, row in actual.items()
                if expected[h] == arm and int(q[h]["kept"]) >= 100
            )
            print(job, arm, field, vals.most_common(10), flush=True)
            for label, n in sorted(vals.items()):
                res.append(dict(contrast=job, arm=arm, field=field, value=label, n_qc_donors=n))
    return res, [
        dict(
            contrast=job,
            donor=h,
            arm=q[h]["arm"],
            disease=s["disease"],
            clinical=s.get("medical_background", s.get("author_inflammation_status", "")),
            status=s.get("disease_status", ""),
        )
        for h, s in sorted(actual.items())
    ]


if __name__ == "__main__":
    with concurrent.futures.ProcessPoolExecutor(5) as pool:
        sets = list(pool.map(check, {r["contrast"]: r for r in L}.values()))
    save("source_labels.tsv", itertools.chain.from_iterable(x[0] for x in sets))
    save("source_units.tsv.gz", itertools.chain.from_iterable(x[1] for x in sets))
