import h5py, sys, collections, importlib, numpy as np
from sources import cache

get = importlib.import_module("01_cells").get


def study(tag):
    with h5py.File(cache / (tag + ".h5ad"), "r") as f:
        o = f["obs"]
        g = lambda k: get(o[k])
        d = g("donor_id")
        dis = g("disease")
        t = g("tissue")
        sex = g("sex")
        assay = g("assay")
        i = g("is_primary_data").astype(bool)

        def summary(group, cols):
            keys = list(zip(*[z[group] for z in cols], d[group]))
            freq = collections.Counter(row[:-1] for row in set(keys))
            for z, count in freq.most_common(38):
                print("|".join(map(str, z)), count)

        if tag == "57ef2a":
            study = g("study")
            case = np.isin(dis, ["chronic obstructive pulmonary disease", "pulmonary fibrosis"])
            summary(i & np.isin(study, np.unique(study[i & case])), [study, dis, assay, t])
        if tag == "ae9020":
            age = g("Age")
            src = g("Source")
            a = i & np.isin(
                dis, ["Alzheimer disease", "normal", "Parkinson disease", "multiple sclerosis"]
            )
            print("age", age[:1], age.dtype, "range", np.unique(age)[:12], np.unique(age)[-12:])
            summary(a, [src, dis, sex])
        if tag == "7f23ac":
            print("tissue")
            a = i & (t == "ileum")
            summary(a, [dis, g("author_inflammation_status"), assay, sex])
            print(
                "donors shared", len(set(d[a & (dis == "normal")]) & set(d[a & (dis != "normal")]))
            )
            summary(a, [dis, g("author_age_binned_10")])
        if tag == "2a4992":
            group = g("subject.diseaseGroup")
            days = g("sample.daysSinceFirstVisit")
            age = g("sample.subjectAgeAtDraw")
            print("day", days.dtype, np.unique(days)[:15], age.dtype, np.unique(age)[:8])
            a = (days.astype(float) == 0) & np.isin(
                group, ["ACPA+ Early RA (ERA)", "Control (HC1)"]
            )
            summary(a, [group, sex, g("subject.cmv"), assay])
            summary(a, [group, g("batch_id")])
        if tag in ("358f85", "7693a5", "8ee22d"):
            a = i & np.isin(g("Type"), ["Infl", "Heal"])
            summary(a, [dis, g("Type"), t, assay])


for t in sys.argv[1:]:
    print(t, flush=True)
    study(t)
