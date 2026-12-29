import gzip, pandas as pd

p = pd.read_table("plan.tsv").set_index("model")
m = pd.read_table("members.tsv")
d = []
for k, l in [("A1049", ["A1049", "A1050", "A1051"]), ("A1073", ["A1073", "A1074"])]:
    with gzip.open(p.loc[k, "fn"], "rt") as h:
        co = {}
        for line in h:
            if "table_begin" in line:
                break
            t = [e.strip('"') for e in line.strip().split("\t")]
            if t[0] == "!Sample_geo_accession":
                ids = t[1:]
            if t[0] == "!Sample_characteristics_ch1":
                co[t[1].split(": ")[0]] = [e.split(": ")[-1] for e in t[1:]]
        q = m[m.model.isin(l)].join(pd.DataFrame(co, index=ids), on="sid", rsuffix="_src")
        print(q.groupby(["model", "tissue", "timepoint"]).size())
        subj = q["subject" if k == "A1073" else "subjectid"]
        print(subj.nunique())
        assert subj.nunique() == len(q) // 2 and (subj.groupby(q.pair).nunique() == 1).all()
        assert q.tissue.isin(["LS", "Lesional"]).all()
        d.append(q.groupby(["model", "tissue", "timepoint"]).size().reset_index(name="profiles"))
pd.concat(d).to_csv("source_check.tsv", sep="\t", index=False)
