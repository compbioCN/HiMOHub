from common import *

out = []


def add(k, s, c, id, dx, st, day, drug, resp="", batch=""):
    ns = "137221" if k in ["137218", "137220"] else "E-MTAB-14509" if k in ae else k
    p = digest("|".join([ns, dx, id]))
    out.append(
        dict(
            source=k,
            sample=s,
            column=c,
            person=p,
            dx=dx,
            site=st,
            day=day,
            arm=drug,
            pasi75=resp,
            batch=batch,
        )
    )


ts = {
    s: t
    for s, t in db.execute(
        "select sample_id,tissue_raw from geo_samples where project='GEO/GSE154200'"
    )
}
for k in cohorts:
    for s, t, y in meta(k):
        c = s
        day = 0
        drug = resp = batch = ""
        dx = "PSO"
        if k == "14905":
            st = y["skin"][0].upper()
            st = "H" if y["skin"] == "normal" else st
            id = t.split("-")[-1]
        if k == "121212":
            c = t
            id = "_".join(t.split("_")[:2])
            dx = y["patient's condition"]
            st = {"non-lesional": "N", "healthy": "H", "lesional": "L", "chronic_lesion": "L"}[
                y["skin type"]
            ]
        if k == "182740":
            if y["disease"] == "Mixed":
                continue
            dx = "AD" if y["disease"] == "Atopic_dermatitis" else dx
            st = y["lesional (ls) vs. nonlesional (nl) vs. normal"]
            st = "H" if st == "Normal" else st[0]
            id = t.rsplit("_", 1)[0]
        if k == "201827":
            id = y["subject"]
            st = "H" if y["tissue"] == "Normal" else y["tissue"][0]
            drug = y["treatment"]
            day = {"BL": 0, "Control": 0, "W12": 84, "W52": 364}[y["timepoint"]]
        if k == "268958":
            c = t.split(",")[0]
            id = y["subjectid"]
            st = "H" if y["condition"] == "Healthy" else y["tissue"][0].upper()
            drug = "Brodalumab" if st != "H" else ""
            day = {"Control": 0, "BL": 0, "W4": 28, "W12": 84}[y["timepoint"]]
        if k == "117239":
            id = y["subjectid"]
            st = y["tissue"][0]
            drug = y["treatment"]
            resp = y["pasi75 response at week 12"]
            day = {"Baseline": 0, "Week 1": 7, "Week 12": 84}[y["timepoint"]]
        if k in ["137218", "137220"]:
            id = re.search("patient([0-9]+)", t)[1]
            if id == "4":
                continue
            st = y.get("disease state (ls/nl)", "B")[0]
            day = int(y["day"])
            drug = "Secukinumab"
        if k == "69967":
            id = y["patient"]
            st = y["tissue"][0].upper()
            drug = y["treatment"]
            resp = y["pasi75_w12"]
            day = int(y["time"].split()[-1]) * (7 if "Week" in y["time"] else 1)
        if k == "154200":
            if y["diagnosis"] == "Nummular Eczema":
                continue
            c = t
            dx = "PSO" if y["diagnosis"] == "psoriasis" else "AD"
            id = y["patient id"]
            st = ts[s][0].upper()
            batch = y["batch id"]
        if k == "178228":
            id = y["patient_id"]
            st = "S"
            drug = "Ixekizumab"
            day = {2: 0, 3: 7, 4: 14, 5: 28}[int(y["visitid"])]
        if st == "H":
            dx = "HC"
        add(k, s, c, id, dx, st, day, drug, resp, batch)
for k in ae:
    a = [x for x in read(p2 / "design/samples.tsv") if x["job"] == k]
    sev = {(x["subject"], x["time"]): float(x["pasi"]) for x in a}
    for x in a:
        id = x["subject"]
        r = "R" if sev[id, "12"] <= 0.25 * sev[id, "0"] else "NR"
        add(
            k,
            x["sample_id"],
            x["column"],
            id,
            "PSO",
            "B" if k == ae[1] else "L",
            7 * int(x["time"]),
            x["arm"],
            r,
        )
for k in cohorts + ae:
    z = [x for x in out if x["source"] == k]
    c = Counter((i["person"], i["day"], i["site"]) for i in z)
    print(
        k, len(z), len(set(i["person"] for i in z)), len(z) - len(c), Counter(i["site"] for i in z)
    )
    assert len(set(i["column"] for i in z)) == len(z)
save("samples.tsv", out)
