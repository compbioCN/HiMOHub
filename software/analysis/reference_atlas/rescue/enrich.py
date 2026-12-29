from series import *

series282 = {y["title"].removesuffix("-reup"): y for y in readseries("GEO/GSE282122")}
assert len(series282) == 216


def code(p, s):
    return hsh(p + "/donor/" + s) if s and s not in ["NA", "Unknown", "none", "N/A"] else ""


def assign282(q):
    x = series282[Path(q).name]
    return dict(
        gsm=x["geo_accession"],
        donor=code("GEO/GSE282122", x["patient"]),
        arm="control" if x["disease"] == "Healthy" else "case",
        diagnosis=x["disease"],
        site=x["site"],
        treatment=x["treatment"],
        inflammation=x["inflammation"],
    )


def series_arms():
    # Read the original study's condition field instead of embedding sample IDs.
    arms = {}
    for item in readseries("GEO/GSE305477"):
        condition = item["condition"]
        key = item["title"].rsplit(", ", 1)[-1]
        if key in arms or not condition.endswith(("(CTRL)", "(RRMS)")):
            raise ValueError("Unexpected GSE305477 series metadata")
        arms[key] = "control" if condition.endswith("(CTRL)") else "case"
    if Counter(arms.values()) != {"control": 3, "case": 5}:
        raise ValueError("GSE305477 requires the original eight series records")
    return arms


def enrich(folder):
    f = folder / "meta.json"
    md = json.load(open(f))
    p = md["project"]
    k = md["file_id"]
    one = {}
    mode = md["mode"]
    if md.get("metadata_v"):
        return
    if p == "GEO/GSE282122":
        one = assign282(md["member"])
    elif p == "GEO/GSE180759":
        mode = "nucleus"
    elif p in ["GEO/GSE202379", "GEO/GSE305477", "GEO/GSE307512"]:
        mt = list(rows(str(loc(k)) + ".md"))
    elif p in ["GEO/GSE162183", "GEO/GSE171541", "GEO/GSE127136"]:
        with gzip.open(loc(k), "rt") as a:
            bc = a.readline().strip("\r\n").split("," if p == "GEO/GSE127136" else "\t")[1:]
        assert len(bc) == md["n_input"], (p, len(bc), md["n_input"])
    else:
        return
    if p == "GEO/GSE305477":
        arms = series_arms()
    obs = list(rows(folder / "obs.tsv.gz"))
    for r in obs:
        i = int(r["row"])
        r.update(one)
        r["mode"] = mode
        if p == "GEO/GSE202379":
            v = mt[i]
            r["donor"] = code(p, v["Patient.ID"])
            r["arm"] = {
                "Healthy control": "control",
                "NASH w/o cirrhosis": "case",
                "NASH with cirrhosis": "case",
            }.get(v["Disease.status"], "")
            r["diagnosis"] = v["Disease.status"]
            r["tissue"] = "liver"
        if p == "GEO/GSE305477":
            s = mt[i]["sample"].split("_")[-1]
            r["arm"] = arms[s]
            r["sample_code"] = code(p, s)
        if p == "GEO/GSE307512":
            s = mt[i]["orig.ident"]
            r["arm"] = "control" if s.startswith("Con") else "case"
            r["sample_code"] = code(p, s)
        if p in ["GEO/GSE162183", "GEO/GSE171541", "GEO/GSE127136"]:
            s = bc[i].rsplit("_", 1)[0] if p.endswith("127136") else bc[i].split("_")[0]
            r["sample_code"] = code(p, s)
            if p.endswith("127136"):
                r["arm"] = "case" if s.lower().startswith("igan") else ""
            if p.endswith("171541"):
                r["arm"] = (
                    "case"
                    if s.lower().startswith("copd")
                    else "control"
                    if s.lower().startswith("ctl.")
                    else ""
                )
    save(folder / "obs2.tsv.gz", obs)
    md["mode"] = mode
    md.update(one)
    md["metadata_v"] = 2
    if p == "GEO/GSE202379":
        md["tissue"] = "liver"
    (folder / "meta2.json").write_text(json.dumps(md))
    os.replace(folder / "obs2.tsv.gz", folder / "obs.tsv.gz")
    os.replace(folder / "meta2.json", f)
    with open("changed.txt", "a") as h:
        print(folder.name, file=h)
    print("UPDATED", folder.name, p, flush=True)


if __name__ == "__main__":
    save("ibd_samples.tsv", [dict(member=s, **assign282(s)) for s in series282])
    for i in range(int(sys.argv[1]) if len(sys.argv) > 1 else 1):
        for folder in sorted(units.iterdir()):
            if not (folder / "READY").exists():
                continue
            try:
                enrich(folder)
            except Exception as e:
                print("FAIL", folder.name, e, flush=True)
        if len(sys.argv) > 1:
            time.sleep(5)
