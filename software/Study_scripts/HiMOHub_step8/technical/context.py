from donor_scan import *


def reason(f):
    r = rows[f]
    p = primary(r)
    t, z = v.get(gsm(f), ("", {}))
    name = r["name"]
    s = evi.get(gsm(f), [""])[0]
    if p.startswith("HCA/2b81ecc4-") and "_EOR" in name:
        return "endometrial organoid"
    if p == "GEO/GSE212837":
        return "overlaps GSE212837 annotated H5AD"
    if p == "GEO/GSE163633" and "SCC" in name:
        return "squamous carcinoma patient, includes matched blood"
    if p == "GEO/GSE152999":
        return "derived organoid or fibroblast culture"
    if p == "GEO/GSE149699":
        return "cultured primary cells"
    if p == "GEO/GSE270667" and "Organoid" in name:
        return "lung organoid"
    if p == "ArrayExpress/E-MTAB-13596" and name.startswith("NC_"):
        return "urothelial carcinoma control"
    if p == "GEO/GSE306154" and re.search("tumor|neoplasm|cancer|carcinoma|tumour", s, re.I):
        return "cancer context"
    return ""


if __name__ == "__main__":
    a = [
        dict(file_id=f, reason=reason(f))
        for f in rows
        if (out / f / "READY").exists() and reason(f)
    ]
    save("context_exclusions.tsv", a)
    print(Counter(x["reason"] for x in a))
