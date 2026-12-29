from audit import *
import h5py

f = {z["file_id"]: z for z in table("source_registry/tables/manifest.tsv")}


def path(i):
    return f[allunits[i][0]["file_id"]]["path"]


needed = "group|visit|stage|inflamm|diseas|stat|diagnos|lesion|condition|treat|response|severity|time|smok|activity|disease|site|classification|medication|sample_type|phenotype|relapse|steroid|biologic|survival|death|role|infection|clinical"
exclude = "development|ontology|patient|barcode|score|donor_id|batch|days|cell_state|total_count|cellgroup|count|cell_type|library|seq|age group|organism|source|_id$"
if __name__ == "__main__":
    for i, u in sorted(allunits.items()):
        if u[0]["source"] != "incoming" or path(i).endswith(".gz"):
            continue
        with h5py.File(path(i), "r", locking=False) as h:
            o = h["obs"]
            for k in list(o.keys()):
                if not re.search(needed, k, re.I) or re.search(exclude, k, re.I) or k == "disease":
                    continue
                el = o[k]
                if isinstance(el, h5py.Dataset):
                    if el.dtype.kind != "O":
                        continue
                    a = list(np.unique(el.asstr()[:]))
                elif "categories" in el:
                    a = (
                        list(el["categories"].asstr()[:])
                        if el["categories"].dtype.kind in "SO"
                        else list(el["categories"][:])
                    )
                else:
                    continue
                if 1 < len(a) < 28:
                    print(i, k, "|".join(map(str, a))[:145])
