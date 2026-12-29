from info import *
import re, numpy as np
from scipy import sparse as sp

out = here / "units"
J = defaultdict(list)
for j in read(h7 / "inventory/jobs.tsv"):
    J[j["project"]].append(j)


def emit(f, d):
    r = rows[f]
    p = primary(r)
    dest = out / f
    if (dest / "READY").exists():
        return
    assert (dest / "CHECKED").exists()
    with np.load(h7 / r["folder"] / r["path"]) as z:
        jj, u, m, n = [z[x] for x in ("source_column", "total_umi", "mt_umi", "features")]
    mode = d["mode"]
    assert mode in ("cell", "nucleus", "unknown")
    keep = 20 * m.astype("i8") <= u if mode == "nucleus" else np.ones(len(u), bool)
    if d.get("raw", False):
        with np.load("ambient/" + f + ".npz") as q:
            keep &= q["keep"]
    assert keep.any()
    if not np.all(keep) and not (dest / "FILTERED").exists():
        x = sp.load_npz(dest / "X.npz")
        if len(jj) == x.shape[0]:
            sp.save_npz(dest / "filtered.npz", x[keep], compressed=False)
            os.replace(dest / "filtered.npz", dest / "X.npz")
        else:
            assert x.shape[0] == keep.sum()
        (dest / "FILTERED").touch()
    rowmeta = d.pop("rowmeta", None)
    with gzip.open(dest / "obs.tsv.gz", "wt", compresslevel=1, encoding="utf-8") as h:
        h.write("row\tdonor\tarm\tlabel\ttissue\tmode\n")
        const = "\t".join([d["donor"], d["arm"], "", d["tissue"], mode])
        if rowmeta is None:
            h.writelines(str(j) + "\t" + const + "\n" for j in jj[keep])
        else:
            h.writelines(str(j) + "\t" + "\t".join(rowmeta(int(j))) + "\n" for j in jj[keep])
    meta = dict(
        file_id=f,
        project=p,
        all_projects=r["project"],
        name=r["name"],
        mode=mode,
        tissue=d["tissue"],
        scale="counts",
        source_is_filtered=d["filtered"],
        prior_obs=len(jj),
        n_obs=int(keep.sum()),
        block=pk[p]["block"],
        role="technical_description",
        donor_inference=False,
        registered=r["registered_diseases"],
        method=d,
    )
    (dest / "meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    (dest / "READY").touch()
    return int(keep.sum())


if __name__ == "__main__":
    for dest in out.glob("*/CHECKED"):
        f = dest.parent.name
        r = rows[f]
        p = primary(r)
        if p not in ("GEO/GSE307297", "GEO/GSE212837"):
            continue
        t = gs.get((p, fs[f]["gsm"]), {})
        j = J[p][0]
        if "Homo sapiens" != t.get("organism"):
            continue
        arm = (
            "case"
            if t["disease_raw"] in ("RA-ILD patient", "NASH")
            else "control"
            if t["disease_raw"].lower() in ("control", "healthy", "healthy control")
            else ""
        )
        print(
            f,
            emit(
                f,
                dict(
                    mode=j["suspension"],
                    donor="",
                    arm=arm,
                    tissue=j["tissue"],
                    filtered=False,
                    mode_evidence="curated " + j["job"],
                    clinical_evidence="GSM label",
                    pooling="unknown",
                ),
            ),
        )
