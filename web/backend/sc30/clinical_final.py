"""Attach explicit sample groups and sex only, using named profile indices and project-scoped re-coding."""

from pathlib import Path
import sys, os, csv, re, h5py, numpy as np, json, gzip, tempfile, shutil, collections
from concurrent.futures import ThreadPoolExecutor

W = Path(__file__).resolve().parent
B = W.parents[1]
D = B / "reference_atlas"
O = W / "clinical_final"
O.mkdir(exist_ok=True)


def table(f):
    return csv.DictReader((gzip.open if str(f).endswith(".gz") else open)(f, "rt"), delimiter="\t")


files = {r["file_id"]: r for r in table(B / "source_registry/tables/manifest.tsv")}
geo = {
    (r["project"], r["sample_id"]): r["sex"]
    for r in table(B / "cohort_inventory/inventory/geo_samples.tsv.gz")
}
M = {r["unit"]: r for r in table(D / "core/atlas.tsv")}
U = [r for r in table(B / "cellular_landscape/perstudy/units.tsv") if int(r["keep"])]
sample_counts = {}
by_id = collections.defaultdict(list)
by_file = collections.defaultdict(list)
for u in U:
    i = int(u["id"])
    by_id[i].append(u)
    if u["source"] == "incoming":
        by_file[u["file_id"]].append(u)
r = np.load(D / "release/analysis_rows.npy", mmap_mode="r")
print("Selection loaded")
with h5py.File(D / "release/HiMOHub.h5ad") as h:
    original = h["obs/row"][:][r]
print("Named row keys loaded")
samples = np.zeros(len(r), "i4")
sex = np.zeros(len(r), "i1")
sample_from = {}


def unit_slice(u):
    return slice(int(u["a"]), int(u["b"]))


def sexcode(s):
    return {"f": 1, "female": 1, "woman": 1, "m": 2, "male": 2, "man": 2}.get(
        str(s).strip().lower(), 0
    )


def names(obj, legacy=False):
    if legacy:
        return [k for k in obj.dtype.names]
    return list(obj.keys())


def readvec(f, key, idx):
    o = f["obs"]
    legacy = isinstance(o, h5py.Dataset)
    if legacy:
        aa = o[key][:][idx]
        if "uns/" + key + "_categories" in f:
            c = f["uns/" + key + "_categories"].asstr()[:]
            a = np.append(c, "")[aa.astype("i8")]
        else:
            a = aa.astype("U")
    else:
        ds = o[key]
        if isinstance(ds, h5py.Group):
            if "categories" in ds and "codes" in ds:
                cc = ds["categories"]
                c = cc.asstr()[:] if cc.dtype.kind in ("S", "O") else cc[:].astype("U")
                a = np.append(c, "")[ds["codes"][:][idx].astype("i8")]
            else:
                return None
        elif "__categories" in o and key in o["__categories"]:
            cc = o["__categories"][key]
            c = cc.asstr()[:] if cc.dtype.kind in ("S", "O") else cc[:].astype("U")
            a = np.append(c, "")[ds[:][idx].astype("i8")]
        else:
            a = ds.asstr()[:][idx] if ds.dtype.kind in ("S", "O") else ds[:][idx].astype("U")
    return np.asarray(a, dtype=object)


def h5obs(fid, path):
    with h5py.File(path, "r", locking=False) as f:
        o = f["obs"]
        legacy = isinstance(o, h5py.Dataset)
        choices = names(o, legacy)
        idx = np.concatenate([np.arange(int(u["a"]), int(u["b"])) for u in by_file[fid]])
        ix = original[idx]
        assert len(ix) == len(np.unique(ix))
        chosen = []
        fields = {k.lower().replace(" ", "").replace("_", ""): k for k in choices}
        for kind, candidates in [
            (
                "sample",
                [
                    "sampleid",
                    "biosampleid",
                    "sampleuuid",
                    "specimenid",
                    "specimen.specimenguid",
                    "sample",
                ],
            ),
            ("sex", ["sex", "biologicalsex", "donorsex"]),
        ]:
            key = next((fields[k] for k in candidates if k in fields), None)
            if not key:
                continue
            v = readvec(f, key, ix)
            if v is None:
                continue
            cats, idx0 = np.unique(v, return_inverse=True)
            idx0 = idx0.reshape(-1)
            if kind == "sex":
                sex[idx] = np.array([sexcode(k) for k in cats], dtype="i1")[idx0]
            else:
                if len(cats) > len(idx) / 2:
                    continue
                ids = {}
                codes = []
                for val in cats:
                    name = str(val).strip()
                    if name.lower() in (
                        "",
                        "na",
                        "n/a",
                        "not applicable",
                        "not available",
                        "unknown",
                        "nan",
                        "none",
                        "null",
                        "unspecified",
                        "unassigned",
                        "missing",
                        "-1",
                    ):
                        codes.append(0)
                    else:
                        codes.append(ids.setdefault(name, len(ids) + 1))
                samples[idx] = np.asarray(codes, "i4")[idx0]
            chosen.append(key)
        return chosen


def h5work(fid):
    path = Path(files[fid]["path"])
    if path.suffix.lower() == ".gz":
        with tempfile.TemporaryFile(dir=W) as tmp:
            with gzip.open(path, "rb") as f:
                shutil.copyfileobj(f, tmp, 8 << 20)
            tmp.seek(0)
            fields = h5obs(fid, tmp)
    else:
        fields = h5obs(fid, path)
    for u in by_file[fid]:
        sample_from[u["unit"]] = "H5AD " + ",".join(fields)
    return fields


def geoobs(u):
    meta = json.loads(
        (M[u["unit"]]["path"] and (D / M[u["unit"]]["path"] / "meta.json")).read_text()
    )
    text = " ".join(str(meta.get(k, "") or "") for k in ("source_name", "name", "member"))
    matches = set(re.findall(r"GSM\d+", text, re.I))
    if len(matches) != 1:
        return
    gsm = next(iter(matches)).upper()
    if (u["project"], gsm) not in geo:
        return
    samples[unit_slice(u)] = int(gsm[3:])
    sex[unit_slice(u)] = sexcode(geo[u["project"], gsm])
    sample_from[u["unit"]] = "GEO sample record"


for u in U:
    if u["source"] != "incoming" and u["project"].startswith("GEO/"):
        geoobs(u)
print("Geo done")
with ThreadPoolExecutor(6) as jobs:
    for x in jobs.map(h5work, sorted(by_file, key=lambda f: -int(files[f]["expected_bytes"]))):
        print("metadata", x)


def export(i):
    q = W / "qc" / f"{i}.npz"
    extra = O / f"{i}.npz"
    with np.load(q) as archive:
        d = archive["donor"]
        mt = archive["mt"]
        ng = archive["ng"]
        total = archive["total"]
    n = len(d)
    sm = np.zeros(n, "i4")
    sx = np.zeros(n, "i1")
    labels = {}
    missmt = 0
    for u in by_id[i]:
        a = int(u["local"])
        sl = slice(a, a + int(u["keep"]))
        ix = unit_slice(u)
        if M[u["unit"]]["has_mt"] != "True":
            mt[sl] = np.nan
            missmt += int(u["keep"])
        sx[sl] = sex[ix]
        names, inv = np.unique(samples[ix], return_inverse=True)
        # Reused text codes are not linked across H5AD source submissions.
        namespace = u["file_id"] if u["source"] == "incoming" else "GEO"
        nums = [0 if v == 0 else labels.setdefault((namespace, v), len(labels) + 1) for v in names]
        sm[sl] = np.asarray(nums, "i4")[inv.reshape(-1)]

    # Remove conflicting donor-sex or sample-sex assignments and pooled donor labels.
    def reject(x, target):
        tab = np.zeros((int(x.max()) + 1, 3), dtype=bool)
        tab[x, sx] = True
        marks = tab[:, 1:].all(1)
        marks[0] = False
        target[marks[x]] = 0

    reject(d, sx)
    reject(sm, sx)
    if len(labels):
        mixed = np.zeros(len(labels) + 1, "i4")
        pairs = np.unique(sm.astype("i8") * (int(d.max()) + 1) + d)
        vals = pairs[pairs % (int(d.max()) + 1) > 0] // (int(d.max()) + 1)
        np.add.at(mixed, vals, 1)
        sm[mixed[sm] > 1] = 0
        ids = np.unique(sm[sm > 0])
        assign = np.zeros(len(labels) + 1, "i4")
        assign[ids] = np.random.default_rng(4921 + i).permutation(np.arange(1, len(ids) + 1))
        sm = assign[sm]
    np.savez(extra, sample=sm, sex=sx, mt=mt)
    return dict(
        id=i,
        project=by_id[i][0]["project"],
        profiles=n,
        donor_profiles=int((d > 0).sum()),
        donors=int(d.max()),
        sample_profiles=int((sm > 0).sum()),
        samples=int(sm.max()),
        sex_profiles=int((sx > 0).sum()),
        female=int((sx == 1).sum()),
        male=int((sx == 2).sum()),
        mt_missing=missmt,
        median_mt_percent=round(float(np.nanmedian(mt)) * 100, 4) if np.isfinite(mt).any() else "",
        sample_source=" | ".join(
            sorted(set(sample_from[u["unit"]] for u in by_id[i] if u["unit"] in sample_from))
        ),
    )


with ThreadPoolExecutor(4) as t:
    rows = list(t.map(export, range(260)))
with (W / "clinical_final.tsv").open("w") as f:
    writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
for k in ("donor_profiles", "sample_profiles", "sex_profiles", "mt_missing"):
    print(k, sum(x[k] > 0 for x in rows), sum(x[k] for x in rows))
