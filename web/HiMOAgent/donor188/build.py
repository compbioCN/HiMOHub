"""Offline aggregate manifest. No row keys, per-record tokens or donor IDs are written."""

from collections import defaultdict, Counter
import csv, gzip, hashlib, json, os, re, sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REL = ROOT / "reference_atlas/release"
SC = ROOT / "backend/sc30"
PER = ROOT / "cellular_landscape/perstudy"
sys.path[:0] = [str(REL)]
from open_atlas import summary
import h5py
import numpy as np


def table(path):
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")


def selected(ds, rows):
    return np.concatenate(
        [
            ds[int(q[0]) : int(q[-1]) + 1][q - q[0]]
            for q in np.split(rows, np.flatnonzero(np.diff(rows) > 4096) + 1)
        ]
    )


def fingerprint(arr):
    return hashlib.sha256(arr.astype("<i4", copy=False).tobytes()).hexdigest()


def valid(s, project):
    text = " ".join(str(s).split()).casefold()
    bad = {
        "unknown",
        "other",
        "pooled",
        "nan",
        "na",
        "none",
        "",
        "n/a",
        "unassigned",
        "not available",
        "not applicable",
        "-1",
        "missing",
        "multiple",
        "pool",
        "mixed",
        "combined",
        "unidentified",
        "control",
        "case",
        "normal",
        "healthy",
        "patient",
        "donor",
        "disease",
        "unreported",
        "unspecified",
        "untreated",
        "undefined",
        "null",
        "no data",
        "not reported",
        "not provided",
        "n.d.",
    }
    project = project.casefold()
    return (
        text not in bad
        and text not in {project, project.rsplit("/", 1)[-1]}
        and not re.search(
            r"(?:gsm|gse|srr|srs|samn|samd|srr|srx|err|ers|e-mtab-|prjna)\d+|pooled|pool\b|^sample(?:$|[ _#-]|\d)|unknown|multiplet|doublet|^project|\b(?:mixed|mixture)\b",
            text,
        )
    )


def geo_label(i, record):
    if i == 81:
        keys = set(re.findall(r"\bPatient (\d+)\b", record["title"]))
        if len(keys) == 1:
            return "GEO title, explicit patient number", keys.pop()
        return None
    admissible = {
        "individual",
        "individual id",
        "donor id",
        "patient",
        "patient id",
        "subject identity",
        "subject id",
        "donor",
        "participant id",
    }
    candidates = set()
    for entry in json.loads(record["characteristics_json"] or "[]"):
        k, _, v = entry.partition(":")
        key = k.lower().strip().replace("_", " ")
        if key in admissible:
            candidates.add((key, v.strip()))
    if len(candidates) != 1:
        return None
    field, value = candidates.pop()
    return "GEO " + field, value


def h5_groups(path, idx):
    # Load just the metadata column used by reference atlas and subset to the named row keys.
    if path.suffix == ".gz" or not path.is_file():
        return None
    with h5py.File(path, "r", locking=False) as f:
        obs = f["obs"]
        if isinstance(obs, h5py.Dataset):
            return None
        name = next(
            (
                k
                for k in [
                    "donor_id",
                    "patient_id",
                    "Donor",
                    "individual",
                    "donor",
                    "patient",
                    "subject_id",
                    "DonorID",
                    "patientID",
                ]
                if k in obs
            ),
            None,
        )
        if not name:
            return None
        field = obs[name]
        if isinstance(field, h5py.Group) and "categories" in field and "codes" in field:
            cat = field["categories"]
            raw = field["codes"][:][idx]
        elif "__categories/" + name in obs:
            cat = obs["__categories/" + name]
            raw = field[:][idx]
        else:
            return None
        values = cat.asstr()[:] if cat.dtype.kind in "OS" else cat[:].astype("U")
        if raw.max() >= len(values) or raw.min() < -1:
            return None
        return "H5AD " + name, raw, values


def audit_source(i, project, units, donor, original, paths, links, geo):
    if not donor.any():
        return "no_donor_code", ""
    records = set()
    incoming = defaultdict(list)
    for u in units:
        a = int(u["local"])
        b = a + int(u["keep"])
        sel = donor[a:b]
        if not sel.any():
            continue
        if u["source"] == "incoming":
            incoming[u["file_id"]].append((a, b))
            continue
        key = links.get(u["unit"])
        rec = geo.get((project, key))
        if not rec:
            return "not_verified", ""
        candidate = geo_label(i, rec)
        if not candidate:
            return "not_verified", ""
        field, label = candidate
        if not valid(label, project) or label.casefold() == rec["sample_id"].casefold():
            return "not_verified", ""
        codes = np.unique(sel)
        if len(codes) != 1 or not codes[0]:
            return "not_verified", ""
        records.add((field, label.casefold(), int(codes[0])))
    for fid, parts in incoming.items():
        idx = np.concatenate([np.arange(a, b) for a, b in parts])
        d = donor[idx]
        result = h5_groups(paths[fid], original[idx])
        if result is None:
            return "not_verified", ""
        field, raw, values = result
        k = d > 0
        if (raw[k] < 0).any():
            return "not_verified", ""
        stride = int(d.max()) + 1
        for code in np.unique(raw[k].astype(np.int64) * stride + d[k]):
            j, local = divmod(int(code), stride)
            label = values[j].strip()
            if not valid(label, project):
                return "not_verified", ""
            records.add((field, label.casefold(), local))
    if (
        len(records) != len({r[1] for r in records})
        or len(records) != len({r[2] for r in records})
        or len(records) != int(donor.max())
        or len({r[0] for r in records}) != 1
    ):
        return "not_verified", ""
    return "verified", next(iter(records))[0]


def build():
    named = np.load(REL / "analysis_rows.npy", mmap_mode="r")
    assert len(named) == 23031807 and np.all(named[1:] > named[:-1])
    meta = list(table(SC / "clinical_final.tsv"))
    allunits = [u for u in table(PER / "units.tsv") if int(u["keep"])]
    paths = {
        u["file_id"]: Path(u["path"])
        for u in table(ROOT / "source_registry/tables/manifest.tsv")
        if u["file_id"] in incoming
    }
    eligible = {x["project"] for x in meta if int(x["donors"])}
    geo = {
        (x["project"], x["sample_id"]): x
        for x in table(ROOT / "source_registry/tables/geo_samples.tsv.gz")
        if x["project"] in eligible
    }
    links = {
        r["unit"]: r["geo_sample"] for r in table(ROOT / "clinical_groups/recovery/source_links.tsv")
    }
    mapping = {
        r["unit_id"]: r["gsm"] for r in table(ROOT / "reference_atlas/rescue/ibd_unit_map.tsv")
    }
    for u in table(ROOT / "reference_atlas/core/atlas.tsv"):
        if u["project"] == "GEO/GSE282122":
            links[u["unit"]] = mapping[Path(u["path"]).name]
    expected = defaultdict(dict)
    with summary() as db:
        for p, token, n in db.execute(
            "SELECT project,donor,SUM(n) FROM analysis_strata GROUP BY project,donor"
        ):
            expected[p][token] = n
    out = []
    unique = set()
    summed = Counter()
    with h5py.File(REL / "HiMOHub.h5ad", "r") as f:
        ids = f["obs/donor/categories"].asstr()[:]
        missing = int(np.flatnonzero(ids == "")[0])
        projects = f["obs/project/categories"].asstr()[:]
        for i, m in enumerate(meta):
            p = m["project"]
            units = [u for u in allunits if int(u["id"]) == i]
            assert i == int(m["id"]) and projects[i] == p
            rows = np.concatenate([named[int(u["a"]) : int(u["b"])] for u in units])
            assert len(rows) == int(m["profiles"]) and np.all(rows[1:] > rows[:-1])
            assert np.array_equal(
                np.cumsum([0] + [int(u["keep"]) for u in units[:-1]]),
                [int(u["local"]) for u in units],
            )
            assert np.all(selected(f["obs/project/codes"], rows) == i)
            for location in [
                PER / f"data/{i}/cell.npz",
                ROOT / f"single_cell/markers/data/{i}/cell.npz",
            ]:
                with np.load(location) as z:
                    assert np.array_equal(rows, z["row"])
            with np.load(SC / f"qc/{i}.npz") as z:
                d = z["donor"]
            with np.load(SC / f"clinical_final/{i}.npz") as z:
                s = z["sample"]
            for field, a in [("donor", d), ("sample", s)]:
                assert (
                    len(a) == len(rows)
                    and np.all(a >= 0)
                    and int((a > 0).sum()) == int(m[field + "_profiles"])
                )
                assert int(a.max()) == int(m[field + "s"]) and len(np.unique(a[a > 0])) == int(
                    a.max()
                )
            raw = selected(f["obs/donor/codes"], rows)
            assert raw.min() >= 0 and np.array_equal(raw == missing, d == 0)
            packed, counts = np.unique(
                raw.astype(np.int64) * (int(d.max()) + 1) + d, return_counts=True
            )
            observed = {ids[int(j) // (int(d.max()) + 1)]: int(n) for j, n in zip(packed, counts)}
            assert observed == expected[p] and len(observed) == len(packed) == int(d.max()) + int(
                (d == 0).any()
            )
            unique.update(set(observed) - {""})
            original = (
                selected(f["obs/row"], rows)
                if any(u["source"] == "incoming" for u in units)
                else None
            )
            status, source = audit_source(i, p, units, d, original, paths, links, geo)
            out.append(
                dict(
                    id=i,
                    profiles=len(rows),
                    status=status,
                    source=source,
                    linked=int((d > 0).sum()),
                    donor_codes=int(d.max()),
                    sample_profiles=int((s > 0).sum()),
                    samples=int(s.max()),
                    row_sha=fingerprint(rows),
                    donor_sha=fingerprint(d),
                    sample_sha=fingerprint(s),
                )
            )
            summed[status] += int((d > 0).sum())
    assert len(out) == 260 and len(unique) == 3643 and sum(summed.values()) == 15801573
    print(
        "reference atlas manifest",
        len(unique),
        "distinct source-linked donor codes",
        sum(x["donor_codes"] for x in out),
        "project–donor units",
    )
    print("Linked profiles by source", dict(summed))
    print("Projects by field", dict(Counter(x["source"] or x["status"] for x in out)))
    for i in [52, 68, 81, 204]:
        print(i, out[i]["status"], out[i]["source"], out[i]["donor_codes"], out[i]["linked"])
    (HERE / "audit.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    incoming = {
        u["file_id"]
        for u in table(PER / "units.tsv")
        if u["source"] == "incoming" and int(u["keep"])
    }
    build()
