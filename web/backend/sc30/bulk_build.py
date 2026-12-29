"""Export anonymous, analysis-unit expression for precisely the 274 released program discovery bulk comparisons."""

from pathlib import Path
import csv, json, collections, gzip, os
import numpy as np

W = Path(__file__).resolve().parent
B = W.parents[1] / "program_discovery/evaluation/bulk"
P = W.parents[1] / "cellular_landscape/omics"
O = W / "bulk"
O.mkdir(exist_ok=True)


def rd(name):
    with (B / (name + ".tsv")).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


source = {s["idx"]: s["transform"] for s in rd("source")}
meta = json.loads((P / "bulk.json").read_text())
assert len(meta) == 274 and len(set(s["project"] for s in meta)) == 226
model = {r["key"]: r for r in meta}
m = collections.defaultdict(list)
for s in rd("model_units"):
    m[s["idx"]].append(s)
info = {}


def scale(r):
    if r["assay"] in ["counts", "RSEM"]:
        return "TMM log2 CPM (prior count 2)"
    if r["assay"] == "normalized":
        return "log2(TPM + 1)"
    return {
        "source_log": "Source log intensity",
        "log2(x+1)": "log2(intensity + 1)",
        "source_units": "Source intensity",
        "asinh_log2": "asinh(intensity) / ln(2)",
        "discovery_cohort": "log2 signal",
    }[source.get(r["idx"], "discovery_cohort")]


def one(r):
    idx = r["idx"]
    key = "b" + idx
    desc = model[key]
    root = B / "expr" / idx
    genes = root.with_suffix(".genes").read_text().splitlines()
    samples = root.with_suffix(".samples").read_text().splitlines()
    assert len(set(genes)) == len(genes) and len(set(samples)) == len(samples)
    assert not any(g.startswith(("=", "+", "-", "@")) or "\t" in g for g in genes)
    mat = np.memmap(
        root.with_suffix(".f32"), dtype="<f4", mode="r", shape=(len(samples), len(genes))
    )
    assert np.isfinite(mat).all() and desc["project"] == r["project"]
    paired = r["covariates"] == "pair"
    col = "pair" if paired else "patient" if r["unit"].endswith("aggregated") else "sample"
    groups = collections.defaultdict(list)
    for s in m[idx]:
        groups[(s["arm"], s[col])].append(samples.index(s["sample"]))
    assert len(groups) == int(r["n1"]) + int(r["n0"])
    assert sum(k[0] == "case" for k in groups) == int(r["n1"])
    k = list(groups)
    rng = np.random.default_rng(1017 + len(info))
    # Use separate, local, unordered identifiers. A paired analysis uses the same local index in each arm.
    refs = [label for kind, label in k if kind == "control"]
    cases = [label for kind, label in k if kind == "case"]
    rng.shuffle(refs)
    if paired:
        assert set(refs) == set(cases)
        cases = refs
    else:
        rng.shuffle(cases)
    order = [("control", v) for v in refs] + [("case", v) for v in cases]
    names = ["R%04d" % (v + 1) for v in range(len(refs))] + [
        "C%04d" % (v + 1) for v in range(len(cases))
    ]
    y = np.asarray([np.mean(mat[groups[entry]], axis=0, dtype="d") for entry in order])
    # Only already published gene symbols, no source sample or patient identifiers.
    assert y.shape[0] == desc["case"] + desc["ref"]
    with np.load(P / "cache" / (key + ".npz")) as z:
        use = {g: j for j, g in enumerate(genes)}
        jj = np.asarray([use[s.decode() if isinstance(s, bytes) else str(s)] for s in z["gene"]])
        dr = np.max(abs(z["reference_mean"] - y[: len(refs), jj].mean(0)))
        dc = np.max(abs(z["case_mean"] - y[len(refs) :, jj].mean(0)))
        assert max(dr, dc) < 1e-7, (key, dr, dc)
    np.save(O / (key + ".npy"), np.ascontiguousarray(y.T))
    (O / (key + ".genes")).write_text("\n".join(genes) + "\n")
    info[key] = dict(
        key=key,
        project=desc["project"],
        case=r["group1"],
        reference=r["group0"],
        n_case=len(cases),
        n_reference=len(refs),
        paired=paired,
        method=desc["method"],
        scale=scale(r),
        assay=desc["assay"],
        unit=desc["unit"],
        platform=r["platform"],
        genes=len(genes),
        verified=len(jj),
        max_delta=float(max(dr, dc)),
        aggregated=any(len(g) > 1 for g in groups.values()),
    )


for r in rd("contexts"):
    one(r)
assert set(info) == set(model)
(O / "manifest.json").write_text(json.dumps(info))
with (W / "bulk_coverage.tsv").open("w") as f:
    t = csv.DictWriter(
        f, fieldnames=list(next(iter(info.values())).keys()), delimiter="\t", lineterminator="\n"
    )
    t.writeheader()
    t.writerows(info.values())
print(
    len(info),
    len(set(r["project"] for r in info.values())),
    sum(r["n_case"] + r["n_reference"] for r in info.values()),
    sum(r["paired"] for r in info.values()),
    sum(r["verified"] for r in info.values()),
    max(r["max_delta"] for r in info.values()),
)
