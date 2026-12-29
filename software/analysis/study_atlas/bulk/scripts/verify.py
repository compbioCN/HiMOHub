"""Independent score and source audit. Internal use only. No person crosswalk output."""

from common import *
import re, json
from scipy.stats import rankdata, t, false_discovery_control

tables = {r["contrast"]: r for r in read("contrasts.tsv")}
members = read("work/samples.tsv")
ann = {r["feature"]: r["symbol"] for r in read("work/array_map.tsv") if r["platform"] == "GPL96"}
panel = {r["symbol"]: int(r["direction"]) for r in read(p2 / "design/frozen_panel.tsv")}


def matrix(g):
    with gzip.open(f"work/{g}.gz", "rt") as f:
        if g in [55235, 55457, 55584]:
            for line in f:
                if line.startswith("!series_matrix_table_begin"):
                    break
        h = next(f).rstrip().split("\t")
        body = [r.rstrip().split("\t") for r in f if not r.startswith("!") and r.strip()]
        return (
            [k.strip('"') for k in h[1:]],
            [r[0].strip('"') for r in body],
            np.array([r[1:] for r in body], float),
        )


def public_keys(g):
    keys = []
    for r in samples(g):
        if r["platform"] != "GPL96":
            continue
        m = re.search(r"patient\s+(.+?)\s*\(U133A\)", r["title"])
        if m:
            keys.append(re.sub("[^a-z0-9]", "", m[1].lower()))
    return set(keys)


checks = []
for g in (55235, 55457, 55584):
    header, genes, mat = matrix(g)
    ix = collections.defaultdict(list)
    for i, k in enumerate(genes):
        if k in ann:
            ix[ann[k]].append(i)
    xx = np.log2(mat + 1)
    z = np.stack([np.median(xx[i, :], axis=0) for i in ix.values()])
    for key, job in tables.items():
        if job["project"] != f"GEO/GSE{g}":
            continue
        x = [i for i in members if i["contrast"] == key]
        cols_ix = [header.index(i["sample_id"]) for i in x]
        assert cols_ix == [int(i["col"]) - 2 for i in x]
        sub = z[:, cols_ix]
        good = sub.var(axis=1, ddof=1) > 1e-12
        names = np.array(list(ix))[good]
        ranks = rankdata(sub[good], axis=0)
        score = (
            np.mean(
                [
                    (ranks[i] - 0.5) / len(names) * panel[k] - 0.5 * panel[k]
                    for i, k in enumerate(names)
                    if k in panel
                ],
                axis=0,
            )
            * 100
        )
        design = [np.ones(len(x)), [float(i["arm"] == "case") for i in x]]
        if g != 55235:
            design.extend([[float(i["age"]) for i in x], [float(i["sex"] == "M") for i in x]])
        X = np.asarray(design).T
        A = np.linalg.pinv(X)
        beta = A @ score
        residual = (score - X @ beta) / (1 - (X @ A).diagonal())
        se = np.linalg.norm(A[1] * residual)
        err = max(abs(beta[1] - float(job["score"])), abs(se - float(job["se"])))
        assert err < 1e-9
        checks.append(dict(contrast=key, n_genes=len(names), score=beta[1], se=se, max_error=err))
write("array_score_checks.tsv", checks)
left = public_keys(12021)
right = public_keys(55457)
arrays = dict(
    gse12021_gpl96_titles=len(left),
    gse55457_gpl96_titles=len(right),
    matching_title_codes=len(left & right),
)
h1, g1, m1 = matrix(89408)
h2, g2, m2 = matrix(97165)
assert len(set(g1)) == len(g1) and len(set(g2)) == len(g2)
idx = {s: i for i, s in enumerate(g1)}
ii = [j for j, s in enumerate(g2) if s in idx]
jj = [idx[g2[j]] for j in ii]
idxA = [j for j, k in enumerate(h1) if k.startswith("RA_tissue_")]
idxB = [j for j, k in enumerate(h2) if k.startswith("RA_pre_")]
assert (len(idxA), len(idxB)) == (152, 19)
A = m1[jj][:, idxA]
B = m2[ii][:, idxB]


def fingerprints(M):
    return set(hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for v in M.T)


def norm(M):
    w = np.log2(1 + M * 1e6 / M.sum(axis=0))
    w -= w.mean(axis=1, keepdims=True)
    w -= w.mean(axis=0)
    return w / np.linalg.norm(w, axis=0)


C = norm(A).T @ norm(B)
ra = dict(
    genes_common=len(jj),
    RA_GSE89408=len(idxA),
    baseline_GSE97165=len(idxB),
    exact_count_vectors=len(fingerprints(A) & fingerprints(B)),
    reciprocal_top=int(sum(C.argmax(axis=1)[C.argmax(axis=0)] == np.arange(C.shape[1]))),
    median_best_centered_r=float(np.median(C.max(axis=0))),
)
print(arrays, ra)
Path("logs/overlap.json").write_text(json.dumps(dict(array=arrays, rna=ra), indent=2) + "\n")
# Replace discovery synovial comparison, preserving UC and PSO estimates and the test on the new common gene universe
disc = q("select * from discovery")
focus = {d["symbol"] for d in disc if d["iut_bh"] < 0.05}
out = []
for j in [r for r in tables.values() if r["role"] == "ra_external"]:
    with gzip.open("work/" + j["contrast"] + ".de.tsv.gz", "rt") as f:
        rows = {r["symbol"]: r for r in csv.DictReader(f, delimiter="\t") if r["symbol"]}
    dd = [x for x in disc if x["symbol"] in rows]
    test = []
    for x in dd:
        r = rows[x["symbol"]]
        ef = np.sign([x["UC_colon_effect"], float(r["effect"]), x["PSO_lesion_effect"]])
        test.append(
            max(x["UC_colon_p"], float(r["p"]), x["PSO_lesion_p"]) if all(ef == ef[0]) else 1
        )
    adj = false_discovery_control(np.array(test))
    for x, a in zip(dd, adj):
        sym = x["symbol"]
        if sym not in focus:
            continue
        r = rows[sym]
        out.append(
            dict(
                contrast=j["contrast"],
                symbol=sym,
                common_genes=len(dd),
                original_ra_effect=x["RA_synovium_effect"],
                new_ra_effect=r["effect"],
                new_ra_fdr=r["fdr"],
                same_direction=int(np.sign(float(r["effect"])) == np.sign(x["RA_synovium_effect"])),
                replaced_iut_bh=a,
            )
        )
assert len(out) == 15
write("ra_validation.tsv", out)
