"""GSE266616, paired inflamed minus adjacent ileum, reference atlas named profiles only."""

from collections import Counter
from pathlib import Path
import argparse, csv, gzip, hashlib, io, json, math, os, sys, zlib
from itertools import product

for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
from scipy import sparse as sp

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent))
from ileum362 import prepare as base
import ileum362 as mainfit

PANEL = ("S100A8", "S100A9", "IL1B")
# Gene-level values are donor means over 11 pairs, including zero contribution
# outside the relevant support, never a substitution for unobserved expression.
FIELDS = (
    "mean1",
    "mean2",
    "composition",
    "within",
    "one_sided",
    "sparse",
    "sensitive_composition",
    "sensitive_within",
)
NPAIRS = 11
SIGNS = list(product((-1, 1), repeat=NPAIRS))


def canonical_lineages():
    db = base.summary()
    try:
        counts = dict(db.execute("select lineage, n from analysis_lineages"))
        assert len(counts) == 33 and sum(counts.values()) == 23031807
    finally:
        db.close()
    known = {
        r["lineage"]: r["label"]
        for r in base.rows(base.S8 / "release/lineages.tsv")
        if r["lineage"] in counts
    }
    assert known.keys() == counts.keys() and "Other" not in known
    assert len(set(known.values())) == len(known)
    return known


def collect():
    base.inventory()
    files, gsms, hashes = base.primary()
    vocab = base.match_units(files, gsms)
    pairs, regions, paired = base.strata(gsms)
    old = mainfit.summary()
    assert hashes == old["geo_headers_sha256"] and len(pairs) == old["paired_donors"] == 11
    known = canonical_lineages()
    index = {k: i for i, k in enumerate(known)}
    cluster_to_lineage = {k: index[r["lineage"]] for k, r in base.allowed_clusters().items()}
    labels = np.array([s["gene"] for s in base.rows(base.S8 / "core/genes.tsv")])
    eligible = np.array(
        [s["gene"] for s in base.rows(base.S42 / "newde/matrices/new51_ileum/genes.tsv")]
    )
    mask = np.isin(labels, eligible)
    assert (
        np.array_equal(labels[mask], eligible) and len(eligible) == old["jointly_measured"] == 23229
    )
    assays = list(csv.DictReader(io.StringIO(mainfit.tests_tsv().decode()), delimiter="\t"))
    genes = [r["gene"] for r in assays]
    assert len(genes) == old["tested"] == len(set(genes)) == 15771
    assert set(genes) <= set(eligible) and set(PANEL) <= set(genes)
    geneids = {g: i for i, g in enumerate(labels)}
    ids = np.array([geneids[g] for g in genes])
    sizes = np.zeros((11, 2, len(known)), dtype="i8")
    depth = np.zeros_like(sizes)
    totals = np.zeros((11, 2, len(known), len(genes)), dtype="f8")
    records = []
    mins = []
    common = np.ones(len(labels), bool)
    max_error = 0.0
    for j, pair in enumerate(pairs):
        for a, region in enumerate(base.ARMS):
            s = pair[region]
            key = s["unit"]
            ix = s["ix"]
            assert len(ix) == s["n"] == len(np.unique(ix)) and ix.min() >= 0
            x = sp.load_npz(s["matrix"]).tocsr()[ix]
            assert np.issubdtype(x.dtype, np.integer) and x.data.min() >= 0
            assert np.array_equal(x.sum(axis=1, dtype="i8").A1, s["totals"])
            mapping = np.load(base.S8 / "core/units" / key / "genes.npy")
            good = np.flatnonzero(mapping >= 0)
            assert x.shape[1] == len(mapping) and mapping[good].max() < len(labels)
            covered = np.zeros(len(labels), dtype=bool)
            covered[mapping[good]] = True
            common &= covered
            assert np.all(covered[mask])
            # Put measured genes in the common atlas order, including multiple
            # source features per gene, before the per-cell denominator is formed.
            positions = good[mask[mapping[good]]]
            transform = sp.csr_matrix(
                (np.ones(len(positions), "i8"), (positions, mapping[positions])),
                shape=(x.shape[1], len(labels)),
            )
            m = x @ transform
            del x
            counts = m.sum(axis=1, dtype="i8").A1
            assert counts.min() > 0
            mins.append(int(counts.min()))
            by_class = np.array([cluster_to_lineage[vocab["cluster"][c]] for c in s["clusters"]])
            group = sp.csr_matrix(
                (np.ones(s["n"], "i8"), (by_class, np.arange(s["n"]))), shape=(len(known), s["n"])
            )
            raw = (group @ m).toarray()
            sizes[j, a] = group.sum(1).A1
            depth[j, a] = raw.sum(1)
            assert sizes[j, a].sum() == s["n"] and np.array_equal(group @ counts, depth[j, a])
            # Compare to the archived per-unit pseudobulk by lineage, not merely in total.
            path = base.S9 / "pseudobulk" / key
            tab = base.rows(Path(str(path) + ".tsv"))
            archived = sp.load_npz(str(path) + ".npz")
            assert all(
                r["unit"] == key
                and r["donor"] == s["code"]
                and r["project"] == base.PROJECT
                and r["scale"] == "counts"
                for r in tab
            )
            class_sum = sp.csr_matrix(
                (
                    np.ones(len(tab), "i8"),
                    ([index[r["lineage"]] for r in tab], [int(r["unit_row"]) for r in tab]),
                ),
                shape=(len(known), len(tab)),
            )
            assert np.array_equal(class_sum @ np.array([int(r["n"]) for r in tab]), sizes[j, a])
            assert np.array_equal((class_sum @ archived).toarray()[:, mask], raw[:, mask])
            records.append(raw.sum(0)[mask])
            # The statistic is the arithmetic mean of 10,000 * x / common mapped
            # counts across cells. Do not substitute aggregate-library log CPM.
            weights = 10000.0 / counts
            normalized = (group.multiply(weights) @ m).toarray()
            assert np.allclose(normalized.sum(1), 10000 * sizes[j, a], atol=1e-7, rtol=1e-12)
            target = m.T @ weights / s["n"]
            max_error = max(max_error, float(np.max(abs(normalized.sum(0) / s["n"] - target))))
            totals[j, a] = normalized[:, ids]
            del m, archived
    assert max_error < 1e-8 and np.array_equal(common, mask)
    assert (
        hashlib.sha256(np.asarray(records, dtype="<i4").tobytes()).hexdigest()
        == old["input_counts_sha256"]
    )
    assert sizes[:, 1].sum() == 28896 and sizes[:, 0].sum() == 31953
    return known, genes, sizes, depth, totals, min(mins), max_error


def exact_numerators(x):
    # Python integers allow exact ties. Each row is the vector for one donor.
    observed = [abs(sum(v)) for v in zip(*x)]
    global_observed = sum(v * v for v in observed)
    n = [0] * len(observed)
    overall = 0
    for signs in SIGNS:
        values = [abs(sum(s * v for s, v in zip(signs, col))) for col in zip(*x)]
        for i, (v, t) in enumerate(zip(values, observed)):
            n[i] += v >= t
        overall += sum(v * v for v in values) >= global_observed
    return np.array(n, dtype=int), overall


def paired_exact(delta):
    # Scale finite binary64 values to a common denominator without rounding
    # sign-permuted sums. Used only for the two decomposition terms in PANEL.
    args = [[float(v).as_integer_ratio() for v in z] for z in delta]
    scale = max(d for z in args for x, d in z)
    data = [[x * (scale // d) for x, d in z] for z in args]
    return exact_numerators(data)[0]


def holm(n):
    order = np.argsort(n, kind="stable")
    ranked = np.minimum(np.maximum.accumulate(n[order] * np.arange(len(n), 0, -1)), len(SIGNS))
    return ranked[np.argsort(order)] / len(SIGNS)


def composition(known, sizes, depth):
    present = sizes > 0
    both = present.all(axis=1)
    qualified = ((sizes >= 20) & (depth >= 10000)).all(axis=1)
    absent = ~present.any(axis=1)
    oneside = present.sum(axis=1) == 1
    observed = np.flatnonzero(present.any(axis=(0, 1)))
    assert len(observed) == 19
    n = sizes.sum(axis=2)
    denominator = math.lcm(*[int(x) for x in n.ravel()])
    changes = [
        [
            int(sizes[i, 1, j]) * (denominator // int(n[i, 1]))
            - int(sizes[i, 0, j]) * (denominator // int(n[i, 0]))
            for j in observed
        ]
        for i in range(11)
    ]
    assert all(sum(row) == 0 for row in changes)
    numer, global_n = exact_numerators(changes)
    adjusted = holm(numer)
    pct = sizes / n[:, :, None] * 100
    diff = pct[:, 1] - pct[:, 0]
    assert np.allclose(
        diff[:, observed], [[v * 100 / denominator for v in row] for row in changes], atol=1e-12
    )
    rows = []
    detailed = []
    lookup = {int(i): j for j, i in enumerate(observed)}
    for k, (lineage, name) in enumerate(known.items()):
        active = k in lookup
        j = lookup.get(k)
        a, b = pct[:, 1, k], pct[:, 0, k]
        r = dict(
            lineage=lineage,
            label=name,
            status="observed" if active else "not_observed",
            inflamed_profiles=int(sizes[:, 1, k].sum()),
            adjacent_profiles=int(sizes[:, 0, k].sum()),
            donors_1=int(present[:, 1, k].sum()),
            donors_2=int(present[:, 0, k].sum()),
            both=int(both[:, k].sum()),
            eligible=int(qualified[:, k].sum()),
            sparse_pairs=int((both[:, k] & ~qualified[:, k]).sum()),
            one_sided_pairs=int(oneside[:, k].sum()),
            neither=int(absent[:, k].sum()),
            mean_inflamed_pct=float(a.mean()),
            mean_adjacent_pct=float(b.mean()),
            delta_pp=float((a - b).mean()),
            median_delta_pp=float(np.median(a - b)),
            pairs_higher=int((a > b).sum()),
            pairs_lower=int((a < b).sum()),
            pairs_equal=int((a == b).sum()),
            p=float(numer[j] / len(SIGNS)) if active else None,
            holm=float(adjusted[j]) if active else None,
        )
        assert r["both"] + r["one_sided_pairs"] + r["neither"] == 11
        rows.append(r)
        for i in range(11):
            support = (
                "eligible"
                if qualified[i, k]
                else "sparse"
                if both[i, k]
                else "one_sided"
                if oneside[i, k]
                else "not_observed"
            )
            detailed.append(
                dict(
                    pair=f"P{i + 1:02d}",
                    lineage=lineage,
                    label=name,
                    profiles_1=int(sizes[i, 1, k]),
                    profiles_2=int(sizes[i, 0, k]),
                    total_1=int(n[i, 1]),
                    total_2=int(n[i, 0]),
                    pct_1=float(a[i]),
                    pct_2=float(b[i]),
                    delta_pp=float(a[i] - b[i]),
                    support=support,
                )
            )
    assert abs(sum(row["delta_pp"] for row in rows)) < 1e-12
    return (
        rows,
        detailed,
        observed,
        dict(
            global_p=global_n / len(SIGNS),
            global_count=global_n,
            global_squared_norm=float(np.square(diff.mean(0)).sum()),
            holm05=int((adjusted < 0.05).sum()),
        ),
        qualified,
        both,
        oneside,
    )


def decompose(sizes, totals, qualified, both, oneside, genes, observed):
    # Work one donor at a time. By definition only selected observed classes
    # can have a nonzero contribution. An absent expression mean is undefined.
    ng = len(genes)
    panel_ix = [genes.index(g) for g in PANEL]
    values = np.zeros((ng, len(observed), len(FIELDS)), dtype="f8")
    per_pair = np.zeros((11, len(PANEL), len(FIELDS)), dtype="f8")
    max_error = 0.0
    max_sensitive_error = 0.0
    for i in range(11):
        n = sizes[i]
        p = n / n.sum(1)[:, None]
        y = np.divide(
            totals[i], n[:, :, None], out=np.full_like(totals[i], np.nan), where=n[:, :, None] > 0
        )
        # Mean contribution per observed cell in each tissue, by lineage.
        contribution = totals[i] / n.sum(1)[:, None, None]
        delta = contribution[1] - contribution[0]
        assert np.all(np.isnan(y[n == 0]))
        b = both[i]
        c = (p[1, b] - p[0, b])[:, None] * (y[1, b] + y[0, b]) / 2
        w = (p[1, b] + p[0, b])[:, None] * (y[1, b] - y[0, b]) / 2
        assert np.isfinite(c).all() and np.isfinite(w).all()
        primary = qualified[i]
        weak = b & ~primary
        assert not np.any(primary & ~b) and not np.any(b & oneside[i])
        z = np.zeros((len(n[0]), ng, len(FIELDS)))
        z[:, :, 0] = contribution[1]
        z[:, :, 1] = contribution[0]
        z[primary, :, 2] = c[primary[b]]
        z[primary, :, 3] = w[primary[b]]
        z[oneside[i], :, 4] = delta[oneside[i]]
        z[weak, :, 5] = delta[weak]
        z[b, :, 6] = c
        z[b, :, 7] = w
        max_error = max(max_error, float(np.max(np.abs(delta - z[:, :, 2:6].sum(2)))))
        max_sensitive_error = max(
            max_sensitive_error, float(np.max(np.abs(delta - z[:, :, 6:].sum(2) - z[:, :, 4])))
        )
        values += z[observed, :, :].transpose(1, 0, 2) / 11
        per_pair[i] = z[:, panel_ix, :].sum(0)
    assert max(max_error, max_sensitive_error) < 1e-10
    # These three genes were selected for exploratory inspection after S362.
    # The prespecified six tests have a separate family from the original fit.
    numer = paired_exact(per_pair[:, :, 2:4].reshape(11, 6))
    adjusted = holm(numer)
    tests = {}
    details = []
    for g, symbol in enumerate(PANEL):
        item = {}
        for m, k in enumerate(("composition", "within")):
            j = 2 * g + m
            item[k + "_p"] = float(numer[j] / len(SIGNS))
            item[k + "_holm"] = float(adjusted[j])
            item[k + "_positive"] = int((per_pair[:, g, 2 + m] > 0).sum())
            item[k + "_negative"] = int((per_pair[:, g, 2 + m] < 0).sum())
        tests[symbol] = item
        for j, p in enumerate(per_pair[:, g]):
            details.append(
                dict(gene=symbol, pair=f"P{j + 1:02d}", total=p[0] - p[1], **dict(zip(FIELDS, p)))
            )
    return values, details, tests, max_error, max_sensitive_error


def release():
    known, genes, sizes, depth, totals, minimum, max_cell_error = collect()
    comps, details, observed, global_info, qualified, both, oneside = composition(
        known, sizes, depth
    )
    estimates, terms, tests, err, err2 = decompose(
        sizes, totals, qualified, both, oneside, genes, observed
    )
    rows = [c for c in comps if c["status"] == "observed"]
    assert len(rows) == len(observed) == 19
    chunks = []
    offsets = []
    start = 0
    for j in range(0, len(genes), 64):
        block = zlib.compress(estimates[j : j + 64].astype("<f8").tobytes(), level=6)
        offsets.append([start, len(block), hashlib.sha256(block).hexdigest()])
        chunks.append(block)
        start += len(block)
    metadata = dict(
        model="GSE266616_TI_inflamed_vs_adjacent_S367",
        parent_model=mainfit.KEY,
        source=mainfit.SOURCE,
        study="GEO/GSE266616",
        site="Terminal ileum",
        population="All named profiles",
        case="Inflamed",
        ref="Adjacent to inflamed",
        donors=11,
        n1=11,
        n2=11,
        profiles_1=28896,
        profiles_2=31953,
        profiles=60849,
        permutations=2048,
        all_lineages=33,
        observed_lineages=19,
        unobserved_lineages=14,
        detection_rule="At least one named profile in the 22 paired samples",
        global_test="Sum of squared mean paired differences in percentage points",
        composition_test="Exact two-sided within-donor swaps of entire composition vectors",
        composition_correction="Holm over 19 observed lineages",
        effect_unit="mean per-cell counts per 10,000 common-panel counts",
        min_profiles=20,
        min_counts=10000,
        common_genes=23229,
        tested_genes=15771,
        min_observed_cell_depth=minimum,
        primary_reconstruction_error=err,
        sensitivity_reconstruction_error=err2,
        direct_cell_error=max_cell_error,
        sensitivity="Both sides observed, without depth or size minima",
        panel=list(PANEL),
        component_tests=6,
        component_correction="Holm over 2 components x 3 selected genes",
        **global_info,
    )
    manifest = dict(
        summary=metadata,
        composition=comps,
        fields=FIELDS,
        tests=tests,
        genes=genes,
        offsets=offsets,
        block_size=64,
        file_size=start,
    )
    files = {
        "data367.bin": b"".join(chunks),
        "index367.json.gz": gzip.compress(base.encode(manifest), compresslevel=6, mtime=0),
        "composition367.tsv": base.table(comps),
        "donors367.tsv": base.table(details),
        "examples367.tsv": base.table(terms),
        "audit367.json": base.encode(metadata),
    }
    print("Global and QC", metadata["global_p"], metadata["holm05"], err, err2)
    for symbol in PANEL:
        v = estimates[genes.index(symbol)]
        print(symbol, dict(zip(FIELDS, np.round(v.sum(0), 5))), tests[symbol])
        for j, r in enumerate(rows):
            if r["lineage"] in ("MonoMac", "Neutrophil", "Epithelial"):
                print(r["lineage"], np.round(v[j], 4))
    return files


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Audit assertions required")
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    for name, data in release().items():
        if args.write:
            (D / name).write_bytes(data)
        assert (D / name).read_bytes() == data
        print(name, len(data), hashlib.sha256(data).hexdigest())
