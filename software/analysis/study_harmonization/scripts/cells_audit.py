"""Cumulative QC audit. Count source observations once, not comparisons."""

from pathlib import Path
import csv, gzip, json, os, collections, sqlite3, sys, itertools, hashlib
import h5py, numpy as np, scipy.sparse as sp
from scipy.io import mmread
import scipy.io._fast_matrix_market as fmm

fmm.PARALLELISM = 2
root = Path(__file__).resolve().parents[1]


def phase(k):
    inputs = {
        "1": ("HIMO_SOURCE_REGISTRY", "source_registry"),
        "2": ("HIMO_DISCOVERY_COHORT", "discovery_cohort"),
        "3": ("HIMO_STUDY_ATLAS", "study_atlas"),
        "3b": ("HIMO_SHARED_CONTROLS", "shared_controls"),
        "3_final": ("HIMO_STUDY_HARMONIZATION", "study_harmonization"),
    }
    variable, folder = inputs[k]
    return Path(os.environ.get(variable, root.parent / folder))


phases = {"p3": phase("3"), "p3b": phase("3b"), "geo": root / "geo", "extra": root / "extra"}


def rows(f):
    with open(f, newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


db = sqlite3.connect(
    (phase("1") / "source_registry.sqlite").resolve().as_uri() + "?mode=ro&immutable=1", uri=True
)


def source(fid):
    if os.getenv("SC_CACHE") and (p := Path(os.environ["SC_CACHE"]) / (fid[:6] + ".h5ad")).exists():
        return p
    return Path(
        db.execute("select original_path from file_index where file_id=?", (fid,)).fetchone()[0]
    )


def flat(s):
    return s["categories"][:][s["codes"][:]] if isinstance(s, h5py.Group) else s[:]


def rec(job, b):
    return rows(phases[b] / "analysis" / job / "summary.tsv")[0]


def qc(z, genes):
    z.sum_duplicates()
    z.eliminate_zeros()
    n = z.sum(1).A1
    g = np.diff(z.indptr)
    mt = np.array([v.upper().startswith("MT-") for v in genes])
    assert mt.sum() > 0
    return (n >= 500) & (g >= 200) & (z[:, mt].sum(1).A1 <= n * 0.2)


def emphysema():
    old = collections.defaultdict(set)
    for j in ["Emp_immune", "Emp_nonimmune"]:
        r = rec(j, "p3b")
        with h5py.File(source(r["file_id"]), "r", locking=False) as f:
            assert "10.1016/j.immuni.2023.01.032" in f["uns/citation"][()].decode()
            o = f["obs"]
            a = f["raw/X"]
            z = sp.csr_matrix(
                (a["data"][:], a["indices"][:], a["indptr"][:]), shape=tuple(a.attrs["shape"])
            )
            mask = qc(z, [v.decode() for v in flat(f["raw/var/feature_name"])])
            assert mask.sum() == int(r["kept"])
            for key in o[o.attrs["_index"]][:][mask]:
                bc, num = key.rsplit(b"_", 1)
                assert bc not in old[int(num)]
                old[int(num)].add(bc)
    src = rows(root / "extra/analysis/Emphysema_lung/inputs.tsv")
    fresh = {}
    for q in src:
        nm = q["name"]
        if not nm.endswith("_matrix.mtx.gz"):
            continue
        k = nm.split("_")[1]

        def entry(t):
            return source(
                next(r["file_id"] for r in src if r["name"] == nm.replace("matrix.mtx", t))
            )

        with gzip.open(entry("barcodes.tsv")) as f:
            bar = np.array(f.read().splitlines())
        with gzip.open(entry("features.tsv"), "rt") as f:
            genes = [r.split("\t")[1].strip() for r in f]
        with gzip.open(entry("matrix.mtx")) as f:
            z = mmread(f).T.tocsr()
        ok = qc(z, genes)
        fresh[k] = set(bar[ok].tolist())
        assert len(fresh[k]) == ok.sum()
        print("emphysema", k, len(fresh[k]), flush=True)
    assert sum(map(len, fresh.values())) == int(rec("Emphysema_lung", "extra")["kept"])
    pairs = []
    for k, bar in sorted(old.items()):
        ov = sorted(((len(bar & x), c) for c, x in fresh.items()), reverse=True)
        assert ov[0][0] > 0.85 * len(bar) and ov[1][0] < 0.1 * len(bar), ov
        pairs.append(
            dict(
                sample_number=k,
                hca_library=ov[0][1],
                cxg=len(bar),
                hca=len(fresh[ov[0][1]]),
                both=ov[0][0],
                largest_unmatched=ov[1][0],
            )
        )
    assert len({r["hca_library"] for r in pairs}) == len(pairs) == 6
    a, b, c = [sum(r[k] for r in pairs) for k in ("cxg", "hca", "both")]
    return dict(
        doi="10.1016/j.immuni.2023.01.032",
        method="Exact 10x barcode within matched library after replaying QC in both sources",
        cxg=a,
        hca=b,
        both=c,
        union=a + b - c,
        cxg_only=a - c,
        hca_only=b - c,
        by_library=pairs,
    )


def ibd():
    both = []
    for job, b in [("CD_ileum", "p3"), ("CD_ibdverse", "p3b")]:
        with h5py.File(source(rec(job, b)["file_id"]), "r", locking=False) as f:
            o = f["obs"]
            ids = flat(o["donor_id"])
            sam = flat(o["sample_id"])
            mask = flat(o["tissue"]) == b"ileum"
            primary = o["is_primary_data"][:]
            if b == "p3":
                assert primary.all() and mask.all()
                d = set(ids)
                s = set(sam)
            else:
                for p in [True, False]:
                    ix = mask & (primary == p)
                    both.append(
                        dict(
                            primary=p,
                            shared_donors=len(d & set(ids[ix])),
                            shared_samples=len(s & set(sam[ix])),
                        )
                    )
    assert both[0]["shared_donors"] == both[0]["shared_samples"] == 0
    return both


def count(mapping):
    c = collections.Counter()
    for v in mapping.values():
        c[v[0]] += v[1]
    return {"cell": c["cell"], "nucleus": c["nucleus"], "total": sum(c.values())}


def main0():
    pool = {}
    contained = {}
    stats = {}
    pairs = collections.defaultdict(list)
    catalog = {}
    for b, p in phases.items():
        active = {}
        for r in rows(p / "analysis/summary.tsv"):
            name = r["job"]
            catalog[name] = r["source"]
            kind = r["suspension"]
            prefix = p / "analysis" / name
            q = rows(prefix / "qc.tsv")
            m = rows(prefix / "pseudobulk.tsv")
            if r["adjust"] == "paired":
                both = set.intersection(
                    *[
                        {x["pair"] for x in q if x["arm"] == a and int(x["kept"]) >= 100}
                        for a in ("case", "control")
                    ]
                )
            ctr = collections.Counter()
            sig = collections.defaultdict(list)
            for u in m:
                ctr[u["donor"]] += int(u["cells"])
                sig[u["donor"]].append((u["lineage"], int(u["cells"]), int(u["umi"])))
            nt = 0
            for x in q:
                d = x["donor"]
                n = int(x["kept"])
                assert ctr[d] == n
                if n < 100 or (r["adjust"] == "paired" and x["pair"] not in both):
                    continue
                nt += n
                k = (r["source"], x["pair"] if name == "AD_paired" and x["arm"] == "case" else d)
                val = (kind, n, sorted(sig[d]))
                if k in pool:
                    assert pool[k] == val, (name, k)
                    pairs[contained[k], name, kind].append(n)
                else:
                    pool[k] = val
                    contained[k] = name
                active[k] = val
            assert nt == int(r["case_cells"]) + int(r["control_cells"]), name
        stats[b] = count(active)
    assert [x["total"] for x in stats.values()] == [1784660, 3813870, 2043633, 797897]
    seen = collections.defaultdict(list)
    for k, v in pool.items():
        seen[(v[0], v[1], tuple(v[2]))].append(contained[k])
    hits = [j for j in seen.values() if len(j) > 1]
    oldjobs = {r["job"] for b in ("p3", "p3b") for r in rows(phases[b] / "analysis/summary.tsv")}
    old = count({k: v for k, v in pool.items() if contained[k] in oldjobs})
    print("same source", stats, count(pool), "old", old, "other signatures", hits[:10], flush=True)
    return dict(
        within_batch=stats,
        same_source_reuses=[
            dict(first=i, second=j, type=mode, records=len(x), observations=sum(x))
            for (i, j, mode), x in pairs.items()
        ],
        old_including_pulp=old,
        subtotal=count(pool),
        possible_unexpected_matching_signatures=hits,
    ), catalog


def main():
    a, c = main0()
    e = emphysema()
    i = ibd()
    assert e["cxg_only"] == 0 and e["both"] == 54082
    n = int(rec("Pulp", "p3b")["kept"])
    assert n == 4516

    def adjust(k):
        t = a["subtotal"]
        return {"cell": t["cell"] - k, "nucleus": t["nucleus"], "total": t["total"] - k}

    groups = []

    def group(jobs, note):
        jobs = jobs.split()
        groups.append(
            {"jobs": jobs, "projects": sorted(set(c[j] for j in jobs)), "interpretation": note}
        )

    group(
        "Emphysema_lung Emp_nonimmune Emp_immune",
        "One cohort, six matched lungs. Count HCA once only. Retain CXG fractions as alternative annotations, not independent replications.",
    )
    group(
        "CD_ileum CD_ibdverse CD_activity",
        "Shared donors among secondary observations only. Keep primary data. The two IBDverse analyses share donors.",
    )
    group(
        "AD_skin AD_paired",
        "Same lesional observations. Pair code in the case arm equals the original donor label.",
    )
    group(
        "CD_LP CD_EP CD_stroma",
        "Different sorting fractions within a study. Separate observations, no assumption of independent replication.",
    )
    group(
        "HS_skin_CD3neg HS_skin_CD4",
        "Related sorting fractions. Count cells separately, not independent patients.",
    )
    group(
        "PSO_skin_emigrating PSO_SEC_paired",
        "Shared matrices were screened before modeling. Count only retained sample arms, no inference of independent replication.",
    )
    group(
        "ENDO_scRNAseq_uterus ENDO_snRNAseq_uterus",
        "Separate cellular and nuclear measurements in the same study.",
    )
    group("MS_PBMC_138266 MS_CSF_138266", "Separate sample materials in the same study.")
    group(
        "IPF_lung_CD31 IPF_lung_CD45 IPF_lung_EPCAM SSc_ILD_lung_CD31 SSc_ILD_lung_CD45 SSc_ILD_lung_EPCAM",
        "One project with distinct sorted fractions and reused comparators within each fraction.",
    )
    a.update(
        qc="PASS",
        scope="QC-passing observations in eligible arms, including Pulp as descriptive. Counts are neither unique individuals nor a guarantee against unrecognized cross-study reuse. Not all cells contribute to every test.",
        methods=[
            "Join qc.tsv to pseudobulk.tsv and reconcile per-donor totals against arm totals. Require >=100 retained observations and both arms in paired analyses.",
            "Deduplicate repeated source and sample identifiers after confirming identical lineage-specific cell and UMI totals. Check remaining signatures for exact matches and resolve known cross-accession reuse independently.",
            "Count each cell or nucleus once across repeated control arms, age or activity splits and shared case arms. Do not add fine classes, CITE antibody readouts, subset or sensitivity analyses. Record cell and nucleus from suspension.",
            "Check IBD donor and sample keys against primary-data flags. Verify the lung duplicate by library-specific barcode intersections after replaying cell QC.",
        ],
        ibdverse_vs_ileum=i,
        lung_cross_repository_overlap=e,
        conservative_source_groups=groups,
        projects_by_job=c,
        report_including_pulp=adjust(e["both"]),
        descriptive_pulp_cells=n,
        report_excluding_pulp=adjust(e["both"] + n),
    )
    assert a["report_including_pulp"]["total"] == 8272398
    print(a["report_including_pulp"], a["report_excluding_pulp"])
    (root / "logs/cells_audit.json").write_text(json.dumps(a, indent=2, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()
