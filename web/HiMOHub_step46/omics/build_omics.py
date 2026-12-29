"""Build one read-only SQLite shard per contrast. Run offline with the Step 30 environment."""

from pathlib import Path
import json, sqlite3, os
import pandas as pd
from scipy import stats
import numpy as np
from multiprocessing import get_context
from contextlib import closing

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = ROOT / "HiMOHub_steps34"
OUTPUT = HERE / "data"
OUTPUT.mkdir(exist_ok=True)
PROJECTS = pd.read_table(ROOT / "HiMOHub_step44/release/coverage.tsv", keep_default_na=False)
PROJECTS = PROJECTS.drop_duplicates("project").set_index("project")


def publish(
    view, project, ident, label, df, method, caution, source, filters=(), url=None, details=None
):
    assert project in PROJECTS.index and len(df) and df.columns.is_unique
    assert not df.isna().any().any() and np.isfinite(df.select_dtypes("number")).all().all()
    reg = PROJECTS.loc[project]
    path = OUTPUT / (view + "_" + ident + ".db")
    temp = path.with_suffix(".build")
    with closing(sqlite3.connect(temp)) as db:
        db.execute("pragma journal_mode=OFF")
        db.execute("pragma synchronous=OFF")
        df.to_sql("results", db, if_exists="replace", index=False, chunksize=10000)
    os.replace(temp, path)
    meta = dict(
        view=view,
        source=source,
        method=method,
        caution=caution,
        filters=list(filters),
        dataset=dict(
            id=ident,
            label=label,
            idx=int(reg.idx),
            project=project,
            n=len(df),
            url=url or reg.source_url,
        ),
        details=details or {},
    )
    path.with_suffix(".json").write_text(json.dumps(meta, ensure_ascii=False))
    print(view, ident, len(df), flush=True)


def methyl_model(job):
    folder, s = job
    src = SOURCE / folder / "models" / (s.contrast + ".tsv.gz")
    mod = pd.read_table(
        src, usecols=["probe", "effect", "p"], float_precision="round_trip"
    ).set_index("probe")
    assert mod.index.is_unique and len(mod) == s.tested
    ar = ANNOTATION.join(mod, how="inner", sort=False)
    assert len(ar) == len(mod) and ar.pos.is_monotonic_increasing
    ar = ar[ar.groupby("group", sort=False).pos.transform("size") >= 3].copy()
    g = ar.groupby("group", sort=False)
    n = g.pos.size().to_numpy()
    first = np.r_[0, n.cumsum()[:-1]]
    ids = ar.group.to_numpy()[first]
    effect = ar.effect.to_numpy()
    p = ar.p.to_numpy()
    assert ((p >= 0) & (p <= 1)).all()

    # At least two probes with a common direction. Bonferroni partial conjunction
    # for each one-sided family, followed by a factor of two across directions.
    # Opposite-sign one-sided p values cannot contribute below the cap of one.
    def second(which):
        vals = np.where(which, p, 1.0)
        order = np.lexsort((vals, ar.group.to_numpy()))
        return vals[order[first + 1]]

    pos, neg = second(effect > 0), second(effect < 0)
    p_region = np.minimum(1, (n - 1) * np.minimum(pos, neg))
    q = stats.false_discovery_control(p_region)
    ann = ar.symbol.to_numpy()
    probes = ar.index.to_numpy()
    symbols = [
        " | ".join(dict.fromkeys(s for tag in ann[i : i + k] for s in tag.split("|") if s)) or "—"
        for i, k in zip(first, n)
    ]
    labels = [
        f"chr{k // 1000000}:{k % 1000000 * 1000 + 1}-{k % 1000000 * 1000 + 1000}" for k in ids
    ]
    df = pd.DataFrame(
        dict(
            region=labels,
            genes=symbols,
            median=g.effect.median().to_numpy(),
            cpgs=n,
            higher=np.add.reduceat((effect > 0).astype(int), first),
            lower=np.add.reduceat((effect < 0).astype(int), first),
            direction=np.select([pos < neg, pos > neg], ["Higher", "Lower"], "Tied"),
            p=p_region,
            q=q,
            chrom=["chr" + str(k // 1000000) for k in ids],
            probes=[" | ".join(probes[i : i + k]) for i, k in zip(first, n)],
        )
    )
    df = df.sort_values(["p", "region"], kind="stable")
    contrast = f"{s.case_label} vs {s.ref_label}"
    suffix = " · " + s.contrast.split("_")[1] if s.project == "GSE166373" else ""
    label = f"{s.project} · {s.tissue} · {contrast}{suffix}"
    units = f"{s.n1} pairs" if s.adjust == "pair" else f"{s.n1} vs {s.n0} specimens"
    adj = (
        "paired"
        if s.adjust == "pair"
        else ("unadjusted" if s.adjust == "none" else "adjusted for " + s.adjust.replace("+", ", "))
    )
    method = f"{contrast} ({units}, {adj}). Median probe difference on the {s.scale.replace('_', ' ')} scale in non-overlapping 1 kb GRCh37 bins with ≥3 tested CpGs. Limma probe P values support a region when ≥2 probes change in the same direction. Bonferroni partial conjunction in both directions, then BH over all eligible bins in this contrast."
    caution = "Direction refers to the strongest two-probe evidence and may differ from the median. Fixed bins do not define biological boundaries. Batch and cell composition may affect results."
    if s.q05 > 0.10 * s.tested:
        caution += " More than 10% of probe tests passed BH in this contrast."
    publish(
        "methylation",
        "GEO/" + s.project,
        s.contrast,
        label,
        df,
        method,
        caution,
        f"GEO {s.project} · {s.tissue} · GPL13534 reference probes · {s.tested:,} probe tests",
        ["Region q < 0.05", "Higher, q < 0.05", "Lower, q < 0.05"]
        + ["chr" + str(i) for i in range(1, 23)],
        details=dict(
            scale=s.scale,
            group1=s.case_label,
            group2=s.ref_label,
            n1=int(s.n1),
            n2=int(s.n0),
            adjustment=s.adjust,
        ),
    )


def methylation():
    global ANNOTATION
    a = pd.read_table(SOURCE / "methyl/autosome.tsv", keep_default_na=False)
    a["pos"] = a.chr37 * 1000000000 + a.pos37 - 1
    a["group"] = a.pos // 1000
    ANNOTATION = a.sort_values("pos").set_index("probe")[["pos", "group", "symbol"]]
    jobs = []
    from types import SimpleNamespace

    for folder in ("methyl", "more_methyl"):
        for x in pd.read_table(SOURCE / folder / "summary.tsv", keep_default_na=False).to_dict(
            "records"
        ):
            if "GEO/" + x["project"] in PROJECTS.index:
                jobs.append((folder, SimpleNamespace(**x)))
    assert len(jobs) == 95
    jobs.sort(key=lambda j: j[1].project != "GSE267170")
    with get_context("fork").Pool(4) as pool:
        list(pool.imap_unordered(methyl_model, jobs))


def coloc():
    fields = "gene ensembl model trait context term tissue_code cluster nsnps h0 h1 h2 h3 h4 qtl_p gwas_p qtl_lead gwas_lead eqtl_adjusted strict_support".split()
    raw = pd.read_table(
        ROOT / "HiMOHub_step5/genetic/coloc.tsv.gz",
        usecols=fields,
        keep_default_na=False,
        float_precision="round_trip",
        low_memory=False,
    )
    assert len(raw) == 905925 and (raw.h4 >= 0.8).sum() == 6585 and raw.strict_support.sum() == 2861
    assert np.allclose(raw[["h0", "h1", "h2", "h3", "h4"]].sum(axis=1), 1.0)
    assert (
        ((raw.h4 >= 0.8) & (raw.gwas_p < 5e-8) & (raw.eqtl_adjusted < 0.05))
        .eq(raw.strict_support)
        .all()
    )
    raw["gene"] = raw.gene.mask(raw.gene == "", raw.ensembl)
    print(raw.tissue_code.value_counts())
    for (model, trait), df in raw.groupby(["model", "trait"]):
        df = df.copy()
        df["strict"] = np.where(df.strict_support == 1, "Yes", "No")
        df["tissue"] = df.tissue_code.replace(
            {"ti": "Ileum", "blood": "Blood", "ct": "Colon", "r": "Rectum"}
        )
        title = {
            "IBD": "Inflammatory bowel disease",
            "UC": "Ulcerative colitis",
            "CD": "Crohn disease",
        }[trait]
        label = f"IBDverse · {title} · {model} eQTL"
        ident = trait + "_" + model
        method = "Original regional H0–H4 posteriors, ranked by H4. H3 supports distinct signals and H4 a shared signal. Strict support requires H4 ≥ 0.8, GWAS P < 5 × 10⁻⁸, adjusted eQTL P < 0.05 and a verified eQTL lead."
        caution = "H4 applies to the region. It cannot identify a causal variant or gene. Contexts may reuse donors and nearby genes can share a lead variant."
        publish(
            "coloc",
            "专题资源/IBDverse",
            ident,
            label,
            df.sort_values("h4", ascending=False, kind="stable"),
            method,
            caution,
            "IBDverse · BioStudies S-BSST2922 · " + trait + " GWAS and " + model + " eQTL",
            ["Strict support", "H4 ≥ 0.8", "H3 ≥ 0.8"] + sorted(df.tissue.unique()),
            url="https://www.ebi.ac.uk/biostudies/studies/S-BSST2922",
            details=dict(trait=trait, model=model),
        )


def atac():
    from scipy import sparse, io

    source = SOURCE / "extended"
    index = pd.read_table(source / "tables/synovium_atac.tsv").set_index("sample")
    allcounts = sparse.load_npz(source / "tables/synovium_counts.npz")
    np.testing.assert_array_equal(index.counts, allcounts.sum(1).A1)
    inputs = pd.read_table(ROOT / "HiMOHub_step37/regulation/atac_inputs.tsv")
    inputs = inputs[inputs.job.str.startswith("scATAC_243917_")].copy()
    assert inputs["sample"].is_unique and not inputs.duplicated(["donor", "job"]).any()
    assert set(inputs.arm) == {"case", "control"}
    peaks = pd.read_table(HERE / "cache/synovium-peaks.tsv")
    motifs = pd.read_table(HERE / "cache/synovium-tf.tsv")
    hits = io.mmread(HERE / "cache/synovium-matches.mtx").tocsr()
    assert hits.shape == (len(peaks), len(motifs)) and hits.data.min() == hits.data.max() == 1
    rows = index.index.get_indexer(inputs["sample"])
    assert min(rows) >= 0 and (index.iloc[rows].donor.values == inputs.donor.values).all()
    counts = allcounts[rows][:, peaks.i.values].toarray().astype(float)
    keep = counts.sum(axis=0) >= 20
    hits = hits[keep]
    counts = counts[:, keep]
    w = counts / counts.sum(axis=1)[:, None] * 1e6
    sig = np.log2(1 + w)
    # Match composition and pooled accessibility without using group labels.
    gc = pd.qcut(peaks.gc.values[keep], 20, labels=False, duplicates="drop")
    abundance = pd.qcut(w.mean(0), 10, labels=False)
    strata = gc * 10 + abundance
    centered = sig.T - pd.DataFrame(sig.T).groupby(strata).transform("mean").values
    sufficient = hits.sum(0).A1 >= 100
    hits = hits[:, sufficient]
    motifs = motifs.loc[sufficient].reset_index(drop=True).copy()
    motifs["peaks"] = hits.sum(0).A1.astype(int)
    scores = (hits.T @ centered) / motifs.peaks.values[:, None]
    assert np.isfinite(scores).all()
    inputs["index"] = np.arange(len(inputs))
    arms = {k: d.set_index("donor") for k, d in inputs.groupby("cell_type")}
    names = {
        "Bcell": "B cells",
        "Tcell": "T cells",
        "myeloid": "myeloid cells",
        "plasma": "plasma cells",
        "fibroblast": "fibroblasts",
        "endothelial": "endothelial cells",
        "NK": "NK cells",
    }

    def calculate(ident, comparison, ix, iy, paired):
        x = scores[:, ix]
        y = scores[:, iy]
        test = (
            stats.ttest_rel(x, y, axis=1)
            if paired
            else stats.ttest_ind(x, y, axis=1, equal_var=False)
        )
        ci = test.confidence_interval()
        df = motifs.copy()
        df["mean1"] = x.mean(1)
        df["mean2"] = y.mean(1)
        df["delta"] = df.mean1 - df.mean2
        df["lo"] = ci.low
        df["hi"] = ci.high
        df["p"] = test.pvalue
        df["q"] = stats.false_discovery_control(test.pvalue)
        label = "GSE243917 · " + comparison
        design = (
            f"Paired t tests across {len(ix)} donors"
            if paired
            else f"Welch tests across {len(ix)} vs {len(iy)} donors"
        )
        method = (
            f"{design}. Mean log₂(1 + CPM) at motif-bearing peaks minus the average in matched GC and accessibility strata. "
            f"Group 1 minus group 2 with 95% CI. BH across {len(df)} motifs with ≥100 matched peaks."
        )
        caution = "A motif accessibility difference is a proxy for TF activity. Related factors may share motifs. These data do not measure binding or transcription directly."
        src = f"GSE243917 · RA synovium · {len(inputs)} donor–lineage profiles · {hits.shape[0]:,} autosomal peaks · human_pwms_v2"
        publish(
            "atac",
            "GEO/GSE243917",
            ident,
            label,
            df.sort_values("p"),
            method,
            caution,
            src,
            ["BH q < 0.05", "Higher accessibility", "Lower accessibility"],
            details=dict(n1=len(ix), n2=len(iy), paired=int(paired)),
        )

    for k, a in arms.items():
        if k != "myeloid":
            b = arms["myeloid"]
            common = a.index.intersection(b.index)
            calculate(
                "myeloid_" + k,
                "Myeloid vs " + names[k],
                b.loc[common, "index"].values,
                a.loc[common, "index"].values,
                True,
            )
        calculate(
            "histology_" + k,
            names[k] + " · marked or band-like vs moderate infiltration",
            a.loc[a.arm == "case", "index"].values,
            a.loc[a.arm == "control", "index"].values,
            False,
        )


def metabolism():
    import hashlib
    from collections import defaultdict

    src = SOURCE / "metabolite"
    read = lambda f: pd.read_table(src / f, keep_default_na=False)
    meta = read("summary.tsv")
    observations = read("modelsamples.tsv.gz")
    ann = read("features.tsv.gz")
    raw = read("evidence.tsv.gz").merge(
        ann[["feature_key", "kegg", "display_label"]], on="feature_key", validate="m:1"
    )
    files = pd.read_table(SOURCE / "protein/files.tsv").set_index("id")
    pathways = {}
    members = defaultdict(set)
    compounds = {}
    aliases = defaultdict(set)
    for line in (HERE / "human_pathways.tsv").read_text().splitlines():
        k, v = line.split("\t")
        if k.startswith("hsa00") and k != "hsa00970":
            pathways[k[3:]] = v.removesuffix(" - Homo sapiens (human)")
    for line in (HERE / "compound_pathway.tsv").read_text().splitlines():
        k, v = line.split("\t")
        if v[5:] == "map" + v[-5:] and v[-5:] in pathways:
            members[v[-5:]].add(k[4:])
    for line in (HERE / "compounds.tsv").read_text().splitlines():
        k, v = line.split("\t")
        compounds[k] = v.split("; ")[0]
        for name in v.split("; "):
            if len(name) >= 5:
                aliases[name.casefold()].add(k)

    def match(x):
        if x.label_caution != "as_reported":
            return ""
        if x.kegg:
            return x.kegg if x.kegg in compounds else ""
        links = aliases[x.display_label.casefold()]
        return next(iter(links)) if len(links) == 1 else ""

    raw["cid"] = [match(x) for x in raw.itertuples()]
    for s in meta.itertuples():
        data = raw[(raw.contrast == s.contrast) & (raw.cid != "")].copy()
        data = data[~data.cid.duplicated(False) & ~data.profile_group.duplicated(False)]
        if len(data) < 3:
            continue
        design = observations[observations.contrast == s.contrast]
        assert design.analysis_key.is_unique
        archive = np.load(src / "input" / (s.file_id[:16] + ".npz"))
        values = pd.DataFrame(
            archive["values"], index=archive["feature_keys"], columns=archive["sample_keys"]
        )
        x = values.loc[data.feature_key, design.sample_key].values
        if s.unit == "subject_change":
            x = np.log2(values.loc[data.feature_key, design.followup_sample_key].values) - np.log2(
                x
            )
        elif s.scale == "log2_intensity":
            x = np.log2(x)
        cov = []
        if s.project.endswith("ST001639"):
            path = Path(files.loc[s.file_id, "path"])
            attrib = {}
            for line in path.read_text().splitlines():
                if line.startswith("SUBJECT_SAMPLE_FACTORS"):
                    cols = line.split("\t")
                    rec = dict(v.split("=", 1) for v in cols[4].split("; ") if "=" in v)
                    key = hashlib.sha256((s.project + "|" + cols[2]).encode()).hexdigest()[:16]
                    attrib[key] = rec
            cov = [
                [{"M": 1, "F": 0}[attrib[k]["Gender"]] for k in design.sample_key],
                [
                    {"current smoker": 1, "former smoker": 0}[attrib[k]["Smoking Status"]]
                    for k in design.sample_key
                ],
            ]
        X = np.column_stack([np.ones(len(design)), design.is_case, *cov])
        H = np.linalg.pinv(X)
        df = len(X) - X.shape[1]
        ranks = (stats.rankdata(x, axis=1) - 0.5) * 100 / len(X)
        np.testing.assert_allclose(ranks @ H[1], data.rank_effect, atol=1e-7)
        leverage = (X * H.T).sum(1)
        tests = []
        for pid, group in members.items():
            ix = data.cid.isin(group).values
            if ix.sum() < 3:
                continue
            y = ranks[ix].mean(0)
            coef = H @ y
            se = np.linalg.norm((y - X @ coef) * H[1] / (1 - leverage))
            if se < 1e-9:
                continue
            delta = coef[1]
            width = stats.t.ppf(0.975, df) * se
            p = 2 * stats.t.sf(abs(delta / se), df)
            selected = data[ix]
            ids = int((selected.kegg != "").sum())
            links = " | ".join(f"{r.cid} {r.display_label}" for r in selected.itertuples())
            mapping = "Source IDs" if ids == ix.sum() else "Name matching" if not ids else "Mixed"
            tests.append(
                dict(
                    pathway=pathways[pid],
                    map_id="map" + pid,
                    delta=delta,
                    lo=delta - width,
                    hi=delta + width,
                    p=p,
                    measured=int(ix.sum()),
                    source_ids=ids,
                    mapping=mapping,
                    compounds=links,
                )
            )
        if not tests:
            continue
        out = pd.DataFrame(tests).sort_values("p")
        out["q"] = stats.false_discovery_control(out.p)
        label = s.contrast.replace("_", " · ", 1).replace("_case_control", "").replace("_", " ")
        method = f"{s.direction} {s.n1} vs {s.n0} units. Mean within-compound percentile ranks over ≥3 measured compounds per KEGG reference map with a human counterpart. Group coefficient in percentile points, HC3 95% CI and BH within contrast."
        caution = "Compound assignments follow source IDs or unique exact name matches. Maps overlap. A higher score indicates relative abundance or change and cannot establish metabolic flux."
        if s.project.endswith("ST005390"):
            caution += " Injection order may be confounded with group."
        source = f"{s.project} · {data.tissue.iloc[0]} · {len(data)} unique mapped compounds · KEGG PATHWAY"
        publish(
            "metabolism",
            s.project,
            s.contrast,
            label,
            out,
            method,
            caution,
            source,
            ["BH q < 0.05", "Higher score", "Lower score"] + sorted(out.mapping.unique()),
            details=dict(n1=int(s.n1), n2=int(s.n0), unit=s.unit, scale=s.scale),
        )


def blood_atac():
    from scipy import io

    inputs = pd.read_table(ROOT / "HiMOHub_step37/regulation/atac_inputs.tsv")
    inputs = inputs[inputs.job.str.startswith("ATAC_282992_")].set_index("sample")
    archive = np.load(HERE / "cache/blood.npz")
    assert set(archive["samples"]) == set(inputs.index)
    inputs = inputs.loc[archive["samples"]]
    peaks = pd.read_table(HERE / "cache/blood-peaks.tsv")
    motifs = pd.read_table(HERE / "cache/blood-tf.tsv")
    hits = io.mmread(HERE / "cache/blood-matches.mtx").tocsr()
    assert hits.shape == (len(peaks), len(motifs)) and hits.data.min() == hits.data.max() == 1
    for subtype in ("CD4", "CD8"):
        ix = inputs.job.eq("ATAC_282992_" + subtype).values
        arm = inputs.arm.values[ix] == "case"
        x = archive["matrix"][ix][:, peaks.i.values]
        count = x.sum(0)
        keep = (count >= 0.1 * len(arm)) & (count <= 0.9 * len(arm))
        x = x[:, keep].astype(float) * 100
        m = hits[keep]
        gc = pd.qcut(peaks.gc.values[keep], 20, labels=False, duplicates="drop")
        strata = gc * 10 + pd.qcut(count[keep], 10, labels=False, duplicates="drop")
        centered = x.T - pd.DataFrame(x.T).groupby(strata).transform("mean").values
        ok = m.sum(0).A1 >= 100
        f = motifs.loc[ok].copy()
        f["peaks"] = m[:, ok].sum(0).A1.astype(int)
        scores = (m[:, ok].T @ centered) / f.peaks.values[:, None]
        depth = inputs.log_peaks.values[ix]
        X = np.column_stack([np.ones(len(arm)), arm, depth - depth.mean()])
        H = np.linalg.pinv(X)
        coeff = scores @ H.T
        sd = np.linalg.norm(((scores - coeff @ X.T) / (1 - (X * H.T).sum(1))) * H[1], axis=1)
        diff = coeff[:, 1]
        width = stats.t.ppf(0.975, len(arm) - 3) * sd
        f["delta"] = diff
        f["mean1"] = coeff[:, 0] + diff
        f["mean2"] = coeff[:, 0]
        f["lo"] = diff - width
        f["hi"] = diff + width
        f["p"] = 2 * stats.t.sf(abs(diff / sd), len(arm) - 3)
        f["q"] = stats.false_discovery_control(f.p)
        method = (
            f"Psoriatic arthritis vs healthy blood {subtype} T cells ({arm.sum()} vs {(~arm).sum()} donors). "
            "Summit occupancy at motif-bearing bins minus GC and prevalence matched averages, in percentage points. "
            f"Adjusted for log peak count, HC3 95% CI and BH over {len(f)} motifs."
        )
        caution = "Binary peak calls measure relative motif accessibility. Similar motifs are shared across TFs. These scores cannot establish binding or be pooled with synovial count scores."
        source = f"GSE282992 · blood {subtype} T cells · {len(centered):,} autosomal 200 bp bins · human_pwms_v2"
        publish(
            "atac",
            "GEO/GSE282992",
            "blood_" + subtype,
            f"GSE282992 · {subtype} T cells · PsA vs healthy",
            f.sort_values("p"),
            method,
            caution,
            source,
            ["BH q < 0.05", "Higher accessibility", "Lower accessibility"],
            details=dict(n1=int(arm.sum()), n2=int((~arm).sum()), paired=0),
        )
