from p_scan import *
import numpy as np, scipy.stats as st, math, warnings

warnings.filterwarnings("ignore", category=RuntimeWarning)
Q = collections.defaultdict(list)
for r in files:
    Q[r["code"]].append(r)
store = []
ds = []
refs = []
obs = []
quality = []


def val(x):
    try:
        return float(x)
    except:
        return np.nan


def adjust(x):
    return st.false_discovery_control(np.asarray(x, dtype=float))


def fit(
    key,
    k,
    dx,
    mod,
    tis,
    alt,
    ref,
    scale,
    Y,
    features,
    ids,
    group,
    unit="sample",
    cov=None,
    genes=None,
    paired=False,
    note="",
):
    assert (
        len(ids) == len(group)
        and len(set(ids)) == len(ids)
        and Y.shape == (len(ids), len(features))
    ), key
    assert len(set(features)) == len(features), (key, len(set(features)), len(features))
    g = np.array(group, float)
    Cov = {} if cov is None else cov
    X = np.column_stack([np.ones(len(g)), g, *Cov.values()])
    if paired:
        X = X[:, :1]
    assert np.isfinite(X).all() and np.linalg.matrix_rank(X) == X.shape[1]
    n1, n0 = (len(ids), len(ids)) if paired else (int(g.sum()), int((1 - g).sum()))
    assert min(n1, n0) >= 3
    good = []
    masks = collections.defaultdict(list)
    for j, v in enumerate(np.isfinite(Y).T):
        masks[v.tobytes()].append(j)
    for raw, jj in masks.items():
        use = np.frombuffer(raw, dtype=bool)
        a = X[use]
        y = Y[use][:, jj]
        case = int(g[use].sum())
        ctrl = len(y) - case
        if paired:
            case = ctrl = len(y)
        if (
            case < max(3, 0.6 * n1)
            or ctrl < max(3, 0.6 * n0)
            or len(y) - a.shape[1] < 3
            or np.linalg.matrix_rank(a) < a.shape[1]
        ):
            continue
        df = len(y) - a.shape[1]
        inv = np.linalg.inv(a.T @ a) @ a.T
        hat = np.sum(a * inv.T, axis=1)
        if hat.max() >= 0.99999:
            continue
        ef = inv @ y
        res = y - a @ ef
        z = ef[0 if paired else 1]
        se = (
            y.std(0, ddof=1) / np.sqrt(len(y))
            if paired
            else np.linalg.norm(res * (inv[1] / (1 - hat))[:, None], axis=0)
        )
        p = st.t.sf(np.abs(z / se), df) * 2
        delta = se * st.t.ppf(0.975, df)
        for i, j in enumerate(jj):
            if not np.isfinite(p[i]) or se[i] < 1e-10:
                continue
            good.append(
                dict(
                    contrast=key,
                    feature=features[j],
                    gene="" if genes is None else genes[j],
                    n1=case,
                    n0=ctrl,
                    effect=z[i],
                    se=se[i],
                    lo=z[i] - delta[i],
                    hi=z[i] + delta[i],
                    p=p[i],
                )
            )
    assert good, key
    for r, q in zip(good, adjust([r["p"] for r in good])):
        r["fdr"] = q
    store.extend(good)
    ds.append(
        dict(
            contrast=key,
            project=Q[k][0]["project"],
            disease_id=dx,
            modality=mod,
            tissue=tis,
            group1=alt,
            group0=ref,
            n1=n1,
            n0=n0,
            unit=unit,
            scale=scale,
            method="paired_t" if paired else "OLS_HC3",
            adjust="+".join(Cov) or "none",
            features=len(features),
            tested=len(good),
            q05=sum(r["fdr"] < 0.05 for r in good),
            notes=note,
        )
    )
    for n, i in enumerate(ids):
        refs.append(
            dict(
                contrast=key,
                source_unit=hashlib.sha256((k + "|" + str(i)).encode()).hexdigest()[:20],
                group="difference" if paired else int(g[n]),
                covariates=",".join(str(x[n]) for x in Cov.values()),
                valid=int(np.isfinite(Y[n]).sum()),
            )
        )
    print(key, n1, n0, len(good), ds[-1]["q05"], flush=True)


def norm(y):
    v = np.array(y, float)
    v[v <= 0] = np.nan
    v = np.log2(v)
    return v - np.nanmedian(v, axis=1)[:, None]


def olink():
    k = "IBDome"
    c = sqlite3.connect(select(k).resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    tab = collections.defaultdict(dict)
    assay = {}
    for s, o, u, h, y in c.execute("select *from data_olink"):
        ident = o + "|" + u + "|" + h
        assay[ident] = h
        assert ident not in tab[s]
        tab[s][ident] = val(y)
    meta = list(
        c.execute(
            """select s.sample_id,s.subject_id,s.date,u.disease,u.sex,cast(substr(s.date,1,4)as integer)-birth_year from samples s join subjects u using(subject_id) where s.sample_type='Olink' order by s.date,s.sample_id"""
        )
    )
    endos = collections.defaultdict(set)
    for i, d, a, b in c.execute(
        "select s.subject_id,s.date,e.SES_CD,e.UCEIS from samples s join data_endoscopy e using(sample_id)"
    ):
        endos[i, d].add((a, b))
    for key, dx, case, ref, j in [
        ("CD", "02.01", "Crohn's disease", "non-IBD", 0),
        ("UC", "02.02", "Ulcerative colitis", "non-IBD", 1),
    ]:
        for active in [False, True]:
            units = {}
            for s, i, d, disease, sex, age in meta:
                if (
                    s not in tab
                    or i in units
                    or disease not in [case, ref]
                    or not age
                    or sex not in ("male", "female")
                ):
                    continue
                if active:
                    if disease != case or len(endos[i, d]) != 1:
                        continue
                    v = next(iter(endos[i, d]))[j]
                    if v is None:
                        continue
                else:
                    v = disease == case
                units[i] = (s, sex == "male", age, float(v))
            y = np.array([[tab[s].get(o, np.nan) for o in assay] for s, _, _, _ in units.values()])
            g = np.array([x[3] for x in units.values()])
            quality.append(
                dict(key=key + str(active), n=len(g), min=min(g), max=max(g), pos=sum(g > 0))
            )
            print("Olink", key, active, quality[-1])
            fit(
                "IBDome_" + key + ("_endo" if active else "_nonIBD"),
                k,
                dx,
                "Olink",
                "serum",
                case + (" endoscopic score >0" if active else ""),
                ("same diagnosis, score 0" if active else ref),
                "NPX difference",
                y,
                list(assay),
                list(units),
                g > 0,
                "subject",
                dict(age=[x[2] for x in units.values()], male=[x[1] for x in units.values()]),
                note="First eligible serum per person. "
                + (
                    ("SES-CD" if j == 0 else "UCEIS")
                    + " from same date. Zero vs nonzero, not a clinical remission cutoff."
                    if active
                    else "Reference group shared across diagnoses. Non-IBD does not imply healthy."
                ),
            )


def mas():
    k = "JCI165616"
    d = excel(select(k), 5)
    assert d[9][5] == "MAS"
    for x, ref in [(1, "Controls"), (4, "active SD")]:
        assert d[9][x] == ref
        a = [[v[i] for v in d[10:31] if len(v) > i and v[i] != None] for i in [5, x]]
        assert list(map(len, a)) == [11, 19 if x == 1 else 11]
        k1 = "MAS_" + str(x)
        Y = np.array(a[0] + a[1], float)[:, None]
        fit(
            k1,
            k,
            "09.02",
            "Olink",
            "plasma",
            "Still disease with MAS",
            ref,
            "Figure 6C source units",
            Y,
            ["IL15"],
            list(range(len(Y))),
            [1] * 11 + [0] * len(a[1]),
            "figure_observation",
            genes=["IL15"],
            note="Different groups, patient identities and treatment adjustment unavailable. Two contrasts share MAS cases.",
        )
        m = st.mannwhitneyu(*a, alternative="two-sided")
        obs.append(dict(contrast=k1, median1=np.median(a[0]), median0=np.median(a[1]), p=m.pvalue))
    d = excel(select(k), 3)
    for x in [1, 4]:
        a = []
        for i in (5, x):
            data = np.array(
                [[val(r[j]) if j < len(r) else np.nan for j in [i, 7 + i, 14 + i]] for r in d[2:]]
            )
            data = data[np.isfinite(data).any(1)]
            a.append(data)
        assert len(a[0]) == 9 and len(a[1]) == (10 if x == 1 else 11)
        fit(
            "MAS_flow_" + str(x),
            k,
            "09.02",
            "flow",
            "blood",
            "Still disease with MAS",
            d[1][x],
            "percentage points",
            np.vstack(a),
            ["activated_CD8", "activated_CD4", "activated_NK"],
            list(range(sum(map(len, a)))),
            [1] * 9 + [0] * len(a[1]),
            "figure_observation",
            note="Fig 4 A-C, CD38+HLA-DR+ fraction. Marginal comparisons only. No within-person linkage assumed between markers.",
        )


def geomat(k):
    m, z = readgeo(select(k, "series_matrix"))
    it = csv.reader(z, delimiter="\t")
    h = next(it)
    assert h[1:] == m["geo_accession"][0]
    a = [r for r in it if r and not r[0].startswith("!")]
    return m, [r[0] for r in a], np.array([[val(x) for x in r[1:]] for r in a]).T


def panels():
    for k in ["GSE27293", "GSE150056", "GSE133096", "GSE32016", "GSE32019", "GSE62283", "GSE39087"]:
        m, f, y = geomat(k)
        lab = m["title"][0]
        ids = m["geo_accession"][0]
        if k == "GSE27293":
            v = np.array([s.split("_", 1)[1].lower().replace("_", "") for s in lab])
            for case, dx in [("ra", "01.01"), ("sle", "01.02"), ("sleactive", "01.02")]:
                arm = np.array([s.startswith(case) for s in v])
                other = v == ("sleinactive" if case == "sleactive" else "normal")
                i = arm | other
                fit(
                    k + case,
                    k,
                    dx,
                    "immune_capture",
                    "PBMC",
                    case,
                    "SLE inactive" if case == "sleactive" else "normal",
                    "normalized spot signal",
                    y[i],
                    f,
                    np.array(ids)[i],
                    arm[i],
                    note="Leukocyte capture, not soluble concentrations.",
                )
        if k == "GSE150056":
            i = np.array([s.startswith(("Asthma", "Control")) for s in lab])
            fit(
                k,
                k,
                "03.01",
                "cytokine_array",
                "breath condensate",
                "asthma",
                "control",
                "source signal",
                y[i],
                f,
                np.array(ids)[i],
                [s.startswith("Asthma") for s in np.array(lab)[i]],
                note="Excludes sickle cell groups.",
            )
        if k == "GSE133096":
            for t in set(m["characteristics_ch1"][2]):
                i = np.array(m["characteristics_ch1"][2]) == t
                fit(
                    k + "_" + t[-3:],
                    k,
                    "03.02",
                    "autoantibody",
                    "serum",
                    "COPD",
                    "non-COPD smoker",
                    "median centered log2 signal",
                    norm(y[i]),
                    f,
                    np.array(ids)[i],
                    [s.startswith("COPD") for s in np.array(lab)[i]],
                    note="Ig classes analyzed separately on same samples.",
                )
        if k.startswith("GSE320"):
            pair = {}
            for n, s in enumerate(lab):
                a, b, t = s.split(" ")[0].split("_")
                t = int(t)
                if t < 0 and (a, b, t) not in pair:
                    pair[a, b, t] = n
            a = {}
            for (u, b, t), n in sorted(pair.items()):
                a[u, b] = n
            us = sorted({u for u, b in a if (u, "control") in a and (u, "case") in a})
            w = np.array([y[a[u, "case"]] - y[a[u, "control"]] for u in us])
            fit(
                k,
                k,
                "01.01",
                "cytokine_array" if k.endswith("19") else "autoantibody",
                "serum",
                "future RA",
                "control",
                "source Z-score difference",
                w,
                f,
                us,
                [1] * len(us),
                "matched_set",
                paired=True,
                note="Nearest pre-index sample per group and RA code. Related platforms share people. Unverified matching treated as exploratory.",
            )
        if k in ["GSE62283", "GSE39087"]:
            sex = np.array([v.split(": ")[-1].lower() for v in m["characteristics_ch1"][1]])
            age = np.array([val(v.split(": ")[-1]) for v in m["characteristics_ch1"][0]])
            for case, dx in [
                ("multiple sclerosis", "04.01"),
                ("alzheimer", "04.03"),
                ("parkinson", "04.04"),
            ]:
                arm = np.array([s.lower().startswith(case) for s in lab])
                other = np.array([s.lower().startswith(("normal control", "control")) for s in lab])
                i = (arm | other) & np.isin(sex, ["male", "female"]) & np.isfinite(age)
                sub = np.unique(y[i], axis=0, return_index=True)[1]
                ii = np.where(i)[0][np.sort(sub)]
                if min(arm[ii].sum(), other[ii].sum()) < 4:
                    continue
                fit(
                    k + "_" + dx,
                    k,
                    dx,
                    "autoantibody",
                    "serum",
                    case,
                    "control",
                    "median centered log2 signal",
                    norm(y[ii]),
                    f,
                    np.array(ids)[ii],
                    arm[ii],
                    cov=dict(age=age[ii], male=sex[ii] == "male"),
                    note="Shared control and possible reuse across GSE39087/GSE62283/GSE29654. Antigen reactivity, not protein abundance. Age overlap limited.",
                )


def ra():
    k = "PXD061849"
    q = excel(select(k, "KEY"))[1:]
    tx = {str(n): label.split("-") for n, label, _ in q}
    it = csv.reader(open(select(k, "unique_genes")), delimiter="\t")
    h = next(it)
    a = list(it)
    f = [v[0] for v in a]
    mat = norm(np.array([[val(z) for z in v[1:]] for v in a]).T)
    ids = sorted({v[0] for v in tx.values()})
    p = {}
    for n, (i, b) in tx.items():
        j = [j for j, s in enumerate(h[1:]) if re.search(n + "_[123]\\.raw$", s)]
        assert 2 <= len(j) <= 3, (n, len(j))
        p[i, b] = np.nanmedian(mat[j], axis=0)
    for b in ["MTX", "TH9619"]:
        fit(
            k + "_" + b,
            k,
            "01.01",
            "MS_proteome",
            "T cells",
            b,
            "VEHICLE",
            "within-donor centered log2 difference",
            np.array([p[i, b] - p[i, "VEHICLE"] for i in ids]),
            f,
            ids,
            [1] * len(ids),
            "donor_pair",
            genes=f,
            paired=True,
            note="Published ex vivo data only. Two or three technical runs summarized within each treatment and donor, not a clinical effect.",
        )


def save():
    for row, q in zip(store, adjust([r["p"] for r in store])):
        row["global_bh"] = q
    write("protein/summary.tsv", ds)
    write("protein/evidence.tsv.gz", store)
    write("protein/units.tsv", refs)
    write("protein/mas.tsv", obs)
    write("protein/olink.tsv", quality)


if __name__ == "__main__":
    mas()
    olink()
    panels()
    ra()
    save()
