"""Re-apply the archived stage 3 cohort definitions, using read-only inputs."""

from common import *
import numpy as np, tempfile

num = number
import openpyxl


def generate_mtbls():
    for p in sorted(work.glob("m_M*")):
        code = p.name.split("_")[1]
        num0 = code[5:]
        if num0 == "524":
            continue
        q = list(csv.reader(local("s_" + code + ".txt").open(), delimiter="\t"))
        meta = {r[14]: r[15] for r in q[1:]}
        assert len(meta) == len(q) - 1
        tab = list(csv.reader(p.open(), delimiter="\t"))
        cols = [(j, name) for j, name in enumerate(tab[0]) if name in meta]
        assert len(cols) == len(meta)
        fn = [x[4] for x in tab[1:]]
        if num0 == "16284":
            run = [
                (
                    "PD_vs_gingivitis",
                    "08.01",
                    "saliva",
                    lambda g: g.startswith(("G1:", "G2:", "G3:")),
                    lambda g: g.startswith("G4:"),
                )
            ]
        else:
            key = {
                "10392": ("04.05", "serum", "Guillain-Barre syndrome", "Healthy"),
                "4684": ("08.01", "gingiva", "periodontitis", "control"),
                "6039": ("07.06", "serum", "Prostatitis", "Healthy"),
                "8357": ("08.01", "gingival epithelium", "Periodontitis", "Control"),
            }
            d, site, ca, ct = key[num0]
            run = [("case_control", d, site, lambda g: g == ca, lambda g: g == ct)]
        suffix = "GC" if "_GC-MS" in p.name else "LC" if "_LC-MS" in p.name else "NMR"
        if "_negative_" in p.name:
            suffix += "_negative"
        if "_positive_" in p.name:
            suffix += "_positive"
        for name, dd, site, case, ctrl in run:
            sel = [(j, k) for j, k in cols if case(meta[k]) or ctrl(meta[k])]
            y = np.asarray([[num(row[j]) for j, k in sel] for row in tab[1:]])
            scale = "source_0_to_1" if num0 == "16284" else "log2_intensity"
            label = (
                "Periodontitis stages I-III vs gingivitis, no healthy arm. Source per-analyte rescaling."
                if num0 == "16284"
                else f"{ca} vs {ct}. Excluding pooled QC and other phenotypes."
            )
            fit(
                code + "_" + suffix + "_" + name,
                p.name,
                dd,
                "lipidomics" if num0 == "4684" else "metabolomics",
                site,
                "MAF",
                scale,
                fn,
                y,
                [case(meta[k]) for j, k in sel],
                label,
                [k for j, k in sel],
            )


def generate_omix():
    for p in sorted(work.glob("OMIX0149*.xlsx")):
        w = openpyxl.load_workbook(p, read_only=True, data_only=True)
        s = w.worksheets[-1]
        s.reset_dimensions()
        d = list(s.values)
        ix = [j for j, h in enumerate(d[0]) if re.match(r"^(?:.+Pubes_)?H[CS][0-9]+$", str(h))]
        ids = [d[0][i] for i in ix]
        names = [str(row[1]) for row in d[1:]]
        y = np.array([[num(r[j]) for j in ix] for r in d[1:]])
        fit(
            p.stem.replace("-", "_") + "_HS_HC",
            p.name,
            "06.06",
            "lipidomics",
            "lesional skin" if "14941" in p.name else "hair",
            "specimen_exploratory",
            "log2_intensity",
            names,
            y,
            ["HS" in k for k in ids],
            "HS vs HC sample columns only. Overlap between positive/negative runs and across closely related studies possible.",
            ids,
        )


def iv(s):
    return dict(item.strip().split(":", 1) for item in s.split("|"))


def gen_mwtab():
    dropped = []
    for p in sorted(work.glob("AN*.mwTab.txt")):
        k = p.name[:8]
        aa = k[2:]
        study = source[p.name]["project"].split("/")[-1]
        tag = study + "_" + k
        lines = p.read_text().splitlines()
        data = [x.split("\t") for x in lines if x.startswith("SUBJECT_SAMPLE_FACTORS")]
        meta = {r[2]: r for r in data}
        assert len(meta) == len(data)
        start = next(i for i, x in enumerate(lines) if x.endswith("_DATA_START"))
        end = next(i for i, x in enumerate(lines) if x.endswith("_DATA_END") and i > start)
        names = lines[start + 1].split("\t")[1:]
        fac = lines[start + 2].split("\t")[1:]
        assert len(names) == len(set(names))
        keep = [
            j
            for j, n in enumerate(names)
            if n in meta and n and j < len(fac) and meta[n][3] == fac[j]
        ]
        assert len(keep) >= len(names) - 1
        ids = [names[j] for j in keep]
        table = [x.split("\t") for x in lines[start + 3 : end]]
        ok = [r for r in table if len(r) == len(names) + 1]
        Y = np.array([[num(r[j + 1]) for j in keep] for r in ok])
        fn = [r[0] for r in ok]
        flags = [meta[n][3] for n in ids]
        dropped.append(
            [
                study,
                k,
                len(data),
                len(names),
                len(ids),
                len(table),
                len(ok),
                int(np.isfinite(Y).all(1).sum()),
                int((Y > 0).all(1).sum()),
            ]
        )

        def case(
            code,
            dd,
            site,
            ca,
            ct,
            descr=None,
            covs=(),
            mod="metabolomics",
            scale="log2_intensity",
            unit="specimen",
        ):
            i = [
                j
                for j, z in enumerate(flags)
                if z in (ca, ct) and all(np.isfinite(v[j]) for v in covs)
            ]
            lab = (ca + " vs " + ct + ". " + (descr or "")).strip()
            fit(
                tag + "_" + code,
                p.name,
                dd,
                mod,
                site,
                "mwTab",
                scale,
                fn,
                Y[:, i],
                [flags[j] == ca for j in i],
                lab,
                [ids[j] for j in i],
                unit,
                [np.asarray(v)[i] for v in covs],
            )

        if study == "ST000218":
            for code, dd in [("Ps", "06.01"), ("PsA", "01.09")]:
                case(
                    code,
                    dd,
                    "stool",
                    "Disease Group:" + code,
                    "Disease Group:HLT",
                    "Sample-level only. Subject IDs reused across samples. Shared HLT specimens.",
                )
        if study == "ST000603":
            case("IC", "07.04", "urine", "Treatment:IC", "Treatment:control")
        if study == "ST000899":
            case(
                "CD",
                "02.01",
                "serum",
                "Type:Crohn disease",
                "Type:Control",
                "Same specimens across analytical modes and shared controls with UC.",
            )
            case(
                "UC",
                "02.02",
                "serum",
                "Type:Ulcerative Colitis",
                "Type:Control",
                "Same specimens across analytical modes and shared controls with CD.",
            )
        if study == "ST001639":
            aux = [dict(k.split("=", 1) for k in meta[v][4].split("; ") if "=" in k) for v in ids]
            case(
                "COPD",
                "03.02",
                "plasma",
                "COPD:case",
                "COPD:control",
                "Adjusted for sex and current vs former smoking. Same panel across four files.",
                [
                    [{"M": 1, "F": 0}.get(z.get("Gender"), np.nan) for z in aux],
                    [
                        {"current smoker": 1, "former smoker": 0}.get(
                            z.get("Smoking Status"), np.nan
                        )
                        for z in aux
                    ],
                ],
            )
        if study == "ST001949":
            case(
                "RA",
                "01.01",
                "plasma",
                "Condition:RA",
                "Condition:Control",
                "Post-MTX columns omitted. No pairing inferred.",
            )
        if study == "ST002732":
            for g in ["High", "Med"]:
                case(
                    "SLE_" + g,
                    "01.02",
                    "blood",
                    "Group:" + g,
                    "Group:Null",
                    "Within SLE. Source calcification strata, shared Null comparator.",
                    mod="lipidomics",
                    scale="source_relative_difference",
                )
        if study == "ST002949":
            case(
                "AS",
                "01.03",
                "serum",
                "Treatment:Ankylosing Spondylitis",
                "Treatment:healthy control",
                "Only columns present in this assay.",
            )
        if study in ("ST000785", "ST005390"):
            car = study == "ST000785"
            group = {}
            pairs = {}
            dd = "09.01" if car else "07.01"
            for j, n in enumerate(ids):
                m = iv(flags[j])
                g = m["Treatment" if car else "Group"]
                if g == "QC":
                    continue
                time = n.split("-")[-1] if car else m["Time point"]
                who = meta[n][1]
                assert (
                    g in (("Carnitine", "Placebo") if car else ("Exercise", "Control"))
                    and group.setdefault(who, g) == g
                    and who != "-"
                )
                assert (who, time) not in pairs
                pairs[who, time] = j
            t0 = "0" if car else "Baseline"
            for t in ["24", "48"] if car else ["12 months"]:
                pool = [pid for pid in sorted(group) if (pid, t0) in pairs and (pid, t) in pairs]
                with np.errstate(invalid="ignore", divide="ignore"):
                    delta = np.log2(Y[:, [pairs[pid, t] for pid in pool]]) - np.log2(
                        Y[:, [pairs[pid, t0] for pid in pool]]
                    )
                ca, ct = ("Carnitine", "Placebo") if car else ("Exercise", "Control")
                fit(
                    tag + "_change_" + t.replace(" ", ""),
                    p.name,
                    dd,
                    "metabolomics",
                    "serum",
                    "arm_change",
                    "log2_change_difference",
                    fn,
                    delta,
                    [group[u] == ca for u in pool],
                    ca
                    + " vs "
                    + ct
                    + ". Difference in within-subject changes "
                    + t
                    + " minus "
                    + t0
                    + ". Only complete pairs.",
                    pool,
                    "subject_change",
                )

    source_rows = dropped
    return source_rows


def replay(callback):
    global fit, work, source, local
    fit = callback
    with tempfile.TemporaryDirectory(prefix="himomet_") as tmp:
        work = Path(tmp)
        source = {}
        for rec in datasets:
            s = rec["name"]
            assert s not in source
            source[s] = rec
            (work / s).symlink_to(rec["p"].resolve())
        local = lambda n: work / n
        generate_mtbls()
        generate_omix()
        return gen_mwtab()
