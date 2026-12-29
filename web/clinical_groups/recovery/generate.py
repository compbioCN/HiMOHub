"""Portal-only projection of curated, non-identifying source annotations. Never modifies the release."""

from audit import *
from h5fields import path, h5py
import os

os.chdir(Path(__file__).resolve().parent)
extra = {
    "diagnosis": (
        "Diagnosis",
        "disease|disease status|diagnosis|disease state|subject status|condition|patient diagnosis|disease condition|diseases state|clinic status|clinical status",
    ),
    "site": ("Anatomical site", "tissue|tissue subset|sample region|sampling location|location"),
    "activity": (
        "Inflammatory status",
        "tissue_status|inflammation status|inflammatory_status|endoscopic inflammation status",
    ),
    "treatment": ("Treatment", "treatment|biologic_treatment"),
    "visit": ("Time point", "time point|timeline|time"),
    "severity": ("Severity", "histologic severity"),
    "smoking": ("Smoking history", "smoking|smoking status|smoke"),
}
# For each project, use only explicitly reviewed GEO characteristic keys.
approved = {
    40: "diagnosis:disease state",
    45: "diagnosis:subject group;smoking;therapy:steroidstype;stage:gold;site:lobe",
    47: "diagnosis",
    48: "diagnosis;lesion:tissue type",
    50: "diagnosis",
    51: "diagnosis;lesion:sample region;therapy:treatment (biological)",
    52: "diagnosis;lesion:sample group",
    54: "diagnosis",
    55: "diagnosis;site:tissue subset",
    56: "diagnosis",
    57: "site",
    58: "smoking",
    59: "diagnosis",
    60: "diagnosis",
    61: "treatment",
    62: "diagnosis",
    67: "diagnosis",
    69: "diagnosis",
    70: "diagnosis:group assignment;smoking",
    72: "lesion:tissue type;visit",
    73: "diagnosis;activity",
    74: "treatment;visit",
    76: "diagnosis",
    77: "diagnosis",
    80: "diagnosis;site",
    81: "diagnosis",
    84: "site:compartment",
    86: "diagnosis",
    90: "diagnosis:disease subtype",
    91: "activity:tissue",
    92: "diagnosis;severity",
    96: "diagnosis:group",
    97: "diagnosis",
    99: "diagnosis:genotype",
    102: "diagnosis:treatment",
    104: "diagnosis",
    105: "diagnosis",
    106: "diagnosis",
    107: "diagnosis:group",
    110: "stimulation:treatment",
    113: "diagnosis;site:lung section",
    114: "diagnosis",
    115: "diagnosis",
    117: "diagnosis;stage:braak",
    118: "diagnosis",
    119: "diagnosis",
    120: "lesion:tissue",
    122: "diagnosis",
    125: "diagnosis",
    127: "subgroup:subject group",
    128: "site",
    130: "site",
    131: "diagnosis;activity",
    132: "diagnosis:group",
    136: "diagnosis",
    137: "response:healing outcome;loss:type of_alveolar_bone_loss",
    138: "diagnosis",
    139: "diagnosis",
    141: "therapy:pretreatment",
    142: "diagnosis",
    144: "diagnosis",
    148: "diagnosis",
    149: "activity:treatment",
    153: "diagnosis",
    159: "diagnosis",
    160: "diagnosis;lesion:group;layer:skin anatomy;visit",
    161: "diagnosis;site",
    163: "activity;subgroup:group;therapy:biologic_treatment;site:disease_extension;phenotype:phenotype",
    164: "diagnosis;site",
    170: "diagnosis",
    171: "diagnosis",
    172: "diagnosis",
    173: "diagnosis",
    174: "lesion:tissue",
    175: "indication:treatment",
    176: "diagnosis",
    178: "diagnosis",
    179: "site",
    181: "diagnosis;site",
    182: "diagnosis",
    183: "diagnosis",
    186: "lesion:location",
    187: "treatment",
    188: "diagnosis",
    189: "diagnosis;lesion:lesional/non-lesiona",
    190: "diagnosis",
    191: "comorbidity:atopic comorbidities",
    192: "diagnosis",
    195: "activity;therapy:biologic_treatment;site:disease_extension;phenotype:phenotype",
    200: "site;diagnosis",
    203: "diagnosis;site",
    204: "diagnosis",
    206: "diagnosis",
    207: "diagnosis;phase:cycle phase",
    208: "diagnosis:diagnosis",
    209: "diagnosis",
    211: "diagnosis:clinic status",
    212: "diagnosis",
    214: "severity:pa",
    218: "symptoms:subject status",
    220: "diagnosis",
    221: "layer:condition",
    222: "activity:site",
    226: "diagnosis",
    227: "diagnosis",
    228: "diagnosis",
    230: "subgroup:sample condition",
    231: "subgroup:disease state",
    234: "diagnosis",
    235: "recurrence:tissue",
    236: "diagnosis;activity;site:sampling location",
    238: "diagnosis:subject group",
    247: "diagnosis;lesion:tissue type",
    248: "lesion:disease state",
    249: "subgroup:group",
    250: "diagnosis",
    252: "subgroup:group",
    253: "diagnosis:sepsis type;response:cci",
}
titles = {k: y[0] for k, y in extra.items()}
titles.update(
    lesion="Tissue status",
    subgroup="Study group",
    stage="Stage",
    therapy="Treatment group",
    stimulation="Experimental stimulation",
    loss="Bone loss",
    layer="Tissue layer",
    indication="Clinical indication",
    comorbidity="Comorbidity",
    phase="Cycle phase",
    symptoms="Symptom status",
    recurrence="Recurrence",
    phenotype="Phenotype",
    response="Outcome",
    source="Source group",
    crp="Disease activity by CRP",
    esr="Disease activity by ESR",
    ccp="Anti-CCP status",
    rf="Rheumatoid factor status",
    progression="Progression",
    assessment="Global disease assessment",
    location="Disease location",
    type="Specimen type",
)
# Hand-reviewed additional source title annotations, without interpreting unidentified codes.
rule = {
    46: ("source", r"\(donors? (Lean|Ob|DM)_"),
    57: ("diagnosis", r", (Crohn's disease|Ulcerative colitis),"),
    58: ("diagnosis", r", (Control|COPD),"),
    63: ("diagnosis", r", (rheumatoid arthritis|osteoarthritis):"),
    93: ("diagnosis", r"^(Chronic atrophic gastritis|Non-atrophic gastritis) "),
    75: ("diagnosis", r"^(Healthy control|SSc) patient "),
    100: ("subgroup", r"^human_CSF_(Ctrl|PPMS|RMS|SPMS)_"),
    108: ("lesion", r"(previously resolved|appearing-normal|on-site recurrence)"),
    121: ("lesion", r"\((healthy skin|lesional vitiligo|non-lesional vitiligo)\)"),
    123: ("visit", r", TNFi, (Pre|Post),"),
    135: ("site", r"^(Gingival tissue|Granulation tissue|Socket tissue) "),
    143: ("source", r"^(ASTHMA|COPD)_"),
    145: ("source", r"-(HC|sepsis)$"),
    152: ("subgroup", r"^human_CSF_(Ctrl|PPMS|RMS|SPMS)_"),
    232: ("source", r"^(HC|MS)[0-9]+$"),
    233: ("source", r"^(COPD|CTL)[0-9]+,"),
    248: ("visit", r"^P[0-9]+-(V[123]) "),
}
file_rule = {
    109: r"^GSE277496_(HEALTHY|CD)_",
    129: r"^GSE345981_(Healthy|MS)_",
    202: r"^GSM[0-9]+_(Donor|IPF|SSc-ILD|Myositis-ILD|HP)_",
    205: r"^GSM[0-9]+_(Control|Influenza)_Pool",
}
h5opts = {
    4: "subgroup:disease_group;visit:visit",
    5: "smoking:Smoking",
    9: "subgroup:Condition",
    11: "subgroup:subject.diseaseGroup;progression:subject.progressionGroup",
    12: "location:disease_location_or_extension;therapy:treatment",
    13: "lesion:disease_lesional;assessment:global_disease_assessment",
    17: "subgroup:disease_state",
    30: "subgroup:author_disease;visit:timepoint",
    31: "subgroup:author_disease;visit:timepoint",
    32: "subgroup:author_disease;visit:timepoint",
    36: "ccp:MY_CCP_Status;rf:MY_RF_status;crp:activity_python_crp;esr:activity_python_esr",
    38: "severity:severity;therapy:treatment",
    39: "lesion:Lesion",
    41: "subgroup:lung_condition;smoking:smoking_status",
    44: "subgroup:control_vs_disease;type:sample_type",
}
groups = {}
audit = []
sources = []
stats = []
r = np.load(p / "reference_atlas/release/analysis_rows.npy", mmap_mode="r")
assert len(r) == 23031807
g = get_geo()


def clean(q):
    s = " ".join(q.strip().split())
    if s.lower() in (
        "",
        "-",
        "na",
        "n/a",
        "n.a.",
        "not reported",
        "not available",
        "unknown",
        "unassigned",
        "null",
        "lead_exclude_from_analysis",
        "not applicable",
        "unspecified",
        "nan",
    ):
        return ""
    return s.replace("_", " ")


def order(s):
    is_ctrl = bool(
        re.search(
            r"^((?:normal|healthy|control|ctrl|baseline|hc|ctl|pre|before)\b|non-ibd)", s, re.I
        )
    )
    return (not is_ctrl, s.lower())


def store(name, source, values, ids, keep_single=False):
    assert len(ids) == n and all(0 <= int(j) < len(values) for j in np.unique(ids))
    labels = {}
    groupcount = np.bincount(ids, minlength=len(values))
    for k, v in enumerate(values):
        if not groupcount[k]:
            continue
        s = clean(v)
        if s:
            labels.setdefault(s.lower(), s)
    labs = ["Not linked"] + sorted(labels.values(), key=order)
    if len(labs) < 3 and not keep_single:
        return
    assert len(labs) < 26 and max(map(len, labs)) < 110, (i, name, labs)
    idx = {s.lower(): j for j, s in enumerate(labs) if j}
    vec = np.asarray([idx.get(clean(s).lower(), 0) for s in values], dtype="uint8")[ids]
    assert name not in cols
    for k, v in cols.items():
        if np.array_equal(vec, v):
            return
    cols[name] = vec
    log[name] = dict(title=titles[name], source=source, labels=labs)
    audit.append(
        dict(
            id=i,
            project=project,
            dimension=name,
            title=titles[name],
            source=source,
            levels=len(labs) - 1,
            profiles=int((vec > 0).sum()),
            n=n,
            counts=" | ".join(
                f"{j}={v}" for j, v in zip(labs, np.bincount(vec, minlength=len(labs))) if v
            ),
        )
    )


def use_units(name, source, lab, keep_single=False):
    ids = np.full(n, -1, dtype="int16")
    for j, u in enumerate(us):
        ids[int(u["local"]) : int(u["local"]) + int(u["keep"])] = j
    assert ids.min() >= 0
    store(name, source, lab, ids, keep_single)


def parse(x):
    y = defaultdict(set)
    if x:
        for a in json.loads(x["characteristics_json"] or "[]"):
            z, _, v = a.partition(":")
            if v.strip():
                y[z.strip().lower()].add(v.strip())
    return {k: v.pop() for k, v in y.items() if len(v) == 1}


def match(r, text):
    if not text:
        return ""
    m = re.search(r, text)
    return m[1] if m else ""


with h5py.File(p / "reference_atlas/release/HiMOHub.h5ad", "r") as atlas:
    raw = atlas["obs/row"][:]
    for i, us in sorted(allunits.items()):
        inf = info(i)
        project = inf["project"]
        n = inf["n"]
        cols = {}
        log = {}
        cells = np.load(p / f"cellular_landscape/perstudy/data/{i}/cell.npz")["row"]
        assert (
            len(cells)
            == n
            == len(np.load(p / f"cellular_landscape/perstudy/data/{i}/layout.npz")["lineage"])
        )
        for u in us:
            ix = r[int(u["a"]) : int(u["b"])]
            assert len(ix) == int(u["keep"]) and np.array_equal(
                ix, cells[int(u["local"]) : int(u["local"]) + len(ix)]
            )
        if i in approved or i in rule:
            rows = [link(z, g) for z in us]
            fields = list(map(parse, rows))
            for entry in filter(None, approved.get(i, "").split(";")):
                name, _, attr = entry.partition(":")
                if not attr:
                    poss = set(a for a in extra[name][1].split("|") if any(a in v for v in fields))
                    if len(poss) != 1:
                        print(i, name, poss)
                        continue
                    attr = poss.pop()
                vals = [v.get(attr, "") for v in fields]
                if i == 51 and name == "therapy":
                    vals = ["anti-TNF" if s == "anti_TNFalpha" else s for s in vals]
                if i == 90 and name == "diagnosis":
                    vals = ["Active SJIA" if s.startswith("Active SJIA") else s for s in vals]
                if i == 204:
                    vals = [
                        ""
                        if x.get("status") == "Healthy control"
                        and x.get("disease") == "Ulcerative colitis"
                        else v
                        for v, x in zip(vals, fields)
                    ]
                if i == 208:
                    vals = [x.get("diagnosis", "") or x.get("disease", "") for x in fields]
                    vals = ["Hidradenitis suppurativa (HS)" if a == "HS" else a for a in vals]
                    attr = "diagnosis or disease"
                if i == 81:
                    vals = [x.replace("Spondyloarhtritis", "Spondyloarthritis") for x in vals]
                if i == 74 and name == "visit":
                    vals = [
                        {
                            "PBO-Bsl": "Baseline",
                            "TOFA-Bsl": "Baseline",
                            "PBO-W6": "Week 6",
                            "TOFA-W6": "Week 6",
                        }[s]
                        for s in vals
                    ]
                if i == 248 and name == "lesion":
                    vals = [
                        ("Non-lesional" if "Non Lesional" in z else "Lesional") if z else ""
                        for z in vals
                    ]
                if i == 249:
                    vals = [
                        {
                            "Healthy controls (HC)": "Healthy controls",
                            "Severe Chronic Periodontitis (PD)": "Severe chronic periodontitis",
                            "Severe Chronic Periodontitis after Treatment (PDT)": "After treatment",
                        }[z]
                        for z in vals
                    ]
                if i == 72 and name == "visit":
                    vals = ["Month 7 after risankizumab" if "7 months" in z else z for z in vals]
                if i == 72 and name == "lesion":
                    vals = [{"LS": "Lesional", "NL": "Non-lesional"}[z] for z in vals]
                if i == 51 and name == "lesion":
                    vals = [
                        {
                            "inf": "Inflamed",
                            "non": "Non-inflamed",
                            "adjacent": "Adjacent",
                            "control": "Control",
                        }[z]
                        for z in vals
                    ]
                use_units(name, "GEO sample metadata · " + attr, vals, i == 153)
            if i in rule:
                name, regex = rule[i]
                column = "source_name" if i == 108 else "title"
                vals = [match(regex, y.get(column, "") if y else "") for y in rows]
                if i == 248:
                    vals = [{"V1": "Baseline", "V2": "Day 3", "V3": "Day 14"}[z] for z in vals]
                    assert all(t in x["disease state"] for t, x in zip(vals, fields))
                use_units(name, "GEO sample " + column.replace("_", " "), vals)
            if i == 84:
                vals = []
                for x in rows:
                    t = x["title"]
                    if " and " in t:
                        vals.append("")
                    elif "CD donor" in t:
                        vals.append("Non-inflamed CD" if t.startswith("non ") else "Inflamed CD")
                    elif "colectomy patient" in t:
                        vals.append("Normal colectomy specimen")
                    else:
                        vals.append("")
                use_units("activity", "GEO sample title · mixed specimen omitted", vals)
            for u, row in zip(us, rows):
                if row:
                    sources.append(
                        dict(id=i, unit=u["unit"], geo_sample=row["sample_id"], n=u["keep"])
                    )
        if i in file_rule:
            vals = [match(file_rule[i], meta(u).get("name", "")) for u in us]
            use_units("source", "Deposited matrix filename", vals)
        if i in {49, 65, 79, 82, 116, 146}:
            m = [meta(u)["method"] for u in us]
            assert all("SDRF" in x["clinical_evidence"] for x in m)
            use_units(
                "diagnosis",
                "ArrayExpress SDRF · matched source annotations",
                [z["source_label"] for z in m],
            )
        if i in {42, 43, 68, 88, 254}:
            import pandas as pd

            keys = {
                42: {"condition": "diagnosis"},
                43: {"site": "site"},
                68: {"diagnosis": "diagnosis", "site": "site"},
                88: {"diagnosis": "diagnosis"},
                254: {"phase": "visit", "drug": "therapy"},
            }[i]
            codes = {k: np.full(n, -1, "i4") for k in keys}
            luts = {k: {} for k in keys}
            for u in us:
                ix = slice(int(u["local"]), int(u["local"]) + int(u["keep"]))
                df = pd.read_csv(
                    p / "reference_atlas" / mi[u["unit"]]["path"] / "obs.tsv.gz",
                    usecols=["row"] + list(keys),
                    sep="\t",
                    keep_default_na=False,
                )
                df = df.set_index("row", verify_integrity=True).loc[raw[cells[ix]]]
                for k in keys:
                    vals, inv = np.unique(df[k].to_numpy(dtype="U"), return_inverse=True)
                    ids = np.array([luts[k].setdefault(q, len(luts[k])) for q in vals])
                    codes[k][ix] = ids[inv]
            for k, name in keys.items():
                assert codes[k].min() >= 0
                store(name, "Study annotation · " + k, list(luts[k]), codes[k])
        if i in h5opts:
            assert len(set(z["file_id"] for z in us)) == 1
            with h5py.File(path(i), "r", locking=False) as h:
                for sm in h5opts[i].split(";"):
                    name, k = sm.split(":")
                    a = h["obs"][k]
                    if isinstance(a, h5py.Group):
                        vals = [""] + list(a["categories"].asstr()[:])
                        ids = a["codes"][:][raw[cells]].astype("i4") + 1
                    else:
                        v = a.asstr()[:][raw[cells]]
                        vals, ids = np.unique(v, return_inverse=True)
                    store(name, "Original H5AD · " + k, vals, ids)
        if log:
            out = Path(str(i) + ".npz")
            np.savez_compressed(str(i) + ".tmp.npz", **cols)
            Path(str(i) + ".tmp.npz").replace(out)
            groups[str(i)] = log
        stats.append(
            dict(
                id=i,
                project=project,
                n=n,
                donors=inf["donors"],
                arm=fullfield(i, "arm"),
                extra_dimensions=len(log),
                multigroup_dimensions=sum(len(v["labels"]) >= 3 for v in log.values()),
                fields=",".join(log.keys()),
            )
        )
save("source_links.tsv", sources)
save("coverage.tsv", stats)
save("audit.tsv", audit)
save_json = Path("groups.json")
q = Path("groups.tmp.json")
q.write_text(json.dumps(groups, indent=1, ensure_ascii=False))
q.replace(save_json)
print(
    len(groups),
    len(audit),
    sum(k["multigroup_dimensions"] > 0 for k in stats),
    sum(k["multigroup_dimensions"] > 0 and "|" not in k["arm"] for k in stats),
)
