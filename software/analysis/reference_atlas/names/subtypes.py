"""Name expression-defined HiMOHub clusters using curated human marker panels."""

from pathlib import Path
from collections import Counter, defaultdict
from dataclasses import dataclass, field
import argparse
import csv
import gzip
import re
import numpy as np

if __package__:
    from .ontology import HERE, LABEL, MAJOR, major
    from .context import tissues
else:
    from ontology import HERE, LABEL, MAJOR, major
    from context import tissues

with (HERE / "conflicts.tsv").open() as stream:
    CORRECTIONS = {
        (r["project"], r["label"]): r["proposed"] for r in csv.DictReader(stream, delimiter="\t")
    }


@dataclass
class Profile:
    labels: Counter = field(default_factory=Counter)
    origins: Counter = field(default_factory=Counter)
    uncorrected: Counter = field(default_factory=Counter)
    projects: Counter = field(default_factory=Counter)
    sites: Counter = field(default_factory=Counter)
    contexts: Counter = field(default_factory=Counter)
    n: int = 0
    nuclei: int = 0
    cells: int = 0

    def add(self, r):
        n = int(r["cells"])
        if n < 0:
            raise ValueError("Negative profile count")
        site = r["tissue"].strip()
        label = r["label"].strip()
        project = r.get("project", "").strip()
        if project:
            self.projects[project] += n
        mode = r["mode"].lower().strip()
        self.n += n
        if "nuc" in mode or mode.startswith("sn"):
            self.nuclei += n
        elif "cell" in mode or mode.startswith("sc"):
            self.cells += n
        if tissues(site):
            self.sites[site] += n
            for x in tissues(site):
                self.contexts[x] += n
        if label and label.lower() not in (
            "na",
            "nan",
            "none",
            "unknown",
            "unassigned",
            "other",
            "all_captured",
        ):
            self.labels[label] += n
            original = major(label)
            self.uncorrected[original] += n
            self.origins[CORRECTIONS.get((project, label), original)] += n

    @property
    def dominant(self):
        if self.nuclei >= 0.7 * self.n:
            return "nucleus"
        if self.cells >= 0.7 * self.n:
            return "cell"
        return "mixed"

    def label_share(self, pattern):
        return sum(n for k, n in self.labels.items() if pattern.search(k)) / self.n

    def context_share(self, context):
        if not context:
            return 1.0
        return self.contexts[context] / sum(self.sites.values()) if self.sites else None

    def top(self, counts):
        if not counts:
            return "", 0.0
        label, n = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[0]
        return label, n / self.n


@dataclass(frozen=True)
class Panel:
    id: str
    subtype: str
    anchors: tuple
    genes: tuple
    pattern: re.Pattern
    context: str


def read_panels(index):
    panels = defaultdict(list)
    seen = set()
    with (HERE / "panels.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = row["panel"]
            gene = row["genes"].split("|")
            anchor = row["anchors"].split("|")
            if key in seen or not set(anchor) <= set(gene) or len(gene) != len(set(gene)):
                raise ValueError("Invalid subtype panel " + key)
            seen.add(key)
            idx = lambda genes: tuple(index[g] for g in genes if g in index)
            panels[row["lineage"]].append(
                Panel(
                    key,
                    row["subtype"],
                    idx(anchor),
                    idx(gene),
                    re.compile(row["label_pattern"], re.I),
                    row["context"],
                )
            )
    return panels


def read_input(src):
    refs = defaultdict(Profile)
    with gzip.open(src / "original.tsv.gz", "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            refs[(row["cluster"], row["lineage"])].add(row)
    with np.load(src / "expression.npz", allow_pickle=False) as f:
        genes = f["symbols"].astype(str)
        keys = list(zip(f["cluster"].astype(str).tolist(), f["lineage"].astype(str).tolist()))
        m = f["mean"].astype("f", copy=False)
        d = f["detected"].astype("f", copy=False)
    if m.shape != d.shape or m.shape != (len(keys), len(genes)):
        raise ValueError("Check expression.npz array dimensions")
    if (
        len(set(keys)) != len(keys)
        or set(keys) != set(refs)
        or any(q.n <= 0 for q in refs.values())
    ):
        raise ValueError(
            "Cluster metadata mismatch or missing profile counts "
            + str(list(set(keys) ^ set(refs))[:5])
        )
    if len(set(genes)) != len(genes):
        raise ValueError("Duplicated symbols")
    if (
        m.min() < 0
        or d.min() < 0
        or d.max() > 1.0001
        or not np.isfinite(m).all()
        or not np.isfinite(d).all()
    ):
        raise ValueError("Nonfinite or out-of-range expression values")
    return genes, keys, [refs[k] for k in keys], m, d


# Markers shared across many subtypes need independent support from an identifying gene.
REQUIRE = {
    "Treg": ({"FOXP3", "IL2RA", "RTKN2"}, 2),
    "Tmait": ({"SLC4A10", "TRAV1-2", "ZBTB16", "NCR3"}, 2),
    "Tfh": ({"IL21", "CXCR5", "BCL6", "TOX2"}, 2),
    "Th17": ({"IL17A", "IL17F", "IL23R", "CCR6", "RORC", "IL26"}, 2),
    "Th2": ({"IL13", "IL5", "IL4", "PTGDR2", "CCR4", "IL17RB"}, 2),
    "Tgd": ({"TRDC", "TRGC1", "TRGC2", "TRDV1", "TRDV2", "TRGV9"}, 2),
    "Tcoi": ({"LAG3", "PDCD1", "HAVCR2", "TIGIT", "ENTPD1", "CTLA4"}, 2),
    "Trm": ({"ITGAE", "CXCR6", "ZNF683", "CD69", "ITGA1"}, 2),
    "DC3": ({"CD1C", "FCER1A"}, 1),
    "DCas": ({"AXL", "SIGLEC6"}, 2),
    "MacAM": ({"FABP4", "PPARG", "MARCO"}, 2),
    "MacOC": ({"ACP5", "CTSK", "CALCR", "DCSTAMP"}, 2),
    "MacTREM": ({"LPL", "TREM2", "GPNMB", "CD9"}, 2),
    "Plblast": ({"MKI67", "TOP2A", "PCLAF", "TYMS", "PCNA", "BIRC5"}, 2),
    "Nit": ({"SLC17A7", "CUX1", "CUX2", "SATB2"}, 2),
    "Ndeep": ({"SLC17A7", "FEZF2", "TLE4", "TBR1"}, 2),
    "Nlamp": ({"LAMP5"}, 1),
    "Nsst": ({"GAD1", "GAD2"}, 1),
    "Nvip": ({"GAD1", "GAD2"}, 1),
    "Npval": ({"GAD1", "GAD2"}, 1),
    "Ndopa": ({"SLC6A3", "NR4A2", "TH", "DDC", "SLC18A2"}, 2),
    "Nexc": ({"SLC17A7", "SLC17A6"}, 1),
    "Adb": ({"UCP1", "DIO2", "ELOVL3"}, 1),
    "Emyo": ({"KRT14", "KRT5", "TP63", "KRT17"}, 1),
    "EATtr": ({"CLDN4", "KRT17", "SFN", "CDKN1A"}, 2),
    "Eion": ({"FOXI1", "ASCL3"}, 1),
    "Eec": ({"TPH1"}, 1),
    "EPan": ({"DEFA5", "DEFA6"}, 1),
    "Ecrypt": ({"LGR5", "OLFM4", "ASCL2", "SMOC2"}, 2),
    "EAT1": ({"AGER", "AQP5", "PDPN", "CLIC5"}, 2),
    "EAT2": ({"SFTPA1", "SFTPA2", "SFTPC", "SFTPB", "ABCA3"}, 2),
    "Eclub": ({"SCGB1A1", "SCGB3A1", "SCGB3A2"}, 2),
    "EBest": ({"BEST4", "OTOP2"}, 1),
    "Esweat": ({"DCD", "PIP"}, 1),
    "Fsyn": ({"PRG4", "HAS1", "CLIC5"}, 1),
    "Fgum": ({"ASPN", "OMD", "TNMD", "SCX"}, 1),
    "Fsub": ({"THY1", "CXCL12", "NOTCH3"}, 2),
    "Oden": ({"DSPP", "DMP1"}, 1),
    "MGhome": ({"P2RY12", "TMEM119", "GPR34", "SALL1"}, 2),
    "MGlip": ({"LPL", "TREM2", "GPNMB", "CD9", "SPP1"}, 2),
}
# Avoid assigning anatomical names from shared genes when the site is missing.
UNIQUE_SITE = {
    "EAT2",
    "EAT1",
    "Eclub",
    "EKp",
    "EKt",
    "EKd",
    "EKpo",
    "EKc",
    "EKi",
    "EPan",
    "EEnt",
    "ECol",
    "Egutg",
    "EBest",
    "Echief",
    "EPar",
    "MacAM",
    "MacKC",
    "EnSin",
    "Nit",
    "Ndeep",
    "Nsst",
    "Nvip",
    "Npval",
    "Nlamp",
    "Nexc",
    "Ndopa",
    "Hcen",
    "Hport",
    "Hlip",
    "Chol",
    "Eker",
    "Egr",
    "Ehair",
}
NO_PREFIX = re.compile(
    r"^(?:MT-|RP[SL][0-9A-Z]|IG[HKL][VJD]|TR[ABDG][VJ]|AC\d+\.|AL\d+\.|LINC|MIR[0-9]|RNU|SNOR|HIST|HLA-|HSP|DNAJ|H[1234][ACB]-|ZFP|TMSB|MRP[SL]|[A-Z]?\d*ORF\d+)",
    re.I,
)
HOUSE = {
    "MALAT1",
    "NEAT1",
    "B2M",
    "GAPDH",
    "ACTB",
    "ACTG1",
    "TUBB",
    "UBB",
    "UBC",
    "PPIA",
    "EEF1A1",
    "EEF1G",
    "TPT1",
    "FTH1",
    "FTL",
    "EGR1",
    "JUN",
    "JUNB",
    "FOS",
    "FOSB",
    "XIST",
    "RPS4Y1",
    "ISG15",
    "IFITM3",
    "IFITM1",
}
SHORT = {
    "NKbright": "CD56-bright-like NK cells",
    "Tph": "helper-like T cells",
    "MacSPP": "macrophages",
    "DCas": "dendritic cells",
    "Mch": "mast cells",
    "Nvip": "interneurons",
    "Nlamp": "interneurons",
    "EBest": "absorptive cells",
}
# Subsets with parent and child markers can have similar scores.
NEST = {
    "Ninh": {"Nsst", "Nvip", "Npval", "Nlamp"},
    "Nexc": {"Nit", "Ndeep"},
    "MacC1q": {"MacLYVE", "MacTREM", "MacAM", "MacKC", "MacSPP", "MacCX"},
    "Eend": {"Eec"},
    "Ebas": {"Ehair", "Ewound", "Eker", "Egr"},
    "ECol": {"EBest"},
    "EEnt": {"EBest"},
    "EnCap": {"EnGCap", "EnAir"},
    "Fecm": {"Fgum", "Fsyn"},
    "Tmem": {"Treg", "Th17", "Tfh", "Tmait", "Trm"},
}


# The paired relative signal combines mean expression with detection rates.
# These descriptive scores are used for annotation only.
def compare(m, d, m0, d0):
    return 0.5 * (np.log2((m + 0.012) / (m0 + 0.012)) + np.log2((d + 0.012) / (d0 + 0.012)))


def marker_score(m, d, lift, tail, global_lift, n):
    strength = np.sqrt((m / (m + 0.05)) * (d / (d + 0.08)))
    value = (
        0.36 * strength
        + 0.25 * np.clip(lift / 3.5, 0.0, 1.0)
        + 0.22 * np.clip((tail + 1.0) / 2.8, 0.0, 1.0)
        + 0.17 * np.clip(global_lift / 3.0, 0.0, 1.0)
    )
    ok = (d >= 0.015) & (d * n >= 2.99) & (m >= 0.002)
    return np.where(ok, value, 0.0)


def tcell_context(subtype, profile, detect, index, blind):
    if "T cells" not in subtype or "gamma delta" in subtype or subtype.startswith("immature"):
        return subtype
    present = lambda g: float(detect[index[g]]) if g in index else 0.0
    d4 = present("CD4")
    d8 = min(present("CD8A"), present("CD8B"))
    s4 = 0.0 if blind else profile.label_share(re.compile(r"cd4(?!5|-negative)", re.I))
    s8 = 0.0 if blind else profile.label_share(re.compile(r"cd8(?!-negative)", re.I))
    if d4 >= 0.04 and d4 > 2 * d8 and s8 < 0.30 and (s4 >= 0.30 or d4 > 0.12):
        return subtype.replace("T cells", "CD4 T cells")
    if d8 >= 0.04 and d8 > 2 * d4 and s4 < 0.30 and (s8 >= 0.30 or d8 > 0.12):
        return subtype.replace("T cells", "CD8 T cells")
    return subtype


def rank_panel(p, v, genes, score, lift, detect, blind):
    share = 0.0 if blind else v.label_share(p.pattern)
    context = v.context_share(p.context)
    if p.context == "gland" and v.contexts["oral"] and share >= 0.20:
        context = v.context_share("oral")
    if context is not None and context < 0.4:
        return None
    if context is None and p.id not in UNIQUE_SITE and share < 0.3:
        return None
    ordered = sorted((j for j in p.genes if score[j] > 0.20), key=lambda j: -score[j])
    anch = [j for j in ordered if j in p.anchors]
    if not anch or len(ordered) < 2:
        return None
    if p.id == "MacLYVE" and len(anch) < 2:
        return None
    lead = anch[0]
    if score[lead] < 0.27 or (detect[lead] < 0.025 and share < 0.25):
        return None
    if p.id in REQUIRE:
        required, n = REQUIRE[p.id]
        if len({genes[j] for j in ordered} & required) < n:
            return None
    marker = [lead] + [j for j in ordered if j != lead]
    supportive = [j for j in marker if lift[j] >= 0.32]
    if p.id in ("Scycle", "Sifn", "Sieg", "Sstress"):
        robust = [j for j in marker if lift[j] >= 1.0 and detect[j] >= 0.05]
        if len(robust) < 3 or lift[lead] < 1.3 or detect[lead] < 0.12 or len(anch) < 2:
            return None
    values = ([float(score[j]) for j in marker[:4]] + [0.0] * 4)[:4]
    raw = sum(a * b for a, b in zip(values, [0.45, 0.29, 0.17, 0.09]))
    if raw < 0.29:
        return None
    if share < 0.2 and p.id in {
        "Treg",
        "Tmait",
        "Tcoi",
        "Th17",
        "Tph",
        "MacSPP",
        "DC3",
        "EATtr",
        "Ewound",
        "MacAM",
    }:
        if not (lift[lead] > 0.4 and len(supportive) >= 2 and detect[lead] > 0.06):
            return None
    if share < 0.2 and p.id in {"Nit", "Ndeep", "Nsst", "Nvip", "Nlamp", "Npval", "Ndopa"}:
        if not (lift[lead] > 0.55 and len(supportive) >= 2):
            return None
    total = raw + min(share * 0.10, 0.10)
    return dict(
        panel=p,
        score=total,
        raw=raw,
        share=share,
        context=context,
        markers=marker,
        specific=len(supportive),
        anchors=len(anch),
        lead=lead,
    )


def pick(candidates):
    if not candidates:
        return None, None
    order = sorted(candidates, key=lambda a: (-a["score"], a["panel"].id))
    win = order[0]
    for alt in order[1:]:
        if alt["score"] < win["score"] - 0.08:
            break
        if (
            alt["panel"].id in NEST.get(win["panel"].id, set())
            and alt["specific"] >= 2
            and alt["anchors"] >= 1
        ):
            win = alt
            break
    second = next(
        (
            x
            for x in order
            if x is not win and win["panel"].id not in NEST.get(x["panel"].id, set())
        ),
        None,
    )
    return win, second


def confidence(win, second, v, lin, lift, d, blind):
    if not win:
        return "low"
    origin_conflict = (
        0.0 if blind else sum(n for key, n in v.origins.items() if key not in (lin, "Other")) / v.n
    )
    if origin_conflict > 0.4 or v.n < 20:
        return "low"
    raw = win["raw"]
    lead = win["lead"]
    support = win["share"]
    hits = len(win["markers"])
    gap = win["score"] - (second["score"] if second else 0.0)
    if hits < 3 and (raw < 0.43 or lift[lead] < 0.6 or d[lead] < 0.08):
        return "low"
    if (lift[lead] < 0.2 and d[lead] < 0.10 and support < 0.25) or (raw < 0.37 and support < 0.25):
        return "low"
    if gap < 0.02 and support < 0.25:
        return "low"
    if support < 0.25 and lift[lead] < 0.15 and gap < 0.065:
        return "low"
    specific = win["specific"] >= 2 and lift[lead] >= 0.65
    if (
        raw >= 0.53
        and hits >= 3
        and d[lead] >= 0.075
        and v.n >= 50
        and origin_conflict < 0.15
        and (specific or support >= 0.5)
        and (gap >= 0.065 or support >= 0.6)
    ):
        return "high"
    return "moderate"


def number(x):
    return "" if x is None else round(float(x), 5)


def fmt_gene(genes, indices):
    return "|".join(genes[j] for j in indices)


def join_name(gene, subtype):
    if not gene or subtype.startswith(gene + " "):
        return subtype
    return gene + "+ " + subtype


def score_all(genes, keys, refs, m, d, blind=False):
    index = {s: j for j, s in enumerate(genes)}
    panels = read_panels(index)
    labels = np.array([k[1] for k in keys])
    partitioned = np.array([c != lin + ".00" for c, lin in keys])
    modes = np.array([v.dominant for v in refs])
    results = []
    audit = []
    states = []
    # Work with medians of cluster means. This keeps one large cohort from
    # setting the reference for every other cohort in an unbalanced atlas.
    pooled = (np.median(m, axis=0), np.median(d, axis=0))
    globs = {}
    for mode in set(modes):
        take = modes == mode
        globs[mode] = (
            (np.median(m[take], axis=0), np.median(d[take], axis=0)) if take.sum() >= 10 else pooled
        )
    model_genes = {lin: [index[g] for g in group if g in index] for lin, group in MAJOR.items()}
    usable = np.array(
        [
            not NO_PREFIX.match(s)
            and s not in HOUSE
            and re.fullmatch("[A-Za-z][A-Za-z0-9.-]{1,16}", s) != None
            for s in genes
        ]
    )
    for lin in sorted(set(labels)):
        if lin not in MAJOR and lin not in {"Other", "Unassigned", "Unknown", "Unresolved"}:
            raise ValueError("Lineage missing from major.tsv " + lin)
        same = labels == lin
        for mode in sorted(set(modes[same])):
            local = same & (modes == mode)
            mode_subset = local & partitioned
            base = mode_subset if mode_subset.sum() >= 4 else (same & partitioned)
            if not base.any():
                base = same
            nref = base.sum()
            m0, d0 = np.median(m[base], axis=0), np.median(d[base], axis=0)
            upper = (
                (np.quantile(m[base], 0.80, axis=0), np.quantile(d[base], 0.80, axis=0))
                if nref >= 5
                else (m0, d0)
            )
            for i in np.flatnonzero(local):
                cluster, lineage = keys[i]
                v = refs[i]
                group_lift = compare(m[i], d[i], *globs[mode])
                lift = compare(m[i], d[i], m0, d0) if nref >= 2 else np.zeros_like(group_lift)
                shared = (d0 > 0.05) & (d0 < 0.80) & (m0 > 0.02)
                # A general increase in library complexity can otherwise look
                # like several independent transcriptional responses.
                depth = (
                    float(np.clip(np.median(lift[shared]), -0.65, 1.25))
                    if shared.sum() >= 25 and nref >= 2
                    else 0.0
                )
                lift -= depth
                tail = compare(m[i], d[i], *upper) - depth
                score = marker_score(m[i], d[i], lift, tail, group_lift, v.n)
                ranked = [rank_panel(p, v, genes, score, lift, d[i], blind) for p in panels[lin]]
                win, second = pick([a for a in ranked if a])
                pooled_slot = cluster == lin + ".00"
                grade = "low" if pooled_slot else confidence(win, second, v, lin, lift, d[i], blind)
                disagreement = sum(n for t, n in v.origins.items() if t not in (lin, "Other")) / v.n
                # Two directly clustered rare lineages include small groups with
                # prominent leukocyte transcripts. Preserve their source lineage.
                immune = [
                    index[g]
                    for g in ("PTPRC", "CD2", "CD3D", "CD3E", "NKG7", "CCL5", "LST1")
                    if g in index and d[i, index[g]] >= 0.30 and m[i, index[g]] > 0
                ]
                mixed = (
                    lin in {"Odontoblast", "Stellate"}
                    and len(immune) >= 2
                    and index.get("PTPRC") in immune
                )
                review = ((not blind and disagreement >= 0.10) or mixed) and not pooled_slot
                if review:
                    grade = "low"
                call = win if grade != "low" else None
                strong = []
                for p in panels["*"]:
                    if pooled_slot:
                        continue
                    z = rank_panel(p, v, genes, score, lift, d[i], blind)
                    if not z:
                        continue
                    j = z["lead"]
                    if z["raw"] < 0.55:
                        continue
                    states.append(
                        dict(
                            cluster=cluster,
                            lineage=lin,
                            state=p.subtype,
                            markers=fmt_gene(genes, z["markers"][:6]),
                            score=number(z["raw"]),
                            enriched_genes=z["specific"],
                            lead_detected=number(d[i, j]),
                            lead_lift=number(lift[j]),
                            n_lineage_reference=nref,
                        )
                    )
                    strong.append(z)
                # Prefer a panel-supported marker. Additional enriched genes are
                # reported independently for reanalysis, including unlisted ones.
                discovery = score * np.maximum(0.15, np.clip(lift, 0, 2.2)) * usable
                discovery[(d[i] < 0.05) | (lift < 0.5)] = 0.0
                de = np.argpartition(-discovery, min(10, len(genes) - 1))[:10]
                de = sorted(
                    (j for j in de if discovery[j] > 0.0), key=lambda j: (-discovery[j], genes[j])
                )
                major_genes = sorted(
                    (j for j in model_genes.get(lin, []) if score[j] > 0.23),
                    key=lambda j: -score[j],
                )
                if call:
                    panel = call["panel"]
                    reported = call["markers"][:6]
                    subtype = SHORT.get(panel.id, panel.subtype)
                    if panel.id == "Nvip" and genes[reported[0]] != "VIP":
                        subtype = panel.subtype
                    if panel.id == "Nlamp" and genes[reported[0]] != "LAMP5":
                        subtype = panel.subtype
                    if (
                        panel.id == "Th17"
                        and genes[reported[0]] == "CCR6"
                        and max(
                            (
                                d[i, index[g]]
                                for g in ("IL17A", "IL17F", "RORC", "IL23R")
                                if g in index
                            ),
                            default=0,
                        )
                        < 0.075
                    ):
                        subtype = (
                            "memory-like T cells"
                            if "IL7R" in index and d[i, index["IL7R"]] > 0.3
                            else "T cells"
                        )
                    basis = (
                        f"{len(call['markers'])} panel genes detected, {call['specific']} enriched"
                    )
                    if call["share"] >= 0.10:
                        basis += (
                            f". Matching source labels for {100 * call['share']:.0f}% of profiles"
                        )
                else:
                    subtype = LABEL.get(lin, "Unresolved")
                    if subtype[0].isupper() and not (
                        subtype.startswith("T ") or subtype.startswith("B ")
                    ):
                        subtype = subtype[0].lower() + subtype[1:]
                    # A descriptive marker is allowed without inferring a cell subtype.
                    anchors = {j for p in panels[lin] for j in p.anchors}
                    selected = [
                        j for j in de if j in anchors and d[i, j] >= 0.08 and group_lift[j] > 0.2
                    ]
                    selected.extend(
                        j for j in major_genes if d[i, j] >= 0.04 and group_lift[j] > 0.2
                    )
                    reported = list(dict.fromkeys(selected + major_genes))[:6]
                    if reported and not selected and d[i, reported[0]] < 0.05:
                        reported = []
                    basis = (
                        "No separate subtype assigned" if pooled_slot else "Broad lineage retained"
                    )
                    if mixed:
                        subtype = lin.lower() + " group with mixed immune signal"
                        reported = immune
                        basis += ". Mixed immune signal"
                    elif review:
                        basis += f". Source lineage differs for {disagreement:.1%} of profiles"
                    if lin not in MAJOR:
                        subtype = "unresolved cells"
                        basis = "Unresolved lineage"
                if lin == "T":
                    subtype = tcell_context(subtype, v, d[i], index, blind)
                identity = subtype
                identity_marker = genes[reported[0]] if reported else ""
                state_panel = ""
                display = [
                    z
                    for z in strong
                    if z["panel"].id in {"Scycle", "Sifn"}
                    and z["specific"] >= 4
                    and d[i, z["lead"]] >= 0.20
                    and lift[z["lead"]] >= 2
                    and z["raw"] >= 0.62
                ]
                if display and lin in MAJOR and grade != "low" and "cycling" not in subtype:
                    st = max(display, key=lambda z: z["raw"])
                    state_panel = st["panel"].id
                    prefix = "interferon-high" if state_panel == "Sifn" else "cycling"
                    subtype = prefix + " " + subtype
                    reported = list(dict.fromkeys(st["markers"][:2] + reported))[:7]
                    basis += f". {st['specific']} enriched genes in the {st['panel'].subtype} panel"
                j = reported[0] if reported else None
                if j is not None:
                    name = join_name(genes[j], subtype)
                    basis += f". {genes[j]} detected in {100 * d[i, j]:.1f}% of profiles."
                else:
                    name = LABEL.get(lin, "Unresolved cells")
                    basis += ". No qualifying marker."
                results.append(
                    dict(
                        cluster=cluster,
                        lineage=lin,
                        name=name,
                        markers=fmt_gene(genes, reported),
                        confidence=grade,
                        basis=basis,
                    )
                )
                top_site, site_frac = v.top(v.sites)
                top_label, label_frac = v.top(v.labels)
                top_project, project_frac = v.top(v.projects)
                audit.append(
                    dict(
                        cluster=cluster,
                        lineage=lin,
                        profiles=v.n,
                        cells=v.cells,
                        nuclei=v.nuclei,
                        pooled_slot=int(pooled_slot),
                        projects=len(v.projects),
                        top_project=top_project,
                        top_project_fraction=number(project_frac),
                        raw_lineage_fraction=number(v.uncorrected[lin] / v.n),
                        mode_unknown=v.n - v.cells - v.nuclei,
                        top_tissue=top_site,
                        top_tissue_fraction=number(site_frac),
                        known_tissue_fraction=number(sum(v.sites.values()) / v.n),
                        top_label=top_label,
                        top_label_fraction=number(label_frac),
                        source_lineage_fraction=number(v.origins[lin] / v.n),
                        conflicting_lineage_fraction=number(disagreement),
                        lineage_review=int(review),
                        review_reason="mixed immune signal"
                        if mixed
                        else ("source lineage disagreement" if review else ""),
                        panel=call["panel"].id if call else "",
                        biological_name=identity,
                        identity_marker=identity_marker,
                        display_state=state_panel,
                        marker=genes[j] if j is not None else "",
                        marker_detected=number(d[i, j]) if j is not None else "",
                        marker_mean=number(m[i, j]) if j is not None else "",
                        depth_adjustment=number(depth),
                        marker_lift=number(lift[j]) if j is not None and nref >= 2 else "",
                        n_lineage_reference=nref,
                        reference_mode=(mode if mode_subset.sum() >= 4 else "all"),
                        leading_panel=win["panel"].id if win else "",
                        leading_expression_score=number(win["raw"]) if win else "",
                        leading_markers=fmt_gene(genes, win["markers"]) if win else "",
                        leading_label_fraction=number(win["share"]) if win and not blind else "",
                        leading_context_fraction=number(win["context"])
                        if win and win["panel"].context
                        else "",
                        leading_score=number(win["score"]) if win else "",
                        runner_up=second["panel"].id if second else "",
                        runner_score=number(second["score"]) if second else "",
                        broad_markers=fmt_gene(genes, major_genes[:8]),
                        enriched_markers=fmt_gene(genes, de),
                        state="|".join(
                            q["panel"].subtype for q in sorted(strong, key=lambda a: -a["raw"])
                        ),
                    )
                )
    order = {k: i for i, k in enumerate(keys)}
    for a in (results, audit, states):
        a.sort(key=lambda r: order[r["cluster"], r["lineage"]])
    return results, audit, states


def write_tsv(path, rows, fields=None):
    with path.open("w") as f:
        t = csv.DictWriter(
            f, fieldnames=fields or list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        t.writeheader()
        t.writerows(rows)


def run(src, dst, blind):
    genes, keys, refs, m, d = read_input(src)
    rows, audit, states = score_all(genes, keys, refs, m, d, blind)
    assert len(rows) == len(keys) and len(audit) == len(rows)
    assert all(r["name"] and r["confidence"] in {"low", "moderate", "high"} for r in rows)
    dst.mkdir(exist_ok=True, parents=True)
    write_tsv(dst / "subtypes.tsv", rows)
    write_tsv(dst / "evidence.tsv", audit)
    write_tsv(
        dst / "state_support.tsv",
        states,
        "cluster lineage state markers score enriched_genes lead_detected lead_lift n_lineage_reference".split(),
    )
    print(
        len(rows),
        "clusters",
        len({a["name"] for a in rows}),
        "names",
        dict(Counter(a["confidence"] for a in rows)),
        len(states),
        "cross-lineage state matches",
    )


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--source", type=Path, default=HERE.parent / "clusters")
    arg.add_argument("--output", type=Path, default=HERE)
    arg.add_argument(
        "--blind", action="store_true", help="Ignore author labels during panel scoring"
    )
    opts = arg.parse_args()
    run(opts.source, opts.output, opts.blind)
