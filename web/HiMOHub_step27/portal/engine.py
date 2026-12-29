"""Typed, read-only tools and a constrained bilingual query router. Does not contact an LLM."""

from pathlib import Path
import gzip, csv, sqlite3, hashlib, io, json, re, statistics
from functools import lru_cache
from matcher import Hub
from scipy.stats import false_discovery_control

P = Path(__file__).resolve().parent
R = P / "derived"


def csvread(path):
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf-8-sig", newline=""
    ) as f:
        return list(csv.DictReader(f, delimiter="\t"))


meta = {row["dataset"]: row for row in csvread(R / "catalog.tsv") if int(row["fields"])}
version = hashlib.sha256((R / "catalog.tsv").read_bytes()).hexdigest()[:16]


@lru_cache(maxsize=50)
def records(k):
    if k not in meta:
        raise ValueError("Unknown dataset")
    return csvread(R / meta[k]["filename"])


def answer(k, val=None, ev=(), status="ok", src=(), links=(), note=""):
    return dict(
        route=k,
        value=val,
        status=status,
        evidence=list(ev),
        sources=sorted(set(src)),
        inputs=[meta[n] for n in links],
        note=note,
        release=version,
    )


def gene(sym, dx="", cl=""):
    f = R / "genome.sqlite"
    if not f.exists():
        return answer("gene", status="index_unavailable")
    sql = 'select de.gene,m.dx,m.cluster,de.logFC,de.lo,de.hi,de.pvalue,de.q,m."case" cases,m.ref,m.tissue,m.modality,m.project,m.block,m.tag,m.covariates,m.profiles from de join models m using(id) where de.gene=?'
    params = [sym]
    for k, v in [("dx", dx), ("cluster", cl)]:
        if v:
            sql += " and m." + k + "=? collate nocase"
            params.append(v)
    c = sqlite3.connect(f.as_uri() + "?mode=ro", uri=True)
    try:
        c.row_factory = sqlite3.Row
        rows = [dict(r) for r in c.execute(sql + " order by de.q,m.p,m.cluster", params)]
    finally:
        c.close()
    return answer(
        "gene",
        len(rows) if rows else None,
        rows,
        "ok" if rows else "absent",
        [r["project"] for r in rows],
        ["models"],
        "Case minus reference log2 fold change, voom and empirical Bayes, BH within each contrast. Multiple rows may share donors.",
    )


def shared(d1="08.01", d2="02.01"):
    if d1 == d2:
        return answer("shared", status="different_diseases_required")
    lookup = {}
    for r in sorted(records("programs"), key=lambda t: (-int(t["smaller"]), -int(t["n"]), t["p"])):
        if r["dx"] in [d1, d2]:
            lookup.setdefault((r["cluster"], r["signature"]), {}).setdefault(r["dx"], r)
    result = []
    src = set()
    for (cl, k), a in lookup.items():
        if d1 not in a or d2 not in a or a[d1]["block"] == a[d2]["block"]:
            continue
        u, v = a[d1], a[d2]
        up = float(u["beta"]) * float(v["beta"]) > 0
        item = dict(
            program=k,
            lineage=cl,
            concordant=up,
            conjunction_p=max(float(u["pval"]), float(v["pval"])) if up else 1.0,
        )
        for name, t in [("A", u), ("B", v)]:
            src.add(t["project"])
            item.update(
                {
                    name + "_" + f: t[f]
                    for f in ["dx", "beta", "lo", "hi", "cases", "n", "tissue", "project"]
                }
            )
        result.append(item)
    if not result:
        return answer("shared", status="not_estimable", links=["programs"])
    for row, q in zip(result, false_discovery_control([r["conjunction_p"] for r in result])):
        row["pair_q"] = float(q)
    result.sort(key=lambda z: (z["pair_q"], z["conjunction_p"], z["program"], z["lineage"]))
    return answer(
        "shared",
        dict(
            supported=sum(r["pair_q"] < 0.05 for r in result),
            tested=len(result),
            directional=sum(r["concordant"] for r in result),
        ),
        result,
        src=src,
        links=["programs", "genesets"],
        note=f"A = {d1}, B = {d2}. Largest smaller arm per lineage and score, distinct source groups. Exploratory across tissues. BH on two-sided same-direction conjunction tests. A consistent sign alone does not establish a shared program.",
    )


def attribute(sym, dx="", source=""):
    rows = [
        r
        for r in records("contrib")
        if r["gene"] == sym.upper()
        and (not dx or r["dx"] == dx)
        and (not source or r["p"] == source)
    ]
    if not rows:
        return answer("contribution", status="absent", links=["contrib"])
    rows.sort(key=lambda r: (r["dx"], r["p"], -float(r["effect"])))
    positive = {r["p"] for r in rows if float(r["total_lo"]) > 0}
    return answer(
        "contribution",
        dict(contexts=len(set((r["p"], r["dx"]) for r in rows)), positive_contexts=len(positive)),
        rows,
        src=[r["project"] for r in rows],
        links=["contrib"],
        note="Contribution to mean case minus reference RNA per million captured counts. Mix and state sum to the lineage effect. Percentile intervals use 1,000 donor bootstraps. Descriptive, unadjusted, distinct tissues and denominators. A missing contribution is not a zero.",
    )


class Explorer(Hub):
    def ask(self, text, context="", profile="full"):
        q = " ".join(text.strip().rstrip("?.？。").split())
        if not 1 <= len(q) <= 260:
            return answer("other", status="unsupported")
        n = r"(\d{4}_[a-zA-Z_]+_\d+)"

        def match(p):
            return re.fullmatch(p, q, re.I)

        m = match(r"gene ([A-Za-z0-9.\-]+)(?: (\d\d\.\d\d))?(?: ([A-Za-z0-9.]+))?")
        if m:
            return gene(*m.groups(""))
        m = match(r"shared (\d\d\.\d\d) (\d\d\.\d\d)")
        if m:
            return shared(*m.groups())
        if match(
            r"(?:which |what )?(?:inflammatory |cell )?(?:programs|signatures|states)(?: are)? (?:shared|common) (?:between|to|in) periodontitis and crohn[’\x27]?s? disease|(?:牙周炎与克罗恩病|牙周炎和克罗恩病)(?:之间)?(?:共享哪些|共有的|有哪些共同的|有哪些共享的)(?:炎症)?(?:程序|模块)(?:是什么)?"
        ):
            return shared()
        m = match(
            r"(?:which (?:cell types|cells|lineages) (?:contribute to|drive|explain) (?:increased |higher |elevated )?|cell sources of |contribution )([A-Z0-9.-]+)(?: expression)?(?: (?:in )?(crohn[’\x27]?s? disease|periodontitis|\d\d\.\d\d))?"
        )
        if m:
            sym, dx = m.groups("")
            dx = (
                "02.01"
                if dx.lower().startswith("crohn")
                else "08.01"
                if dx.lower() == "periodontitis"
                else dx
            )
            return attribute(sym, dx)
        m = match(
            r"(克罗恩病|牙周炎)?中?哪些细胞(?:贡献了|导致|贡献|与)\s*([A-Z0-9.-]+)\s*(?:表达)?(?:的)?(?:升高|上调|增加)(?:有关)?"
        )
        if m:
            return attribute(m[2], {"克罗恩病": "02.01", "牙周炎": "08.01"}.get(m[1], ""))
        m = match(
            r"(?:where was |which cohort generated |which study first identified |training cohort for |来源研究 )"
            + n
            + r"(?: derived| discovered| trained)?"
        )
        if m:
            return self.call("source", [m[1]])
        m = match(r"(?:drop largest|exclude largest|remove largest|排除最大队列后复算)\s*" + n)
        follow = match(
            r"(?:does the association remain significant after excluding the largest cohort|exclude the largest cohort|leave out the largest study|remove the largest cohort|去掉最大队列后是否仍显著|排除最大队列后还显著吗|排除最大队列后复算)"
        )
        if m or follow:
            mod = m[1] if m else context
            if not re.fullmatch(n, mod):
                return answer(
                    "largest",
                    status="module_required",
                    note="Select a bulk module before removing its largest held-out study.",
                )
            rows = self.call("transfer", [mod])
            held = [r for r in rows["evidence"] if r["split"] != "discovery"]
            if not held:
                return answer("largest", status="no_test")
            order = sorted(held, key=lambda r: (-r["n1"] - r["n0"], r["project"]))
            s = order[0]["n1"] + order[0]["n0"]
            if len(order) > 1 and order[1]["n1"] + order[1]["n0"] == s:
                return answer(
                    "largest",
                    status="tied_largest",
                    ev=order,
                    note="Several sources tie. Omit one by accession.",
                )
            omit = order[0]["project"].split("/")[-1]
            res = self.call("omit", [mod, omit])
            res.update(
                route="largest", excluded=order[0], baseline=self.call("mean", [mod])["value"]
            )
            if res["status"] == "ok":
                _, est, lo, hi = res["value"]
                res.update(excludes_zero=bool(lo * hi > 0))
            res["note"] = (
                "Ranked by the sum of study arm sizes, excluding training. Units may differ. Equal-source mean and Student t interval across the remaining sources, with no multiplicity correction."
            )
            return res
        m = match(r"(?:average|pool|summarize|汇总)\s*" + n)
        if m:
            return self.call("mean", [m[1]])
        m = match(r"(?:how many paired patients are in|pair count for|配对人数)\s*([ab]\d+)")
        if m:
            return self.call("pairs", [m[1]])
        m = match(r"(?:exclude|remove|排除)\s*(GSE\d+)(?:\s*from\s*|\s+)" + n)
        if m:
            return self.call("omit", [m[2], m[1]])
        ans = super().ask(q, profile)
        if ans["status"] != "unsupported" and ans["route"] not in ("unsupported", "other"):
            return ans
        from intent14 import parse_intent

        action = parse_intent(q)
        if not action:
            return ans
        name, args = action
        if name == "largest":
            return self.ask("drop largest " + args[0], context, profile)
        return self.call(name, args)
