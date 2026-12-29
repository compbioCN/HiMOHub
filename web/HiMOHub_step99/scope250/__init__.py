"""Offer one verified, ordinary S245 follow-up per original paired contrast."""

from pathlib import Path
from functools import lru_cache, wraps
import json, re, subprocess

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "HiMOHub_step238/public/agent65.js"
CATALOG = HERE.parents[1] / "HiMOHub_step67/donors/catalog.json"

# English and Chinese words are fixed selectors from the existing S245 parser.
# The displayed disease/site or drug/time must itself identify the model.
_SITES = {
    "Ascending Colon": "升结肠",
    "Descending Colon": "降结肠",
    "Terminal Ileum": "回肠末端",
    "Rectum": "直肠",
    "Sigmoid": "乙状结肠",
}


def _names(acc, x):
    tissue = x["tissue"]
    if acc == "GSE282122" and tissue in _SITES:
        for group, dx in [("Crohn disease", "CD"), ("Ulcerative colitis", "UC")]:
            if x["case"] == group + " post-treatment" and x["ref"] == group + " baseline":
                return [[dx, tissue], [dx, _SITES[tissue]]]
    if tissue != "skin":
        return
    if acc == "GSE228421" and x["ref"] == "Lesional · Baseline":
        day = re.fullmatch("Lesional · Day (3|14)", x["case"])
        if day:
            return [["Risankizumab", "Day " + day[1]], ["利生奇珠单抗", "第" + day[1] + "天"]]
    if acc == "GSE209635":
        for code, en, zh in [("PBO", "Placebo", "安慰剂"), ("TOFA", "Tofacitinib", "托法替布")]:
            if x["case"] == code + " · Week 6" and x["ref"] == code + " · Baseline":
                return [[en, "Week 6"], [zh, "第6周"]]


@lru_cache(1)
def catalog():
    # S219 already verifies the donor catalogue against the paired-model index.
    import choice219

    old = json.loads(choice219._targets())
    out = {}
    for project in json.loads(CATALOG.read_bytes())["projects"].values():
        acc = project["project"].removeprefix("GEO/")
        for x in project["contrasts"]:
            cid = x["key"]
            if cid not in old:
                continue
            names = _names(acc, x)
            if not names:
                continue
            target = old[cid]
            if not x["paired"] or target[:5] != [
                project["id"],
                project["project"],
                x["case"],
                x["ref"],
                x["tissue"],
            ]:
                raise ValueError("Unverified public contrast")
            rows = {}
            for m in x["models"]:
                if m["level"] != "subtype":
                    continue
                k = m["cluster"]
                if not (
                    k in target[5]
                    and k not in rows
                    and m["key"] == cid + "__" + k
                    and m["n_donors"] == m["n_case"] == m["n_ref"] > 0
                ):
                    raise ValueError("Invalid subtype model")
                rows[k] = [m["label"], m["n_donors"]]
            if rows:
                if cid in out:
                    raise ValueError("Duplicate contrast")
                out[cid] = [target[:5], names, rows]
    return out


# Keep copy, report and session-restored text self-contained even without JS.
UI = [
    dict(
        site=["Disease", "Site"],
        visit=["Treatment", "Visit"],
        counts=["Paired donors", "Tested"],
        tested=["No", "Yes"],
        intro="Choose one comparison. Donors may overlap.",
        prefix="Only ",
    ),
    dict(
        site=["疾病", "部位"],
        visit=["药物", "时间"],
        counts=["配对供者", "已检验"],
        tested=["否", "是"],
        intro="选择一项比较。各行供者可能重复。",
        prefix="只看 ",
    ),
]


def _unique(rows, options, c, w):
    for cid, words in options:
        choice = w._narrow(words)
        if not choice or [m["cid"] for m in rows if w._accept(m, choice, c)] != [cid]:
            return False
    return True


def _make(d, h, q):
    import within245 as w, agent70 as c, therapy211

    v = d["within245"]
    ids = v["choices"]
    acc, gene, base = v["accession"], v["gene"], v["reference"]
    if len(set(ids)) != len(ids) or len(ids) > 12 or any(cid not in catalog() for cid in ids):
        return
    if d["scope"]["accessions"] != [acc] or d["scope"]["genes"] != [gene]:
        return
    # Preserve a route to the source question even when the client window shifts.
    distance = next(
        (
            len(h) - i
            for i, s, j in therapy211.trail(q, h)
            if i < len(h)
            and re.search(r"(?<![a-zA-Z0-9])" + re.escape(acc) + r"(?![a-zA-Z0-9])", s, re.I)
        ),
        None,
    )
    if not distance:
        return
    zh = bool(d["scope"]["zh"])
    ui = UI[zh]
    project = "GEO/" + acc
    available = [
        m
        for m in c.catalog()
        if m["project"] == project and m["level"] == "subtype" and m["label"] == base
    ]
    rows = [m for m in available if m["cid"] in ids]
    if (
        len(rows) != len(ids)
        or {m["cid"] for m in rows} != set(ids)
        or len({m["cluster"] for m in rows}) != 1
    ):
        return
    key = rows[0]["cluster"]
    ref = {m["cid"]: m for m in rows}
    words = {cid: catalog()[cid][1][zh] for cid in ids}
    opts = [(cid, ui["prefix"] + " ".join(fields)) for cid, fields in words.items()]
    # Check against the entire study, not the row order or just the displayed subset.
    if not _unique(available, opts, c, w):
        return
    tests = [
        m
        for m in c.clinical70.query(gene=gene)["rows"]
        if m["cid"] in ref and m["level"] == "subtype" and m["label"] == base
    ]
    tested = {m["cid"]: m for m in tests}
    if len(tested) != len(tests):
        return
    site = acc == "GSE282122"
    cells = []
    columns = ui["site" if site else "visit"] + ui["counts"]
    lines = [" · ".join([acc, gene, base]), ui["intro"], " · ".join(columns)]
    for cid in ids:
        x = ref[cid]
        old, _, models = catalog()[cid]
        if (
            old != [x["id"], x["project"], x["case"], x["ref"], x["tissue"]]
            or models.get(key) != [base, x["n_donors"]]
            or x["key"] != cid + "__" + key
            or not (x["paired"] and x["n_case"] == x["n_ref"] == x["n_donors"] and c.therapy(x))
        ):
            return
        hit = tested.get(cid)
        if hit and (
            hit["gene"].upper() != gene.upper()
            or any(
                hit[k] != x[k]
                for k in (
                    "id",
                    "project",
                    "key",
                    "cluster",
                    "cid",
                    "tissue",
                    "case",
                    "ref",
                    "n_donors",
                    "n_case",
                    "n_ref",
                )
            )
        ):
            return
        cells.append(dict(cid=cid, tested=bool(hit), donors=x["n_donors"]))
        lines.append(" · ".join([*words[cid], str(x["n_donors"]), ui["tested"][bool(hit)]]))
    return dict(cluster=key, rows=cells, distance=distance), "\n".join(lines)


def install(a, b):
    if getattr(a, "_scope250", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        d = old(question, online, emit, history, chart)
        if (
            not online
            and chart is None
            and isinstance(d, dict)
            and d.get("version") == "HiMOAgent 245"
            and len(d.get("within245", {}).get("choices", [])) >= 2
            and not d.get("records")
        ):
            menu = _make(d, history or (), question)
            if menu:
                d["scope250"], answer = menu
                d["result"] = dict(d["result"], answer=answer)
        return d

    a.run = run
    a._scope250 = True


def js(source):
    if "function scope250(" in source:
        return source
    before = " function render(out,q,data,older=false){"
    after = "   pick238(root,data,zh,older)"
    if source.count(before) != 1 or source.count(after) != 1 or "const targets219=" not in source:
        raise ValueError("Expected S238 agent65.js")
    plugin = (HERE / "menu.js").read_text()
    dump = lambda obj: json.dumps(obj, ensure_ascii=False, separators=(",", ":"))
    plugin = plugin.replace("/*catalog250*/null", dump(catalog())).replace(
        "/*ui250*/null", dump(UI)
    )
    return source.replace(before, plugin + before).replace(
        after, after + "\n   scope250(root,data,zh,older)"
    )


def build(out, src=None):
    source = js(BASE.read_text() if src is None else src)
    subprocess.run(["node", "--check"], text=True, input=source, check=True)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "agent65.js").write_text(source)
